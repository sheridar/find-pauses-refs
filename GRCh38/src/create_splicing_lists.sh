#! /usr/bin/env bash

mkdir -p $splice_dir

set -o pipefail -o nounset -o errexit -x 

# Filtered GTF file to only include high confidence annotations
gtf="$gtf_dir/$spec.$gen.$rel.gtf"
gtf_filt="$splice_dir/${gen}_filt.gtf"

cat $gtf \
    | awk -v FS="\t" -v OFS="\t" \
        '$9 ~ "transcript_support_level \"1\"" || $9 !~ "transcript_support_level"' \
    > $gtf_filt    

# Create GenePred table from GTF
pred="$splice_dir/${gen}_pred.tsv"
bed="$splice_dir/${gen}_pred.bed"
tmp=$(mktemp tmp.XXXXX)

gtfToGenePred -genePredExt "$gtf_filt" "$tmp"

cat "$tmp" \
    | awk -v OFS="\t" '{
        gsub("\\.[0-9]+$", "", $1);
        gsub("\\.[0-9]+$", "", $12);
        $1 = $1";"$12;
        print
    }' \
    > "$pred"

genePredToBed "$pred" "$bed"

rm "$tmp"

# Create splice site bed files
fa="$fa_dir/$spec.$gen.dna.primary_assembly.UCSC.fa"
genes="$base_dir/${gen}_genes.bed.gz"

Rscript create_introns.R \
    --fa "$fa" \
    --sizes "$chrom_sizes" \
    --genes "$genes" \
    --pred "$pred" \
    --out './' \
    --prefix "$gen"

# Create windows for region around splice sites
for ss in '5ss' '3ss'
do
    prfx="${gen}_${ss}"

    if [ ! -s "${prfx}_50bp_1bp.bed.gz" ]
    then
        tmp=$(mktemp tmp.XXXXX)

        # Region +/-50bp around splice site
        bedtools_slop \
            "${prfx}.bed.gz" \
            "$chrom_sizes" \
            50 \
            49 \
            "$tmp"
        
        get_closest \
            "$tmp" \
            1 \
            "${prfx}_50bp.bed.gz"

        make_windows \
            "${prfx}_50bp.bed.gz" \
            "-w 1" \
            "${prfx}_50bp_1bp.bed.gz"

        rm "$tmp"

        # Region +/-2bp around splice site
        bedtools_slop \
            "${prfx}.bed.gz"
            "$chrom_sizes" \
            2 \
            2 \
            "${prfx}_2bp.bed.gz"
    fi
done





