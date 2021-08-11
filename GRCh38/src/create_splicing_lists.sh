#! /usr/bin/env bash

set -o pipefail -o nounset -o errexit -x 

mkdir -p $splice_dir

module load R/4.0.3



# Filtered GTF file to only include high confidence annotations
gtf="$gtf_dir/$spec.$gen.$rel.gtf"
gtf_filt="$splice_dir/${gen}_filt.gtf"

if [ ! -s "$gtf_filt" ]
then
    cat "$gtf" \
        | awk -v FS="\t" -v OFS="\t" \
            '$9 ~ "transcript_support_level \"1\"" || $9 !~ "transcript_support_level"' \
        > "$gtf_filt"
fi


# Create GenePred table from GTF
pred="$splice_dir/${gen}_pred.tsv"
pred_bed="$splice_dir/${gen}_pred.bed"

if [ ! -s "$pred_bed" ]
then
    tmp="$(mktemp tmp.XXXXX)"

    gtfToGenePred -genePredExt "$gtf_filt" "$tmp"
    
    cat "$tmp" \
        | awk -v OFS="\t" '{
            gsub("\\.[0-9]+$", "", $1);
            gsub("\\.[0-9]+$", "", $12);
            $1 = $1";"$12;
            print
        }' \
        > "$pred"
    
    genePredToBed "$pred" "$pred_bed"
    
    rm "$tmp"
fi


# Create splice site bed files
fa="$fa_dir/$spec.$gen.dna.primary_assembly.UCSC.fa"
genes="$base_dir/${gen}_genes.bed.gz"

if [ ! -s "$splice_dir/${gen}_3ss.bed.gz" ]
then
    Rscript "$src_dir/create_splicing_lists.R" \
        --fa "$fa" \
        --sizes "$chrom_sizes" \
        --genes "$genes" \
        --pred "$pred_bed" \
        --out "$splice_dir" \
        --prefix "$gen"
fi


# Create windows for region around splice sites
for ss in '5ss' '3ss'
do
    prfx="$splice_dir/${gen}_$ss"
    ss="$prfx.bed.gz"
    sl_50="${prfx}_50bp.bed.gz"
    sl_2="${prfx}_2bp.bed.gz"
    wins="${prfx}_50bp_1bp.bed.gz"

    if [ ! -s "$sl_2" ]
    then
        tmp="$(mktemp tmp.XXXXX)"

        # Region +/-50bp around splice site
        bedtools_slop \
            "$ss" \
            "$chrom_sizes" \
            50 \
            49 \
            "$tmp"
        
        get_closest \
            "$tmp" \
            1 \
            "$sl_50"

        make_windows \
            "$sl_50" \
            "-w 1" \
            "$wins"

        # Region +/-2bp around splice site
        bedtools_slop \
            "$ss" \
            "$chrom_sizes" \
            2 \
            2 \
            "$tmp"

        zcat "$tmp" \
            | cut -f 1-6 \
            > "$sl_2"

        rm "$tmp"

    fi
done





