#! /usr/bin/env bash

# Create splicing bed files
# * The following variables are set by the Snakefile in addition to the
#   variables listed in common.sh
#   gtf          Ensembl GTF file
#   fa           fasta file for the genome, with a fasta index (.fai), the
#                chromosome names must match the names in the gene lists
#   gene_coords  'true' to include the gene start and end coordinates as
#                columns in the exon and intron bed files
#   header       'true' to include column names in the exon, intron, and
#                filtered intron bed files

source "$src_dir/common.sh"

set -x

check_tools gtfToGenePred genePredToBed Rscript

echo "R: $(Rscript --version 2>&1)" >&2

mkdir -p $splice_dir



# Create GenePred table from GTF
pred="$splice_dir/${gen}_pred.tsv"
pred_bed="$splice_dir/${gen}_pred.bed"

tmp="$(mktemp -p "$tmp_dir" tmp.XXXXX)"

gtfToGenePred -genePredExt "$gtf" "$tmp"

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


# Create splice site bed files
r_args=''

if [[ $gene_coords == 'true' ]]
then
    r_args="$r_args --gene_coords"
fi

if [[ $header == 'true' ]]
then
    r_args="$r_args --header"
fi

Rscript "$src_dir/create_splicing_lists.R" \
    --fa "$fa" \
    --sizes "$chrom_sizes" \
    --genes "$genes" \
    --pred "$pred_bed" \
    --out "$splice_dir" \
    --prefix "$gen" \
    $r_args


# Create windows for region around splice sites
for ss in '5ss' '3ss'
do
    prfx="$splice_dir/${gen}_$ss"
    ss="$prfx.bed.gz"
    ss_all="${prfx}_all.bed.gz"
    sl_50="${prfx}_50bp.bed.gz"
    sl_2="${prfx}_2bp.bed.gz"
    wins="${prfx}_50bp_1bp.bed.gz"

    tmp="$(mktemp -p "$tmp_dir" tmp.XXXXX)"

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
    # * these regions are used to mask pauses at splice sites and are
    #   created for all annotated splice sites (_all.bed.gz), the other
    #   files only include splice sites where the intron and upstream
    #   exon are >50 bp
    tmp_2bp="$(mktemp -p "$tmp_dir" tmp.XXXXX)"

    bedtools_slop \
        "$ss_all" \
        "$chrom_sizes" \
        2 \
        2 \
        "$tmp_2bp"

    zcat "$tmp_2bp" \
        | cut -f 1-6 \
        | gzip \
        > "$sl_2"

    rm "$tmp" "$tmp_2bp"
done
