#! /usr/bin/env bash

#BSUB -J lists[1-2]
#BSUB -e logs/%J.err
#BSUB -o logs/%J.out
#BSUB -R rusage[mem=8]
#BSUB -q rna

set -o errexit -o pipefail -o nounset -x

mkdir -p logs


# Directories
ref_dir='/beevol/home/rbilab/ref'
list_dir="$HOME/ref/gene_lists/GRCh38"
src_dir="$list_dir/src"
chrom_sizes="$ref_dir/genome/human/GRCh38/dna/Homo_sapiens.GRCh38.dna.primary_assembly.UCSC.fa.fai"

source "$src_dir/list_funs.sh"


# Convert hg19 coordinates to hg38
# Coordinates are 1-based, subtract 1 from start to convert to 0-based
# half-open
chain='hg19ToHg38.over.chain.gz'

names=('ATAC' 'GCAG')
nm="${names[$((LSB_JOBINDEX - 1))]}"

hg19="${nm}_introns_hg19"
hg38="${nm}_introns_hg38"

if [ ! -s "$hg38.bed" ]
then
    tmp="$(mktemp tmp.XXXXX)"

    cat "$hg19.tsv" \
        | awk -v OFS="\t" '{
            $1     = "chr"$1;
	        strand = $4;
            name   = $5;
            print $1, $2 - 1, $3, name, ".", strand
        }' \
        > "$hg19.bed"

    CrossMap.py bed "$chain" "$hg19.bed" "$tmp"

    mv "$tmp.unmap" "$hg38.unmap"

    cat "$tmp" \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        | sort -k1,1 -k2,2n \
        > "$hg38.bed"

    rm "$tmp"
fi


# Identify 5' and 3' splice sites
ints="$hg38.bed"
ss5="${nm}_5ss.bed.gz"
ss3="${nm}_3ss.bed.gz"

if [ ! -s "$ss3" ]
then
    cat "$ints" \
        | bedtools flank -i - -g "$chrom_sizes" -s -l 1 -r 0 \
        | bedtools flank -i - -g "$chrom_sizes" -s -l 0 -r 1 \
        | sort -k1,1 -k2,2n \
        | gzip \
        > "$ss5"

    cat "$ints" \
        | bedtools flank -i - -g "$chrom_sizes" -s -l 0 -r 1 \
        | bedtools flank -i - -g "$chrom_sizes" -s -l 1 -r 0 \
        | sort -k1,1 -k2,2n \
        | gzip \
        > "$ss3"
fi


# Create windows around splice sites
ss5_50bp="${nm}_5ss_50bp.bed.gz"
ss5_sep="${nm}_5ss_50bp_sep.bed.gz"
ss5_wins="${nm}_5ss_50bp_1bp.bed.gz"

ss3_50bp="${nm}_3ss_50bp.bed.gz"
ss3_sep="${nm}_3ss_50bp_sep.bed.gz"
ss3_wins="${nm}_3ss_50bp_1bp.bed.gz"

if [ ! -s "$ss3_wins" ]
then
    bedtools_slop "$ss5" "$chrom_sizes" 50 49 "$ss5_50bp"
    get_closest "$ss5_50bp" 50 "$ss5_sep" '-s'
    make_windows "$ss5_sep" '-w 1' "$ss5_wins"

    bedtools_slop "$ss3" "$chrom_sizes" 50 49 "$ss3_50bp"
    get_closest "$ss3_50bp" 50 "$ss3_sep" '-s'
    make_windows "$ss3_sep" '-w 1' "$ss3_wins"
fi









