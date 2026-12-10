#! /usr/bin/env bash

# Create base gene lists
# * The variables used here are set in common.sh

source "$src_dir/common.sh"

set -x

mkdir -p $base_dir



#<<=====BASE_LISTS=====

# Filtered for protein coding genes
genes_filt=$base_dir/$gen\_1klong.bed.gz

zcat $genes \
    | awk '$3 - $2 >= 1000 && $9 == "protein_coding"' \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $genes_filt

zcat $genes_filt \
    | cut -f 1-6 \
    | gzip \
    > $genes_bed


# Filtered for snoRNA, snRNA, miRNA, and rRNA genes
snoRNAs=$base_dir/$gen\_snoRNAs.bed.gz
snRNAs=$base_dir/$gen\_snRNAs.bed.gz
miRNAs=$base_dir/$gen\_miRNAs.bed.gz
rRNAs=$base_dir/$gen\_rRNAs.bed.gz

filter_genes $genes snoRNA $snoRNAs
filter_genes $genes snRNA  $snRNAs
filter_genes $genes miRNA  $miRNAs
filter_genes $genes rRNA   $rRNAs

#=====BASE_LISTS=====





#<<=====SEPARATED_GENES=====

# Identified well separated genes 
sep_1k=$base_dir/$gen\_1ksep.bed.gz
sep_2k=$base_dir/$gen\_2ksep.bed.gz
sep_3k=$base_dir/$gen\_3ksep.bed.gz
sep_5k=$base_dir/$gen\_5ksep.bed.gz

get_closest $genes_bed 0    $sep_0k
get_closest $genes_bed 1000 $sep_1k
get_closest $genes_bed 2000 $sep_2k
get_closest $genes_bed 3000 $sep_3k
get_closest $genes_bed 5000 $sep_5k

#=====SEPARATED_GENES=====





#<<=====TSSs_pASs=====

# Created bed file for TSSs
zcat $genes_bed \
    | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
    | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $TSSs


# Created bed file for pASs
zcat $genes_bed \
    | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
    | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $pASs

#=====TSSs_pASs=====
