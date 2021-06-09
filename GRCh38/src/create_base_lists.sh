#! /usr/bin/env bash

mkdir -p $base_dir



#<<=====BASE_LISTS=====

# Created base gene list from gtf
# Need to subtract 1 from start position since gtf start is 1-based
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$base_dir/$gen\_genes.bed.gz

if [ ! -s $genes ]
then
    $src_dir/create_base_lists.py $gtf \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $genes
fi


# Filtered for protein coding genes
genes_filt=$base_dir/$gen\_1klong.bed.gz
genes_bed=$base_dir/$gen\_4_TSS_pAS.bed.gz

if [ ! -s $genes_bed ]
then
    zcat $genes \
        | awk '$3 - $2 >= 1000 && $9 == "protein_coding"' \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $genes_filt

    zcat $genes_filt \
        | cut -f 1-6 \
        | gzip \
        > $genes_bed
fi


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
sep_0k=$base_dir/$gen\_0ksep.bed.gz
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
TSSs=$base_dir/$gen\_TSSs.bed.gz

if [ ! -s $TSSs ] 
then 
    cat $genes_bed \
        | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
        | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
        | sort -k1,1 -k2,2n \
        > $TSSs
fi


# Created bed file for pASs
pASs=$base_dir/$gen\_pASs.bed.gz

if [ ! -s $pASs ] 
then 
    cat $genes_bed \
        | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
        | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
        | sort -k1,1 -k2,2n \
        > $pASs
fi

#=====TSSs_pASs=====



