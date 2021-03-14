#! /usr/bin/env bash

mkdir -p $base_dir



#<<=====BASE_LISTS=====

# Created base gene list from gtf
# Need to subtract 1 from start position since gtf start is 1-based
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$base_dir/$gen\_genes.bed

if [ ! -s $genes ]
then
    $src_dir/create_base_lists.py $gtf \
        | sort -k1,1 -k2,2n \
        > $genes
fi


# Filtered for protein coding genes
genes_filt=$base_dir/$gen\_1klong.bed
genes_bed=$base_dir/$gen\_4_TSS_pAS.bed

if [ ! -s $genes_bed ]
then
    cat $genes \
        | awk '$3 - $2 >= 1000 && $8 == "protein_coding"' \
        | sort -k1,1 -k2,2n \
        > $genes_filt

    cat $genes_filt \
        | cut -f 1-6 \
        > $genes_bed
fi


# Filtered for snoRNA, snRNA, miRNA, and rRNA genes
snoRNAs=$base_dir/$gen\_snoRNAs.bed
snRNAs=$base_dir/$gen\_snRNAs.bed
miRNAs=$base_dir/$gen\_miRNAs.bed
rRNAs=$base_dir/$gen\_rRNAs.bed

filter_gtf $genes snoRNA $snoRNAs
filter_gtf $genes snRNA  $snRNAs
filter_gtf $genes miRNA  $miRNAs
filter_gtf $genes rRNA   $rRNAs

#=====BASE_LISTS=====





#<<=====SEPARATED_GENES=====

# Identified well separated genes 
sep_0k=$base_dir/$gen\_0ksep.bed
sep_1k=$base_dir/$gen\_1ksep.bed
sep_2k=$base_dir/$gen\_2ksep.bed
sep_3k=$base_dir/$gen\_3ksep.bed
sep_5k=$base_dir/$gen\_5ksep.bed

get_closest $genes_bed 0    $sep_0k
get_closest $genes_bed 1000 $sep_1k
get_closest $genes_bed 2000 $sep_2k
get_closest $genes_bed 3000 $sep_3k
get_closest $genes_bed 5000 $sep_5k

#=====SEPARATED_GENES=====





#<<=====TSSs_pASs=====

# Created bed file for TSSs
TSSs=$base_dir/$gen\_TSSs.bed

if [ ! -s $TSSs ] 
then 
    cat $genes_bed \
        | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
        | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
        | sort -k1,1 -k2,2n \
        > $TSSs
fi


# Created bed file for pASs
pASs=$base_dir/$gen\_pASs.bed

if [ ! -s $pASs ] 
then 
    cat $genes_bed \
        | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
        | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
        | sort -k1,1 -k2,2n \
        > $pASs
fi

#=====TSSs_pASs=====



