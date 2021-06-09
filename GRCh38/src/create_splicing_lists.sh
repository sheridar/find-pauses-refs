#! /usr/bin/env bash

mkdir -p $splice_dir


# Create list of exons from gtf
# Need to subtract 1 from start position since gtf start is 1-based
# Only using exons from transcripts with at least support level 3
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$base_dir/$gen\_genes.bed.gz
exons=$splice_dir/$gen\_exons.bed.gz

if [ ! -s $exons ]
then
    $src_dir/create_splicing_lists.py $gtf 3 \
        | awk '$9 == "protein_coding"' \
        | bedtools groupby -g 1-4,6,7 -c 5,8 -o collapse \
        | awk -v OFS="\t" '{print $1, $2, $3, $4, $7, $5, $6, $8}' \
        | sort -k1,1 -k2,2n \
        > $exons
fi


# Merge overlapping exons
exons_merge=$splice_dir/$gen\_exons_merge.bed.gz

if [ ! -s $exons_merge ]
then
    cat $exons \
        | bedtools merge -s -i - \
        | awk -v OFS="\t" '{print $1, $2, $3, "name", ".", $4}' \
        > tmp_merge
    
    # Retrieve gene names for exons
    intersectBed -wo -s -a $exons -b tmp_merge \
        | awk -v OFS="\t" '{print $1, $10, $11, $4, $5, $6, $7, $8}' \
        | sort -k1,1 -k2,2n -k3,3n -k6,6 -u \
        > $exons_merge
    
    rm tmp_merge
fi


# Create list of introns
introns=$splice_dir/$gen\_introns.bed.gz
introns_merge=$splice_dir/$gen\_introns_merge.bed.gz

if [ ! -s $introns_merge ]
then
    cat $genes \
        | sort -k1,1 -k2,2n \
        | subtractBed -sorted -a - -b $exons_merge -s \
        | awk '$8 == "protein_coding"' \
        | sort -k1,1 -k2,2n -k3,3n -u \
        > $introns_merge
fi


# Create bed files for 5' splice sites
ss5=$splice_dir/$gen\_5ss.bed.gz
ss5_2bp=$splice_dir/$gen\_5ss_2bp.bed.gz
ss5_50bp=$splice_dir/$gen\_5ss_50bp.bed.gz
ss5_100bp=$splice_dir/$gen\_5ss_100bp.bed.gz
ss5_wins=$splice_dir/$gen\_5ss_50bp_1bp.bed.gz

if [ ! -s $ss5_wins ]
then
    cat $exons_merge \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        | bedtools flank -i - -g $chrom_sizes -s -r 1 -l 0 \
        > $ss5

    cat $ss5 \
        | bedtools slop -b 2 -g $chrom_sizes \
        | cut -f1-6 \
        | sort -k1,1 -k2,2n \
        > $ss5_2bp

    bedtools_slop $ss5 $chrom_sizes 50 49 $ss5_50bp
    bedtools_slop $ss5 $chrom_sizes 100 99 $ss5_100bp

    make_windows $ss5_50bp "-w 1" $ss5_wins
fi


# Create bed files for 3' splice sites
ss3=$splice_dir/$gen\_3ss.bed.gz
ss3_2bp=$splice_dir/$gen\_3ss_2bp.bed.gz
ss3_50bp=$splice_dir/$gen\_3ss_50bp.bed.gz
ss3_100bp=$splice_dir/$gen\_3ss_100bp.bed.gz
ss3_wins=$splice_dir/$gen\_3ss_50bp_1bp.bed.gz

if [ ! -s $ss3_wins ]
then
    cat $exons_merge \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        | bedtools flank -i - -g $chrom_sizes -s -r 0 -l 1 \
        > $ss3

    cat $ss3 \
        | bedtools slop -b 2 -g $chrom_sizes \
        | cut -f1-6 \
        | sort -k1,1 -k2,2n \
        > $ss3_2bp

    bedtools_slop $ss3 $chrom_sizes 50 49 $ss3_50bp
    bedtools_slop $ss3 $chrom_sizes 100 99 $ss3_100bp

    make_windows $ss3_50bp "-w 1" $ss3_wins
fi


# Create bed files that include 50 windows of variable length for exons
wins_exons=$splice_dir/$gen\_exons_25w.bed.gz

if [ ! -s $wins_exons ]
then
    cat $exons_merge \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        > tmp_exons

    make_windows tmp_exons "-n 25" $wins_exons

    rm tmp_exons
fi


# Create bed files that include 100 windows of variable length for introns
wins_introns=$splice_dir/$gen\_introns_50w.bed.gz

if [ ! -s $wins_introns ]
then
    cat $introns_merge \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        > tmp_introns
    
    make_windows tmp_introns "-n 50" $wins_introns
    
    rm tmp_introns
fi



