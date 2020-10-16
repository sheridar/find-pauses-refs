#! /usr/bin/env bash

mkdir -p $splice_dir


# Create list of exons from gtf
# Need to subtract 1 from start position since gtf start is 1-based
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$base_dir/$gen\_genes.bed
exons=$splice_dir/$gen\_exons.bed

if [ ! -s $exons ]
then
    # Extract fields from gtf
    cat $gtf \
        | awk -v OFS="\t" '{
            if ($3 == "gene") {
                start = $4 - 1;
                end   = $5
            } else if ($3 == "exon") {
                name  = match($0, /gene_name "[[:alnum:]]+/);
                name  = substr($0, RSTART, RLENGTH);
                id    = match($0, /gene_id "[[:alnum:]]+/);
                id    = substr($0, RSTART, RLENGTH);
                type  = match($0, /gene_biotype "[A-Za-z0-9_]+/); 
                type  = substr($0, RSTART, RLENGTH);
                tr_id = match($0, /transcript_id "[[:alnum:]]+/);
                tr_id = substr($0, RSTART, RLENGTH);
                conf  = match($0, /transcript_support_level "([0-9]|NA)/);
                conf  = substr($0, RSTART, RLENGTH);
                num   = match($0, /exon_number "[0-9]+/);
                num   = substr($0, RSTART, RLENGTH);
                print "chr"$1, $4 - 1, $5, \
                    "chr"$1":"start"-"end$7";"id"|"name, \
                    num, $7, name, tr_id, type, conf;
            }
        }' \
        | sed -r 's/(gene|transcript|exon)_\w+ "//g' \
        | awk '$9 == "protein_coding" && $10 == 1' \
        | cut -f1-9 \
        | sort -k1,1 -k2,2n \
        > $exons
fi


# Merge overlapping exons
exons_merge=$splice_dir/$gen\_exons_merge.bed

if [ ! -s $exons_merge ]
then
    cat $exons \
        | bedtools merge -s -i - \
        | awk -v OFS="\t" '{print $1, $2, $3, "name", ".", $4}' \
        > tmp_merge
    
    # Retrieve gene names for exons
    intersectBed -wo -s -a $exons -b tmp_merge \
        | awk -v OFS="\t" '{print $1, $11, $12, $4, $5, $6, $7, $8, $9}' \
        | sort -k1,1 -k2,2n -k3,3n -k6,6 -u \
        > $exons_merge
    
    rm tmp_merge
fi


# Created list of introns
introns=$splice_dir/$gen\_introns.bed
introns_merge=$splice_dir/$gen\_introns_merge.bed

if [ ! -s $introns_merge ]
then
    cat $genes \
        | sort -k1,1 -k2,2n \
        | subtractBed -sorted -a - -b $exons_merge -s \
        | awk '$8 == "protein_coding"' \
        | sort -k1,1 -k2,2n -k3,3n -u \
        > $introns_merge
fi


# Created bed files for 5' splice sites
ss5=$splice_dir/$gen\_5ss.bed
ss5_2bp=$splice_dir/$gen\_5ss_2bp.bed

if [ ! -s $ss5_2bp ]
then
    cat $exons \
        | bedtools flank -i - -g $chrom_sizes -s -r 1 -l 0 \
        > $ss5

    cat $ss5 \
        | bedtools slop -b 2 -g $chrom_sizes \
        | cut -f1-6 \
        > $ss5_2bp
fi


# Created bed files for 3' splice sites
ss3=$splice_dir/$gen\_3ss.bed
ss3_2bp=$splice_dir/$gen\_3ss_2bp.bed

if [ ! -s $ss3_2bp ]
then
    cat $exons \
        | bedtools flank -i - -g $chrom_sizes -s -r 0 -l 1 \
        > $ss3

    cat $ss3 \
        | bedtools slop -b 2 -g $chrom_sizes \
        | cut -f1-6 \
        > $ss3_2bp
fi


# Created bed files that include 50 windows of variable length for exons
wins_exons=$splice_dir/$gen\_exons_50w.bed

if [ ! -s $wins_exons ]
then
    cat $exons_merge \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        > tmp_exons

    make_windows tmp_exons "-n 50" $wins_exons

    rm tmp_exons
fi


# Created bed files that include 100 windows of variable length for introns
wins_introns=$splice_dir/$gen\_introns_100w.bed

if [ ! -s $wins_introns ]
then
    cat $introns_merge \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        > tmp_introns
    
    make_windows tmp_introns "-n 100" $wins_introns
    
    rm tmp_introns
fi



