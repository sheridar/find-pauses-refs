#! /usr/bin/env bash

mkdir -p $splice_dir


# Created list of exons from gtf
# Need to subtract 1 from start position since gtf start is 1-based
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$base_dir/$gen\_genes.bed
exons=$splice_dir/$gen\_exons.bed

if [ ! -s $exons ]
then
    cat $gtf \
        | awk -v OFS="\t" '{
            if ($3 == "gene") {
                start = $4 - 1;
                end   = $5
            } else if ($3 == "exon") {
                name = match($0, /gene_name "[[:alnum:]]+/);
                name = substr($0, RSTART, RLENGTH);
                id   = match($0, /gene_id "[[:alnum:]]+/);
                id   = substr($0, RSTART, RLENGTH);
                type = match($0, /gene_biotype \"[A-Za-z0-9_]+/); 
                type = substr($0, RSTART, RLENGTH); 
                print "chr"$1, $4 - 1, $5, "chr"$1":"start"-"end$7";"id"|"name, $6, $7, name, type;
            }
        }' \
        | sed -r 's/gene_\w+ "//g' \
        | awk '$8 == "protein_coding"' \
        | bedtools sort \
        > tmp_exons

    # Merge exons
    cat tmp_exons \
        | bedtools merge -s -i - \
        | awk -v OFS="\t" '{print $1, $2, $3, "name", ".", $4}' \
        > tmp_merge
    
    # Retrieve gene names
    intersectBed -wo -s -a tmp_exons -b tmp_merge \
        | awk -v OFS="\t" '{print $1, $10, $11, $4, $5, $6, $7, $8}' \
        | sort -k1,1 -k2,2n -k3,3n -k6,6 -u \
        > $exons
    
        rm tmp_exons tmp_merge
fi


# Created list of introns
# THESE COORDINATES ARE NOT ACCURATE FOR GENES OVERLAPPING ON THE SAME STRAND
introns=$splice_dir/$gen\_introns.bed

if [ ! -s $introns ]
then
    cat $genes \
        | sort -k1,1 -k2,2n \
        | subtractBed -sorted -a - -b $exons -s \
        | awk '$8 == "protein_coding"' \
        | sort -k1,1 -k2,2n -k3,3n -u \
        > $introns
fi
    

# Created bed files that include 50 windows of variable length for exons
wins_exons=$splice_dir/$gen\_exons_50w.bed

if [ ! -s $wins_exons ]
then
    cat $exons \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        > tmp_exons

    make_windows tmp_exons "-n 50" $wins_exons

    rm tmp_exons
fi


# Created bed files that include 100 windows of variable length for introns
wins_introns=$splice_dir/$gen\_introns_100w.bed

if [ ! -s $wins_introns ]
then
    cat $introns \
        | awk -v OFS="\t" '{$4 = $1":"$2"-"$3";"$4; print}' \
        > tmp_introns
    
    make_windows tmp_introns "-n 100" $wins_introns
    
    rm tmp_introns
fi



