#! /usr/bin/env bash

mkdir -p $splice_dir



#<<=====BASE_LISTS=====

# Created list of exons from gtf
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$base_dir/$gen\_genes.bed
exons=$splice_dir/$gen\_exons.bed

if [ ! -s $exons ]
then
    cat $gtf \
        | awk -v OFS="\t" '($3 == "exon") {
            name = match($0, /gene_name "[[:alnum:]]+/);
            name = substr($0, RSTART, RLENGTH);
            id   = match($0, /gene_id "[[:alnum:]]+/);
            id   = substr($0, RSTART, RLENGTH);
            type = match($0, /gene_biotype \"[A-Za-z0-9_]+/); 
            type = substr($0, RSTART, RLENGTH); 
            print "chr"$1, $4, $5, id"|"name, $6, $7, name, type;
        }' \
        | sed -r 's/gene_\w+ "//g' \
        | awk -v OFS="\t" '($8 == "protein_coding") {
            $4 = $1":"$2"-"$3$6";"$4;
            print;
        }' \
        > $exons
fi


# Created list of exons from gtf
introns=$splice_dir/$gen\_introns.bed




