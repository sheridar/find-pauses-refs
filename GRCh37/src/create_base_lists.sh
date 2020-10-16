#! /usr/bin/env bash

mkdir -p $base_dir



#<<=====BASE_LISTS=====

# Created base gene list from gtf
# Need to subtract 1 from start position since gtf start is 1-based
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$base_dir/$gen\_genes.bed

if [ ! -s $genes ]
then
    cat $gtf \
        | awk -v OFS="\t" '($3 == "gene") {
            name = match($0, /gene_name "[[:alnum:]]+/);
            name = substr($0, RSTART, RLENGTH);
            id   = match($0, /gene_id "[[:alnum:]]+/);
            id   = substr($0, RSTART, RLENGTH);
            type = match($0, /gene_biotype \"[A-Za-z0-9_]+/); 
            type = substr($0, RSTART, RLENGTH); 
            print "chr"$1, $4 - 1, $5, id"|"name, $6, $7, name, type;
        }' \
        | sed -r 's/gene_\w+ "//g' \
        | awk -v OFS="\t" '{
            $4 = $1":"$2"-"$3$6";"$4;
            print;
        }' \
        | sort -k1,1 -k2,2n \
        > $genes
fi


# Created gene list containing coordinates for ORFs
#cds=$base_dir/$gen\_cds.bed
#
#if [ ! -s $cds ]
#then
#    # Extract fields from gtf
#    cat $gtf \
#        | sort -k10,10 -k4,4n \
#        | awk -v OFS="\t" '($3 ~ "gene|transcript|start_codon|stop_codon") {
#            if ($3 == "gene") {
#                start = $4 - 1;
#                end = $5;
#            } else if ($3 == "start_codon") {
#                if ($7 == "+") {
#                    cds_start = $4 - 1;
#                } else if ($7 == "-") {
#                    cds_end = $5
#                };
#                name  = match($0, /gene_name "[[:alnum:]]+/);
#                name  = substr($0, RSTART, RLENGTH);
#                id    = match($0, /gene_id "[[:alnum:]]+/);
#                id    = substr($0, RSTART, RLENGTH);
#                type  = match($0, /gene_biotype "[A-Za-z0-9_]+/); 
#                type  = substr($0, RSTART, RLENGTH);
#                tr_id = match($0, /transcript_id "[[:alnum:]]+/);
#                tr_id = substr($0, RSTART, RLENGTH);
#                num   = match($0, /exon_number "[0-9]+/);
#                num   = substr($0, RSTART, RLENGTH);
#            } else if ($3 == "stop_codon") {
#                if ($7 == "+") {
#                    cds_end = $5;
#                } else if ($7 == "-") {
#                    cds_start = $4 - 1;
#                };
#                print "chr"$1, cds_start, cds_end, \
#                    "chr"$1":"start"-"end$7";"id"|"name, \
#                    num, $7, name, tr_id, type;
#            };
#        }' \
#        | sed -r 's/(gene|transcript|exon)_\w+ "//g' \
#        | awk '$8 == "protein_coding"' \
#        | sort -k1,1 -k2,2n -k3,3n -u \
#        > $cds
#
#        #| cut -f1-9 \
#fi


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
sep_4k=$base_dir/$gen\_4ksep.bed
sep_5k=$base_dir/$gen\_5ksep.bed

get_closest $genes_bed 0    $sep_0k
get_closest $genes_bed 1000 $sep_1k
get_closest $genes_bed 2000 $sep_2k
get_closest $genes_bed 3000 $sep_3k
get_closest $genes_bed 4000 $sep_4k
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



