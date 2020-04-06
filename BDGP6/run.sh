#! /usr/bin/env bash

#BSUB -J beds
#BSUB -e %J.%I.err
#BSUB -o %J.%I.out
#BSUB -R rusage[mem=8]


# Directories 
org=fly
spec=Drosophila_melanogaster
gen=BDGP6
rel=95

ref_dir=/beevol/home/rbilab/ref
gtf_dir=$ref_dir/annotation/$org/$gen/gtf
list_dir=$HOME/ref/gene_lists/$gen
chrom_sizes=$ref_dir/indices/star/$org/$gen/$gen.chrom.sizes

# Functions
source $list_dir/src/list_funs.sh



#<<=====BASE_LISTS=====

# Created base gene list from gtf
gtf=$gtf_dir/$spec.$gen.$rel.gtf
genes=$list_dir/$gen\_genes.bed

if [ ! -s $genes ]
then
    cat $gtf \
        | awk -v OFS="\t" '($3 == "gene") {
            name = match($0, /gene_name "[[:alnum:]\-\.\:\(\)\[\]]+/);
            name = substr($0, RSTART, RLENGTH);
            id   = match($0, /gene_id "[[:alnum:]]+/);
            id   = substr($0, RSTART, RLENGTH);
            type = match($0, /gene_biotype \"[A-Za-z0-9_]+/); 
            type = substr($0, RSTART, RLENGTH); 
            print "chr"$1, $4 - 1, $5, id"|"name, $6, $7, id, name, type;
        }' \
        | sed -r 's/gene_\w+ "//g' \
        | awk -v OFS="\t" '{
            $4 = $1":"$2"-"$3$6";"$4;
            print;
        }' \
        > $genes
fi


# Filtered for protein coding genes
genes_mRNA=$list_dir/$gen\_mRNA.bed
genes_bed=$list_dir/$gen\_4_TSS_pAS.bed

if [ ! -s $genes_bed ]
then
    cat $genes \
        | awk '$9 == "protein_coding"' \
        | bedtools sort \
        > $genes_mRNA

    cat $genes_mRNA \
        | cut -f 1-6 \
        > $genes_bed
fi

#=====BASE_LISTS=====





#<<=====SEPARATED_GENES=====

# Identified well separated genes 
sep_0k=$list_dir/$gen\_0ksep.bed
sep_1k=$list_dir/$gen\_1ksep.bed
sep_2k=$list_dir/$gen\_2ksep.bed
sep_5k=$list_dir/$gen\_5ksep.bed

get_closest $genes_bed 0    $sep_0k
get_closest $genes_bed 1000 $sep_1k
get_closest $genes_bed 2000 $sep_2k
get_closest $genes_bed 5000 $sep_5k

#=====SEPARATED_GENES=====





<<=====TSSs_pASs=====

# Created bed file for TSSs
TSSs=$list_dir/$gen\_TSSs.bed

if [ ! -s $TSSs ] 
then 
    cat $genes_bed \
        | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
        | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
        | sort -k1,1 -k2,2n \
        > $TSSs
fi


# Created bed file for pASs
pASs=$list_dir/$gen\_pASs.bed

if [ ! -s $pASs ] 
then 
    cat $genes_bed \
        | bedtools flank -s -i - -g $chrom_sizes -l 0 -r 1 \
        | bedtools flank -s -i - -g $chrom_sizes -l 1 -r 0 \
        | sort -k1,1 -k2,2n \
        > $pASs
fi

=====TSSs_pASs=====





<<=====TSS_REGION=====

# Created bed files for the region around the TSS
TSS_0_300=$list_dir/$gen\_5_TSS_+300bp.bed
TSS_0_1k=$list_dir/$gen\_5_TSS_+1kb.bed
TSS_0_2k=$list_dir/$gen\_5_TSS_+2kb.bed
TSS_0_5k=$list_dir/$gen\_5_TSS_+5kb.bed
TSS_0_20k=$list_dir/$gen\_5_TSS_+20kb.bed
TSS_5k_5k=$list_dir/$gen\_5_-5kb_+5kb.bed
TSS_500_100k=$list_dir/$gen\_5_+500bp_+100kb.bed
TSS_5k_60k=$list_dir/$gen\_5_-5kb_+60kb.bed
TSS_0_100k=$list_dir/$gen\_5_TSS_+100kb.bed

bedtools_slop $TSSs $chrom_sizes 0    299   $TSS_0_300
bedtools_slop $TSSs $chrom_sizes 0    999   $TSS_0_1k
bedtools_slop $TSSs $chrom_sizes 0    1999  $TSS_0_2k
bedtools_slop $TSSs $chrom_sizes 0    4999  $TSS_0_5k
bedtools_slop $TSSs $chrom_sizes 0    19999 $TSS_0_20k
bedtools_slop $TSSs $chrom_sizes 5000 4999  $TSS_5k_5k
bedtools_slop $TSSs $chrom_sizes -500 99999 $TSS_500_100k
bedtools_slop $TSSs $chrom_sizes 5000 59999 $TSS_5k_60k
bedtools_slop $TSSs $chrom_sizes 0    99999 $TSS_0_100k

=====TSS_REGION=====





<<=====TSS_WINDOWS=====

# Created bed files that include 1000 10bp windows for the region +/-5kb
# around the TSS
wins_5=$list_dir/$gen\_5_-5kb_+5kb_10bp.bed

make_windows $TSS_5k_5k "-w 10" $wins_5


# Created bed files that include 200 50bp windows for the region +/-5kb
# around the TSS
wins_5=$list_dir/$gen\_5_-5kb_+5kb_50bp.bed

make_windows $TSS_5k_5k "-w 50" $wins_5


# Created bed files that include 100 100bp windows for the region +/-5kb
# around the TSS
wins_5=$list_dir/$gen\_5_-5kb_+5kb_100bp.bed

make_windows $TSS_5k_5k "-w 100" $wins_5


# Created bed files that include 50 200bp windows for the region +/-5kb
# around the TSS
wins_5=$list_dir/$gen\_5_-5kb_TSS_200bp.bed

make_windows $TSS_5k_5k "-w 200" $wins_5


# Created bed files that include 199 500bp windows for the region from
# +500bp to +100kb downstream of the TSS 
wins_5=$list_dir/$gen\_5_+500bp_+100kb_500bp.bed

make_windows $TSS_500_100k "-w 500" $wins_5


# Created bed files that include 650 100bp windows for the region from
# -5kb to +60kb downstream of the TSS 
wins_5=$list_dir/$gen\_5_-5kb_+60kb_100bp.bed

make_windows $TSS_5k_60k "-w 100" $wins_5


# Created bed files that include 200 500bp windows for the region from the
# TSS to +100kb downstream of the TSS 
wins_5=$list_dir/$gen\_5_TSS_+100kb_500bp.bed

make_windows $TSS_0_100k "-w 500" $wins_5

=====TSS_WINDOWS=====





<<=====BODY_REGION=====

# Created bed files for the gene body region 
body=$list_dir/$gen\_4_+300bp_pAS.bed
body_4=$list_dir/$gen\_4_+500bp_-500bp.bed
body_5k=$list_dir/$gen\_4_TSS_+5kb.bed

bedtools_slop $genes_bed $chrom_sizes -300 0    $body
bedtools_slop $genes_bed $chrom_sizes -500 -501 $body_4
bedtools_slop $genes_bed $chrom_sizes 0    5000 $body_5k 

=====BODY_REGION=====





<<=====BODY_WINDOWS=====

# Created bed files that include 40 windows of variable length for the
# region from +500bp downstream of the TSS to -500bp upstream of the pAS
wins_4=$list_dir/$gen\_4_+500bp_-500bp_40w.bed

make_windows $body_4 "-n 40" $wins_4


# Created bed files that include 30 windows of variable length for the
# region from the TSS to the pAS
wins_4=$list_dir/$gen\_4_TSS_pAS_30w.bed

make_windows $genes_bed "-n 30" $wins_4

=====BODY_WINDOWS=====





<<=====pAS_REGION=====

# Created bed file for the region around the pAS
pAS_5k_5k=$list_dir/$gen\_3_-5kb_+5kb.bed
pAS_0_5k=$list_dir/$gen\_3_pAS_+5kb.bed

bedtools_slop $pASs $chrom_sizes 5000 4999 $pAS_5k_5k
bedtools_slop $pASs $chrom_sizes 0    5000 $pAS_0_5k

=====pAS_REGION=====





<<=====pAS_WINDOWS===== 

# Created bed files that include 100 100bp windows for the region +/-5kb
# around the pAS
wins_3=$list_dir/$gen\_3_-5kb_+5kb_100bp.bed

make_windows $pAS_5k_5k "-w 100" $wins_3


# Created bed files that include 200 50bp windows for the region +/-5kb
# around the pAS
wins_3=$list_dir/$gen\_3_-5kb_+5kb_50bp.bed

make_windows $pAS_5k_5k "-w 50" $wins_3


# Created bed files that include 50 200bp windows for the region +/-5kb
# around the pAS
wins_3=$list_dir/$gen\_3_pAS_+5kb_200bp.bed

make_windows $pAS_5k_5k "-w 200" $wins_3

=====pAS_WINDOWS=====





<<=====543_WINDOWS=====

# These files include 200 50bp windows for the region from -5kb to +5kb
# around the TSS, 40 windows of variable length for the region from +500bp
# from the TSS to -500bp from the pAS, and 200 50bp windows for the
# region from -5kb to +5kb around the pAS

wins_5=$list_dir/$gen\_5_-5kb_+5kb_50bp.bed
wins_4=$list_dir/$gen\_4_+500bp_-500bp_40w.bed
wins_3=$list_dir/$gen\_3_-5kb_+5kb_50bp.bed
wins_543=$list_dir/$gen\_ChIP_543.bed

create_543 \
    $wins_5 110 \
    $wins_4 40 \
    $wins_3 91 \
    $wins_543


# These files include 25 200bp windows for the region from -5kb to the
# TSS and 25 200bp windows for the region from the pAS to +5kb
wins_5=$list_dir/$gen\_5_-5kb_TSS_200bp.bed
wins_4=$list_dir/$gen\_4_TSS_pAS_30w.bed
wins_3=$list_dir/$gen\_3_pAS_+5kb_200bp.bed
wins_543=$list_dir/$gen\_Bru_543.bed

create_543 \
    $wins_5 25 \
    $wins_4 30 \
    $wins_3 26 \
    $wins_543

=====543_WINDOWS=====





<<=====54_WINDOWS=====

# These files include 55 100bp windows for the region from -5kb to +500bp
# downstream of the TSS and 199 500bp windows for the region from +500bp
# to +100kb downstream of the TSS
wins_5=$list_dir/$gen\_5_-5kb_+5kb_100bp.bed
wins_4=$list_dir/$gen\_5_+500bp_+100kb_500bp.bed
wins_54=$list_dir/$gen\_ChIP_54.bed

create_543 \
    $wins_5 55 \
    $wins_4 199 \
    $wins_54


# These files include 50 100bp windows for the region from -5kb to the TSS
# and 200 500bp windows for the region from the TSS to +100kb downstream
# of the TSS
wins_5=$list_dir/$gen\_5_-5kb_+5kb_100bp.bed
wins_4=$list_dir/$gen\_5_TSS_+100kb_500bp.bed
wins_54=$list_dir/$gen\_Bru_54.bed

create_543 \
    $wins_5 50 \
    $wins_4 200 \
    $wins_54

=====54_WINDOWS=====





