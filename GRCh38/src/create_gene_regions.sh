#! /usr/bin/env bash

mkdir -p $reg_dir



#<<=====TSS_REGION=====

# Created bed files for the region around the TSS
TSS_0_300=$reg_dir/$gen\_5_TSS_+300bp.bed
TSS_0_1k=$reg_dir/$gen\_5_TSS_+1kb.bed
TSS_0_2k=$reg_dir/$gen\_5_TSS_+2kb.bed
TSS_0_5k=$reg_dir/$gen\_5_TSS_+5kb.bed
TSS_0_20k=$reg_dir/$gen\_5_TSS_+20kb.bed
TSS_2k_2k=$reg_dir/$gen\_5_-2kb_+2kb.bed
TSS_5k_5k=$reg_dir/$gen\_5_-5kb_+5kb.bed
TSS_500_100k=$reg_dir/$gen\_5_+500bp_+100kb.bed
TSS_5k_60k=$reg_dir/$gen\_5_-5kb_+60kb.bed
TSS_0_100k=$reg_dir/$gen\_5_TSS_+100kb.bed

bedtools_slop $TSSs $chrom_sizes 0    299   $TSS_0_300
bedtools_slop $TSSs $chrom_sizes 0    999   $TSS_0_1k
bedtools_slop $TSSs $chrom_sizes 0    1999  $TSS_0_2k
bedtools_slop $TSSs $chrom_sizes 0    4999  $TSS_0_5k
bedtools_slop $TSSs $chrom_sizes 0    19999 $TSS_0_20k
bedtools_slop $TSSs $chrom_sizes 2000 1999  $TSS_2k_2k
bedtools_slop $TSSs $chrom_sizes 5000 4999  $TSS_5k_5k
bedtools_slop $TSSs $chrom_sizes -500 99999 $TSS_500_100k
bedtools_slop $TSSs $chrom_sizes 5000 59999 $TSS_5k_60k
bedtools_slop $TSSs $chrom_sizes 0    99999 $TSS_0_100k

#=====TSS_REGION=====





#<<=====BODY_REGION=====

# Created bed files for the gene body region 
body_300=$reg_dir/$gen\_4_+300bp_pAS.bed
body_1000=$reg_dir/$gen\_4_+1kb_pAS.bed
body_4=$reg_dir/$gen\_4_+500bp_-500bp.bed
body_5k=$reg_dir/$gen\_4_TSS_+5kb.bed
body_slop=$reg_dir/$gen\_4_-5kb_+5kb.bed

bedtools_slop $genes_bed $chrom_sizes -300  0    $body_300
bedtools_slop $genes_bed $chrom_sizes -1000 0    $body_1000
bedtools_slop $genes_bed $chrom_sizes -500  -501 $body_4
bedtools_slop $genes_bed $chrom_sizes 0     5000 $body_5k
bedtools_slop $genes_bed $chrom_sizes 5000  5000 $body_slop

#=====BODY_REGION=====





#<<=====pAS_REGION=====

# Created bed file for the region around the pAS
pAS_5k_5k=$reg_dir/$gen\_3_-5kb_+5kb.bed
pAS_0_5k=$reg_dir/$gen\_3_pAS_+5kb.bed
pAS_0_500=$reg_dir/$gen\_3_pAS_+500bp.bed
pAS_0_1k=$reg_dir/$gen\_3_pAS_+1kb.bed
pAS_0_2k=$reg_dir/$gen\_3_pAS_+2kb.bed
pAS_500_0=$reg_dir/$gen\_3_-500bp_pAS.bed

bedtools_slop $pASs $chrom_sizes 4999 5000 $pAS_5k_5k
bedtools_slop $pASs $chrom_sizes 0    5000 $pAS_0_5k
bedtools_slop $pASs $chrom_sizes 0    500  $pAS_0_500
bedtools_slop $pASs $chrom_sizes 0    1000 $pAS_0_1k
bedtools_slop $pASs $chrom_sizes 0    2000 $pAS_0_2k
bedtools_slop $pASs $chrom_sizes 499  0    $pAS_500_0

#=====pAS_REGION=====





