#! /usr/bin/env bash

set -o pipefail -o nounset -o errexit -x

mkdir -p $reg_dir



#<<=====TSS_REGION=====

# Created bed files for the region around the TSS
TSS_0_100=$reg_dir/$gen\_5_TSS_+100bp.bed.gz
TSS_0_300=$reg_dir/$gen\_5_TSS_+300bp.bed.gz
TSS_0_500=$reg_dir/$gen\_5_TSS_+500bp.bed.gz
TSS_100_300=$reg_dir/$gen\_5_+100bp_+300bp.bed.gz
TSS_300_500=$reg_dir/$gen\_5_+300bp_+500bp.bed.gz
TSS_300_1k=$reg_dir/$gen\_5_+300bp_+1kb.bed.gz
TSS_500_1k=$reg_dir/$gen\_5_+500bp_+1kb.bed.gz
TSS_0_1k=$reg_dir/$gen\_5_TSS_+1kb.bed.gz
TSS_0_2k=$reg_dir/$gen\_5_TSS_+2kb.bed.gz
TSS_0_5k=$reg_dir/$gen\_5_TSS_+5kb.bed.gz
TSS_0_20k=$reg_dir/$gen\_5_TSS_+20kb.bed.gz
TSS_2k_2k=$reg_dir/$gen\_5_-2kb_+2kb.bed.gz
TSS_5k_5k=$reg_dir/$gen\_5_-5kb_+5kb.bed.gz
TSS_500_100k=$reg_dir/$gen\_5_+500bp_+100kb.bed.gz
TSS_5k_60k=$reg_dir/$gen\_5_-5kb_+60kb.bed.gz
TSS_0_50k=$reg_dir/$gen\_5_TSS_+50kb.bed.gz
TSS_0_100k=$reg_dir/$gen\_5_TSS_+100kb.bed.gz

bedtools_slop $TSSs $chrom_sizes 0    99    $TSS_0_100
bedtools_slop $TSSs $chrom_sizes 0    299   $TSS_0_300
bedtools_slop $TSSs $chrom_sizes 0    499   $TSS_0_500
bedtools_slop $TSSs $chrom_sizes -100 299   $TSS_100_300
bedtools_slop $TSSs $chrom_sizes -300 499   $TSS_300_500
bedtools_slop $TSSs $chrom_sizes -300 999   $TSS_300_1k
bedtools_slop $TSSs $chrom_sizes -500 999   $TSS_500_1k
bedtools_slop $TSSs $chrom_sizes 0    999   $TSS_0_1k
bedtools_slop $TSSs $chrom_sizes 0    1999  $TSS_0_2k
bedtools_slop $TSSs $chrom_sizes 0    4999  $TSS_0_5k
bedtools_slop $TSSs $chrom_sizes 0    19999 $TSS_0_20k
bedtools_slop $TSSs $chrom_sizes 2000 1999  $TSS_2k_2k
bedtools_slop $TSSs $chrom_sizes 5000 4999  $TSS_5k_5k
bedtools_slop $TSSs $chrom_sizes -500 99999 $TSS_500_100k
bedtools_slop $TSSs $chrom_sizes 5000 59999 $TSS_5k_60k
bedtools_slop $TSSs $chrom_sizes 0    49999 $TSS_0_50k
bedtools_slop $TSSs $chrom_sizes 0    99999 $TSS_0_100k

#=====TSS_REGION=====





#<<=====BODY_REGION=====

# Created bed files for the gene body region 
body_100=$reg_dir/$gen\_4_+100bp_pAS.bed.gz
body_300=$reg_dir/$gen\_4_+300bp_pAS.bed.gz
body_500=$reg_dir/$gen\_4_+500bp_pAS.bed.gz
body_5k=$reg_dir/$gen\_4_TSS_+5kb.bed.gz
body_slop=$reg_dir/$gen\_4_-5kb_+5kb.bed.gz

body_1kb_pAS=$reg_dir/$gen\_4_+1kb_pAS.bed.gz
body_2kb_pAS=$reg_dir/$gen\_4_+2kb_pAS.bed.gz

body_1kb_2kb=$reg_dir/$gen\_4_+1kb_-2kb.bed.gz
body_2kb_2kb=$reg_dir/$gen\_4_+2kb_-2kb.bed.gz
body_1kb_3kb=$reg_dir/$gen\_4_+1kb_-3kb.bed.gz
body_2kb_3kb=$reg_dir/$gen\_4_+2kb_-3kb.bed.gz

bedtools_slop $genes_bed $chrom_sizes -100  0     $body_100
bedtools_slop $genes_bed $chrom_sizes -300  0     $body_300
bedtools_slop $genes_bed $chrom_sizes -500  0     $body_500
bedtools_slop $genes_bed $chrom_sizes 0     5000  $body_5k
bedtools_slop $genes_bed $chrom_sizes 5000  5000  $body_slop

bedtools_slop $genes_bed $chrom_sizes -1000 0     $body_1kb_pAS
bedtools_slop $genes_bed $chrom_sizes -2000 0     $body_2kb_pAS

bedtools_slop $genes_bed $chrom_sizes -1000 -2000 $body_1kb_2kb
bedtools_slop $genes_bed $chrom_sizes -2000 -2000 $body_2kb_2kb
bedtools_slop $genes_bed $chrom_sizes -1000 -3000 $body_1kb_3kb
bedtools_slop $genes_bed $chrom_sizes -2000 -3000 $body_2kb_3kb

# THESE COORDINATES ARE OFF BY ONE
body_4=$reg_dir/$gen\_4_+500bp_-500bp.bed.gz

bedtools_slop $genes_bed $chrom_sizes -500  -501 $body_4

#=====BODY_REGION=====





#<<=====pAS_REGION=====

# Created bed file for the region around the pAS
pAS_5k_5k=$reg_dir/$gen\_3_-5kb_+5kb.bed.gz
pAS_0_500=$reg_dir/$gen\_3_pAS_+500bp.bed.gz
pAS_0_1k=$reg_dir/$gen\_3_pAS_+1kb.bed.gz
pAS_0_2k=$reg_dir/$gen\_3_pAS_+2kb.bed.gz
pAS_0_3k=$reg_dir/$gen\_3_pAS_+3kb.bed.gz
pAS_0_4k=$reg_dir/$gen\_3_pAS_+4kb.bed.gz
pAS_0_5k=$reg_dir/$gen\_3_pAS_+5kb.bed.gz
pAS_500_0=$reg_dir/$gen\_3_-500bp_pAS.bed.gz
pAS_2k_0=$reg_dir/$gen\_3_-2kb_pAS.bed.gz
pAS_3k_0=$reg_dir/$gen\_3_-3kb_pAS.bed.gz
pAS_4k_0=$reg_dir/$gen\_3_-4kb_pAS.bed.gz
pAS_5k_0=$reg_dir/$gen\_3_-5kb_pAS.bed.gz

bedtools_slop $pASs $chrom_sizes 4999 5000 $pAS_5k_5k
bedtools_slop $pASs $chrom_sizes -1   500  $pAS_0_500
bedtools_slop $pASs $chrom_sizes -1   1000 $pAS_0_1k
bedtools_slop $pASs $chrom_sizes -1   2000 $pAS_0_2k
bedtools_slop $pASs $chrom_sizes -1   3000 $pAS_0_3k
bedtools_slop $pASs $chrom_sizes -1   4000 $pAS_0_4k
bedtools_slop $pASs $chrom_sizes -1   5000 $pAS_0_5k
bedtools_slop $pASs $chrom_sizes 499  0    $pAS_500_0
bedtools_slop $pASs $chrom_sizes 1999 0    $pAS_2k_0
bedtools_slop $pASs $chrom_sizes 2999 0    $pAS_3k_0
bedtools_slop $pASs $chrom_sizes 3999 0    $pAS_4k_0
bedtools_slop $pASs $chrom_sizes 4999 0    $pAS_5k_0

#=====pAS_REGION=====





