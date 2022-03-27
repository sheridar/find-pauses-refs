#! /usr/bin/env bash

#BSUB -J lists
#BSUB -e logs/%J.err
#BSUB -o logs/%J.out
#BSUB -R rusage[mem=8]
#BSUB -q rna


# Directories 
org=human
spec=Homo_sapiens
gen=GRCh37
rel=87

ref_dir=/beevol/home/rbilab/ref
gtf_dir=$ref_dir/annotation/$org/$gen/gtf
fa_dir=$ref_dir/genome/$org/$gen/dna
list_dir=$HOME/ref/gene_lists/$gen
src_dir=$list_dir/src
base_dir=$list_dir/base_lists
reg_dir=$list_dir/gene_regions
win_dir=$list_dir/gene_windows
splice_dir=$list_dir/splicing_lists
chrom_sizes=$fa_dir/$spec.$gen.dna.primary_assembly.UCSC.fa.fai

# Files for identifying expressed isoforms to use for gene start coordinate
reads_dir=bens_data
fwd_bg=Xrn2_WT_R2_CTD_mnet_220215_5fw.bedGraph.gz
rev_bg=Xrn2_WT_R2_CTD_mnet_220215_5rev.bedGraph.gz
genes=$base_dir/$gen\_HEK292_genes.bed.gz

mkdir -p $list_dir/logs


# Functions
source $src_dir/list_funs.sh

# Adjust gene coordinates based on TSS signal
source $src_dir/fix_gene_coords.sh

# # Create base gene lists
# source $src_dir/create_base_lists.sh
# 
# # Create gene region bed files
# source $src_dir/create_gene_regions.sh
# # 
# # Create gene window bed files
# source $src_dir/create_gene_windows.sh
#  
# # Create splicing bed files
# source $src_dir/create_splicing_lists.sh

