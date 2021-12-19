#! /usr/bin/env bash

set -o pipefail -o nounset -o errexit -x

mkdir -p $win_dir



#<<=====TSS_WINDOWS=====

# Created bed files that include 1000 10bp windows for the region +/-5kb
# around the TSS
wins_5=$win_dir/$gen\_5_-5kb_+5kb_10bp.bed.gz

make_windows $TSS_5k_5k "-w 10" $wins_5


# Created bed files that include 400 10bp windows for the region +/-2kb
# around the TSS
wins_5=$win_dir/$gen\_5_-2kb_+2kb_10bp.bed.gz

make_windows $TSS_2k_2k "-w 10" $wins_5


# Created bed files that include 200 50bp windows for the region +/-5kb
# Created bed files that include 200 50bp windows for the region +/-5kb
# around the TSS
wins_5=$win_dir/$gen\_5_-5kb_+5kb_50bp.bed.gz

make_windows $TSS_5k_5k "-w 50" $wins_5


# Created bed files that include 100 100bp windows for the region +/-5kb
# around the TSS
wins_5=$win_dir/$gen\_5_-5kb_+5kb_100bp.bed.gz

make_windows $TSS_5k_5k "-w 100" $wins_5


# Created bed files that include 50 200bp windows for the region +/-5kb
# around the TSS
wins_5=$win_dir/$gen\_5_-5kb_TSS_200bp.bed.gz

make_windows $TSS_5k_5k "-w 200" $wins_5


# Created bed files that include 199 500bp windows for the region from
# +500bp to +100kb downstream of the TSS 
wins_5=$win_dir/$gen\_5_+500bp_+100kb_500bp.bed.gz

make_windows $TSS_500_100k "-w 500" $wins_5


# Created bed files that include 650 100bp windows for the region from
# -5kb to +60kb downstream of the TSS 
wins_5=$win_dir/$gen\_5_-5kb_+60kb_100bp.bed.gz

make_windows $TSS_5k_60k "-w 100" $wins_5


# Created bed files that include 200 500bp windows for the region from the
# TSS to +100kb downstream of the TSS 
wins_5=$win_dir/$gen\_5_TSS_+100kb_500bp.bed.gz

make_windows $TSS_0_100k "-w 500" $wins_5


# Created bed files that include 500 200bp windows for the region from the
# TSS to +100kb downstream of the TSS 
wins_5=$win_dir/$gen\_5_TSS_+100kb_200bp.bed.gz

make_windows $TSS_0_100k "-w 200" $wins_5


# Created bed files that include 250 200bp windows for the region from the
# TSS to +50kb downstream of the TSS
wins_5=$win_dir/$gen\_5_TSS_+50kb_200bp.bed.gz

make_windows $TSS_0_50k "-w 200" $wins_5


# Created bed files that include 100 1kb windows for the region from the
# TSS to +100kb downstream of the TSS 
wins_5=$win_dir/$gen\_5_TSS_+100kb_1kb.bed.gz

make_windows $TSS_0_100k "-w 1000" $wins_5

#=====TSS_WINDOWS=====





#<<=====PAUSING_ZONES=====

# Adjusted coordinates for non-overlapping genes so they are divisible by
# the window size. If coordinates are not adjusted, when creating windows
# for the entire gene, there will be a window at the end (or beginning for
# - strand) that is smaller than the window size.

adjust_gene_lengths() {
    local genes=$1
    local win_size=$2
    local out=$3

    if [ ! -s $out ]
    then
        zcat $genes \
            | awk -v size=$win_size -v OFS="\t" '{
                len = int(($3 - $2) / size) * size;
                if ($6 == "+") {
                    $3 = $2 + len;
                } else {
                    $2 = $3 - len;
                };
                print
            }' \
            | gzip \
            > $out
    fi
}

win_size=200
new_genes=$win_dir/$gen\_$win_size\bp_lengths.bed.gz
gene_wins=$win_dir/$gen\_4_TSS_pAS_$win_size\bp.bed.gz

adjust_gene_lengths $sep_0k $win_size $new_genes

make_windows $new_genes "-w $win_size" $gene_wins

win_size=20
new_genes=$win_dir/$gen\_$win_size\bp_lengths.bed.gz
gene_wins=$win_dir/$gen\_4_TSS_pAS_$win_size\bp.bed.gz

adjust_gene_lengths $sep_0k $win_size $new_genes

make_windows $new_genes "-w $win_size" $gene_wins

#=====PAUSING_ZONES=====





#<<=====BODY_WINDOWS=====

# Created bed files that include 40 windows of variable length for the
# region from +500bp downstream of the TSS to -500bp upstream of the pAS
wins_4=$win_dir/$gen\_4_+500bp_-500bp_40w.bed.gz

make_windows $body_4 "-n 40" $wins_4


# Created bed files that include 30 windows of variable length for the
# region from the TSS to the pAS
wins_4=$win_dir/$gen\_4_TSS_pAS_30w.bed.gz

make_windows $genes_bed "-n 30" $wins_4

#=====BODY_WINDOWS=====





#<<=====pAS_WINDOWS===== 

# Created bed files that include 100 100bp windows for the region +/-5kb
# around the pAS
wins_3=$win_dir/$gen\_3_-5kb_+5kb_100bp.bed.gz

make_windows $pAS_5k_5k "-w 100" $wins_3


# Created bed files that include 200 50bp windows for the region +/-5kb
# around the pAS
wins_3=$win_dir/$gen\_3_-5kb_+5kb_50bp.bed.gz

make_windows $pAS_5k_5k "-w 50" $wins_3


# Created bed files that include 50 200bp windows for the region +/-5kb
# around the pAS
wins_3=$win_dir/$gen\_3_-5kb_+5kb_200bp.bed.gz

make_windows $pAS_5k_5k "-w 200" $wins_3

#=====pAS_WINDOWS=====





# <<=====543_WINDOWS=====
# 
# # These files include 200 50bp windows for the region from -5kb to +5kb
# # around the TSS, 40 windows of variable length for the region from +500bp
# # from the TSS to -500bp from the pAS, and 200 50bp windows for the
# # region from -5kb to +5kb around the pAS
# 
# wins_5=$win_dir/$gen\_5_-5kb_+5kb_50bp.bed.gz
# wins_4=$win_dir/$gen\_4_+500bp_-500bp_40w.bed.gz
# wins_3=$win_dir/$gen\_3_-5kb_+5kb_50bp.bed.gz
# wins_543=$win_dir/$gen\_ChIP_543.bed.gz
# 
# create_543 \
#     $wins_5 110 \
#     $wins_4 40 \
#     $wins_3 91 \
#     $wins_543
# 
# 
# # These files include 25 200bp windows for the region from -5kb to the
# # TSS and 25 200bp windows for the region from the pAS to +5kb
# wins_5=$win_dir/$gen\_5_-5kb_TSS_200bp.bed.gz
# wins_4=$win_dir/$gen\_4_TSS_pAS_30w.bed.gz
# wins_3=$win_dir/$gen\_3_pAS_+5kb_200bp.bed.gz
# wins_543=$win_dir/$gen\_Bru_543.bed.gz
# 
# create_543 \
#     $wins_5 25 \
#     $wins_4 30 \
#     $wins_3 26 \
#     $wins_543
# 
# =====543_WINDOWS=====





# <<=====54_WINDOWS=====
# 
# # These files include 55 100bp windows for the region from -5kb to +500bp
# # downstream of the TSS and 199 500bp windows for the region from +500bp
# # to +100kb downstream of the TSS
# wins_5=$win_dir/$gen\_5_-5kb_+5kb_100bp.bed.gz
# wins_4=$win_dir/$gen\_5_+500bp_+100kb_500bp.bed.gz
# wins_54=$win_dir/$gen\_ChIP_54.bed.gz
# 
# create_543 \
#     $wins_5 55 \
#     $wins_4 199 \
#     $wins_54
# 
# 
# # These files include 50 100bp windows for the region from -5kb to the TSS
# # and 200 500bp windows for the region from the TSS to +100kb downstream
# # of the TSS
# wins_5=$win_dir/$gen\_5_-5kb_+5kb_100bp.bed.gz
# wins_4=$win_dir/$gen\_5_TSS_+100kb_500bp.bed.gz
# wins_54=$win_dir/$gen\_Bru_54.bed.gz
# 
# create_543 \
#     $wins_5 50 \
#     $wins_4 200 \
#     $wins_54
# 
# =====54_WINDOWS=====





