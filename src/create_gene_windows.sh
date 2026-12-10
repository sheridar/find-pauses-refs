#! /usr/bin/env bash

# Create gene window bed files
# * The windows are listed in the windows table, see configs/windows.tsv
# * The following variable is set by the Snakefile in addition to the
#   variables listed in common.sh
#   windows_table  table listing the windows to create

source "$src_dir/common.sh"

set -x

mkdir -p $win_dir


# Adjusted coordinates for non-overlapping genes so they are divisible by
# the window size. If coordinates are not adjusted, when creating windows
# for the entire gene, there will be a window at the end (or beginning for
# - strand) that is smaller than the window size.
adjust_gene_lengths() {
    local genes=$1
    local win_size=$2
    local out=$3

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
}


while IFS=$'\t' read -r name source option size <&3
do
    # Skip comments and empty lines
    if [[ -z "$name" || "$name" == \#* ]]
    then
        continue
    fi

    if [[ "$option" != '-w' && "$option" != '-n' ]]
    then
        echo "ERROR: option for windows $name must be -w or -n, found '$option'" >&2
        exit 1
    fi

    case "$source" in
        genes)
            in_bed=$genes_bed
            ;;
        0ksep_lengths)
            if [[ "$option" != '-w' ]]
            then
                echo "ERROR: 0ksep_lengths can only be used with -w ($name)" >&2
                exit 1
            fi

            in_bed=$win_dir/${gen}_${size}bp_lengths.bed.gz

            adjust_gene_lengths $sep_0k $size $in_bed
            ;;
        *)
            in_bed=$reg_dir/${gen}_$source.bed.gz
            ;;
    esac

    make_windows $in_bed "$option $size" $win_dir/${gen}_$name.bed.gz

done 3< "$windows_table"
