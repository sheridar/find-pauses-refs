#! /usr/bin/env bash

# Create gene region bed files
# * The regions are listed in the regions table, see configs/regions.tsv
# * The following variable is set by the Snakefile in addition to the
#   variables listed in common.sh
#   regions_table  table listing the regions to create

source "$src_dir/common.sh"

set -x

mkdir -p $reg_dir

while IFS=$'\t' read -r name source left right <&3
do
    # Skip comments and empty lines
    if [[ -z "$name" || "$name" == \#* ]]
    then
        continue
    fi

    case "$source" in
        TSSs)  in_bed=$TSSs ;;
        genes) in_bed=$genes_bed ;;
        pASs)  in_bed=$pASs ;;
        *)
            echo "ERROR: source for region $name must be TSSs, genes, or pASs, found '$source'" >&2
            exit 1
            ;;
    esac

    bedtools_slop $in_bed $chrom_sizes $left $right $reg_dir/${gen}_$name.bed.gz

done 3< "$regions_table"
