#! /usr/bin/env bash

# Functions used to create the gene lists
# * This file is sourced by common.sh, temporary files are written to
#   $tmp_dir.


# Function to filter gtf
filter_genes() {
    local in_bed=$1
    local filt="$2"
    local out_bed=$3

    zcat $in_bed \
        | awk -v filt="$filt" '$9 == filt' \
        | sort -k1,1 -k2,2n \
        | cut -f 1-6 \
        | gzip \
        > $out_bed
}


# Function to identify genes that are at least dist bp from the closest other
# gene in the file
# * bedtools closest reports each gene itself (distance 0) and the closest
#   other gene, a distance of 0 for another gene indicates overlap
# * a gene that is the only gene on its chromosome has no other gene and is
#   kept
get_closest() {
    local in_bed=$1
    local dist=$2
    local out_bed=$3

    # Only keep the columns present in the input file
    ncol=$(zcat -f $in_bed | awk -v FS="\t" 'NR == 1 {print NF}')

    bedtools closest -a $in_bed -b $in_bed -k 2 -d \
        | awk -v FS="\t" -v OFS="\t" -v dist=$dist -v n=$ncol '
            {
                a = $1; b = $(n + 1)
                for (i = 2; i <= n; i++) { a = a OFS $i; b = b OFS $(n + i) }
                if (!(a in other)) other[a] = 0
                if (a == b) next
                other[a]++
                if ($NF != 0 && $NF >= dist) print a
            }
            END { for (a in other) if (other[a] == 0) print a }' \
        | sort -k1,1 -k2,2n -k3,3n -k6,6 -u \
        | gzip \
        > $out_bed
}


# Function to run bedtools slop
bedtools_slop() {
    local bed=$1
    local chrom_sizes=$2
    local left=$3
    local right=$4
    local out_bed=$5

    # Intervals that are too short for the requested region are removed
    # before running bedtools slop. When -l/-r are negative and remove more
    # bases than the interval contains, bedtools slop does not drop the
    # interval, it returns the swapped coordinates (or a 1 bp interval), which
    # lie outside of the requested region. The interval is also removed if the
    # region is completely beyond the end of the chromosome.
    zcat -f $bed \
        | awk -v FS="\t" -v left=$left -v right=$right '
            NR == FNR { size[$1] = $2; next }
            {
                if ($6 == "-") { start = $2 - right; end = $3 + left  }
                else           { start = $2 - left;  end = $3 + right }
                if (start < 0) start = 0
                if ($1 in size && end > size[$1]) end = size[$1]
            }
            end > start' $chrom_sizes - \
        | bedtools slop -s -i - -g $chrom_sizes -l $left -r $right \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $out_bed
}


# Function to make windows
make_windows() {
    local bed=$1
    local num=$2
    local out_bed=$3

    run_make_wins() {
        local strand=$1
        local flags=""

        if [[ $strand == "-" ]]
        then
            local flags="-reverse"
        fi

        cat $tmp_1 \
            | awk -v strand=$strand '$6 == strand' \
            | bedtools makewindows -i srcwinnum -b - $num $flags \
            | awk -v OFS="\t" -v strand=$strand '{gsub("\*_", "\t", $4); print $0, strand}' \
            >> $tmp_2
    }

    local tmp_1=$(mktemp -p "$tmp_dir" tmp_1.XXXXX)
    local tmp_2=$(mktemp -p "$tmp_dir" tmp_2.XXXXX)

    zcat $bed \
        | awk -v OFS="\t" '{ $4 = $4"*"; print }' \
        | sort -k1,1 -k2,2n \
        > $tmp_1

    run_make_wins "+"
    run_make_wins "-"

    cat $tmp_2 \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $out_bed

    rm $tmp_1 $tmp_2
}
