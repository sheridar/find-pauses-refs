#! /usr/bin/env bash

module load bedtools


# Function to filter gtf
filter_genes() {
    local in_bed=$1
    local filt="$2"
    local out_bed=$3

    if [ ! -s $out_bed ]
    then
        zcat $in_bed \
            | awk -v filt="$filt" '$9 == filt' \
            | sort -k1,1 -k2,2n \
            | cut -f 1-6 \
            | gzip \
            > $out_bed
    fi
}


# Function to run bedtools closest
# A distance of 0 indicates overlap
get_closest() {
    local in_bed=$1
    local dist=$2
    local out_bed=$3

    local args='-k 2 -d'

    if [[ $# > 3 ]]
    then
        local args="$args $4"
    fi

    if [ ! -s $out_bed ]
    then
        ncol=$(zcat -f $in_bed |  awk '$NR == 1 {print NF}')

        bedtools closest -a $in_bed -b $in_bed -k 2 -d $args \
            | awk -v dist=$dist '$NF != 0 && $NF >= dist' \
            | cut -f1-$ncol \
            | sort -k1,1 -k2,2n -k3,3n -k6,6 -u \
            | gzip \
            > $out_bed
    fi
}


# Function to run bedtools slop 
bedtools_slop() {
    local bed=$1
    local chrom_sizes=$2
    local left=$3
    local right=$4
    local out_bed=$5

    if [ ! -s $out_bed ]
    then
        zcat -f $bed \
            | bedtools slop -s -i - -g $chrom_sizes -l $left -r $right \
            | sort -k1,1 -k2,2n \
            | gzip \
            > $out_bed
    fi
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

    if [ ! -s $out_bed ]
    then 
        local tmp_1=$(mktemp tmp_1.XXXXX)
        local tmp_2=$(mktemp tmp_2.XXXXX)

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
    fi
}


# Function to generate 543' bed files 
create_543() {
    local bed_5=$1
    local max_win_5=$2
    local bed_4=$3
    local tot_win_4=$4
    local bed_3=$5
    local min_win_3=$6

    local out_bed=$5

    if [[ $7 != "" ]]
    then 
        local out_bed=$7
    fi

    if [ ! -s $out_bed ]
    then
        local tmp=$(mktemp tmp_543.XXXXX)

        cat $bed_5 \
            | awk -v max_5=$max_win_5 '$5 <= max_5' \
            > $tmp

        cat $bed_4 \
            | awk -v max_5=$max_win_5 -v OFS="\t" '{ $5 = $5 + max_5; print }' \
            >> $tmp

        if [[ $7 != "" ]]
        then
            cat $bed_3 \
                | awk -v max_5=$max_win_5 -v tot_4=$tot_win_4 -v min_3=$min_win_3 -v OFS="\t" \
                    '( $5 >= min_3 ) { $5 = $5 + ( max_5 + tot_4 - min_3 + 1 ); print }' \
                >> $tmp
        fi

        cat $tmp \
            | sort -k1,1 -k2,2n \
            > $out_bed

        rm $tmp
    fi
}



