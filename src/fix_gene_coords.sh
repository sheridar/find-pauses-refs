#! /usr/bin/env bash

# Adjust gene start coordinates based on TSS signal
# * The following variables are set by the Snakefile in addition to the
#   variables listed in common.sh
#   gtf            Ensembl GTF file
#   support_level  how transcripts without a support level are written,
#                  'empty' or 'NA', see below
#   reads          bed or bam file with reads used to count TSS signal, leave
#                  empty to use the count tables instead
#   counts_genes   table with read counts for gene TSS regions
#   counts_trns    table with read counts for transcript TSS regions
#   threads        number of threads used to convert a bam file

source "$src_dir/common.sh"

set -x

check_tools python3 join

if ! python3 -c 'import gtfparse' 2> /dev/null
then
    echo "ERROR: the python package gtfparse was not found, see the software section of the README" >&2
    exit 1
fi

echo "python: $(python3 --version 2>&1), $(python3 -c 'import gtfparse, pandas; print("gtfparse", gtfparse.__version__ + ", pandas", pandas.__version__)' 2> /dev/null)" >&2

mkdir -p $base_gene_dir


# Columns included in the gene and transcript bed files
# * create_base_lists.py writes 11 columns, columns 10-11 are the transcript
#   ID and the transcript support level.
# * 'empty', the support level is left empty for transcripts that do not have
#   one. Only columns 1-9 are kept for genes, and only columns 1-9 are used
#   for the transcript TSS regions, since bedtools will not accept rows that
#   have an empty last column (Differing number of BED fields encountered).
# * 'NA', NA is written for transcripts that do not have a support level and
#   all columns are kept.
if [[ $support_level == 'NA' ]]
then
    py_args='NA'

    trim_columns() { cat; }

elif [[ $support_level == 'empty' ]]
then
    py_args=''

    trim_columns() { cut -f 1-9; }

else
    echo "ERROR: support_level must be 'empty' or 'NA', found '$support_level'" >&2
    exit 1
fi


# Created base gene and transcript lists from gtf
# need to subtract 1 from start position since gtf start is 1-based
gtf_genes=$base_gene_dir/$gen\_genes.bed.gz
trns=$base_gene_dir/$gen\_transcripts.bed.gz

python3 $src_dir/create_base_lists.py $gtf 'gene' $py_args \
    | trim_columns \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $gtf_genes

python3 $src_dir/create_base_lists.py $gtf 'transcript' $py_args \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $trns


# Create bed files for 300 bp downstream of TSS for genes and transcripts
g_tss=$base_gene_dir/$gen\_genes_TSSs.bed.gz
t_tss=$base_gene_dir/$gen\_transcripts_TSSs.bed.gz
sz=300

zcat $gtf_genes \
    | awk -v OFS="\t" '{$10 = $2; $11 = $3; print}' \
    | bedtools flank -g $chrom_sizes -i - -l 1 -r 0 -s \
    | bedtools flank -g $chrom_sizes -i - -l 0 -r $sz -s \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $g_tss

zcat $trns \
    | trim_columns \
    | bedtools flank -g $chrom_sizes -i - -l 1 -r 0 -s \
    | bedtools flank -g $chrom_sizes -i - -l 0 -r $sz -s \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $t_tss


# Count reads for each gene and transcript TSS region
# * The counts are either calculated from a reads file, or provided as tables
#   that were calculated previously, so the lists can be created when the
#   reads are not available.
g_counts=$base_gene_dir/$gen\_genes_counts.bed.gz
t_counts=$base_gene_dir/$gen\_transcripts_counts.bed.gz

if [[ -n "$reads" ]]
then
    # Generate reads bed file
    # * a bam file is converted to a bed file
    # * a bed file is used as provided, it must be sorted by chromosome and
    #   start position (sort -k1,1 -k2,2n) using the same locale that is used
    #   for the gene lists
    if [[ $reads == *.bam ]]
    then
        reads_bed=$tmp_dir/reads.bed.gz

        bamToBed -i $reads \
            | awk -v OFS="\t" '{
                if ($1 !~ "^chr") {
                    $1 = "chr"$1
                };
                print $0, $3 - $2
            }' \
            | sort -S1G --parallel=$threads -k1,1 -k2,2n \
            | pigz -p $threads \
            > $reads_bed
    else
        reads_bed=$reads
    fi

    zcat -f $reads_bed \
        | bedtools intersect -a $g_tss -b - -sorted -wa -c -s \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $g_counts

    zcat -f $reads_bed \
        | bedtools intersect -a $t_tss -b - -sorted -wa -c -s \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $t_counts

else
    # Use count tables
    # * the TSS regions in the count tables must be the regions that were
    #   created above, this is not the case when the tables were made with a
    #   different GTF file or different settings
    check_counts() {
        local counts=$1
        local tss=$2

        local ncol=$(zcat $tss | awk -v FS="\t" 'NR == 1 {print NF}')

        if ! cmp -s <(zcat -f $counts | cut -f 1-$ncol) <(zcat $tss)
        then
            echo "ERROR: the TSS regions in $counts do not match the regions created from $gtf" >&2
            exit 1
        fi
    }

    check_counts $counts_genes $g_tss
    check_counts $counts_trns  $t_tss

    zcat -f $counts_genes \
        | gzip \
        > $g_counts

    zcat -f $counts_trns \
        | gzip \
        > $t_counts
fi


# Join transcript and gene TSS counts
g_join=$base_gene_dir/$gen\_genes_join.bed.gz

g_tmp=$(mktemp -p "$tmp_dir" genes.XXXXX)
t_tmp=$(mktemp -p "$tmp_dir" trns.XXXXX)

zcat $g_counts \
    | sort -k 7,7 \
    > $g_tmp

zcat $t_counts \
    | awk -v FS="\t" -v OFS="\t" '{print $2, $3, $7, $NF}' \
    | sort -k3,3 \
    > $t_tmp

join $g_tmp $t_tmp -t $'\t' -1 7 -2 3 \
    | gzip \
    > $g_join

rm "$g_tmp" "$t_tmp"


# Adjust gene coordinates based on TSS signal
# for a new start coordinate to be used, the signal within 300 bp must be
# greater than the signal within the same region for the original gene
# start
zcat $g_join \
    | sort -k1,1 -k15,15n \
    | bedtools groupby -i - -g 1 -c 2,3,4,5,6,7,8,9,10,11,12,13,14,15 -o last \
    | awk -v FS="\t" -v OFS="\t" '{
        chrom  = $2;
        start  = $10;
        end    = $11;
        strand = $7;
        score  = $6;
        id     = $1;
        sym    = $8;
        type   = $9;
        if ($15 > $12 && strand == "+") {
            start = $13;
        } else if ($15 > $12 && strand == "-") {
            end = $14;
        };
        name = chrom":"start"-"end""strand";"id"|"sym;

        print chrom, start, end, name, score, strand, id, sym, type
    }' \
    | sort -k1,1 -k2,2n \
    | gzip \
    > $genes
