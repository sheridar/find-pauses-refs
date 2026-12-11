#! /usr/bin/env bash

# Shared setup for the gene list scripts
# * This file is sourced at the start of every step. It checks the variables
#   that are set by the Snakefile, sets the locale that is used for sorting,
#   creates a directory for temporary files, defines the paths of the files
#   that are shared between steps, and loads the functions in list_funs.sh.

set -o pipefail -o nounset -o errexit


# Variables set by the Snakefile
: "${gen:?gen is not set}"                  # genome name, used as file prefix
: "${out_dir:?out_dir is not set}"          # output directory for this genome
: "${src_dir:?src_dir is not set}"          # directory containing the scripts
: "${chrom_sizes:?chrom_sizes is not set}"  # chromosome sizes (fasta index)
: "${genes_list:?genes_list is not set}"    # name of the gene list


# Locale
# * The order of the lines in the gene lists depends on the locale that is
#   used by sort (and join). This is the locale used by the find-pauses
#   pipeline, so the lists can be used with bedtools -sorted.
sort_locale=en_US.UTF-8
locales=$(locale -a 2> /dev/null | tr -d '_-' || true)

if ! echo "$locales" | grep -ixF "$(echo "$sort_locale" | tr -d '_-')" > /dev/null
then
    echo "ERROR: the locale $sort_locale is not available" >&2
    exit 1
fi

export LC_ALL=$sort_locale


# Temporary files
# * Temporary files are written to a new directory that is removed when the
#   script exits. TMPDIR is set so sort and R also use this directory.
tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/gene_lists.XXXXXX")

trap 'rm -rf "$tmp_dir"' EXIT

export TMPDIR=$tmp_dir


# Output directories
base_dir=$out_dir/base_lists
base_gene_dir=$base_dir/base_gene_files
reg_dir=$out_dir/gene_regions
win_dir=$out_dir/gene_windows
splice_dir=$out_dir/splicing_lists


# Files that are shared between steps
genes=$base_dir/${gen}_${genes_list}.bed.gz  # genes_adjusted or genes_annotated
genes_bed=$base_dir/${gen}_4_TSS_pAS.bed.gz   # protein coding genes >=1 kb
sep_0k=$base_dir/${gen}_0ksep.bed.gz          # non-overlapping genes
TSSs=$base_dir/${gen}_TSSs.bed.gz
pASs=$base_dir/${gen}_pASs.bed.gz


# Function to check that the required programs are available
check_tools() {
    local tool

    for tool in "$@"
    do
        if ! command -v "$tool" > /dev/null
        then
            echo "ERROR: $tool was not found, see the software section of the README" >&2
            exit 1
        fi
    done
}

check_tools bedtools awk sort gzip


# Record the software versions in the log
{
    echo "==== $(basename "$0")  $(date)  host=$(hostname)"
    echo "genome=$gen  out_dir=$out_dir  locale=$LC_ALL"
    echo "bedtools: $(bedtools --version)"
    echo "awk: $(awk -W version 2>&1 | sed -n 1p)"
    echo "sort: $(sort --version | sed -n 1p)"
} >&2


# Functions
source "$src_dir/list_funs.sh"
