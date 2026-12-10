#! /usr/bin/env bash

# Filter GTF file to only include high confidence annotations
# * Lines for transcripts with support level 1, and lines that do not have a
#   support level, are kept.
# * The filtered GTF is not used to create the gene lists, it is only created
#   when FILTERED_GTF is set in the config.
# * The following variable is set by the Snakefile in addition to the
#   variables listed in common.sh
#   gtf  Ensembl GTF file

source "$src_dir/common.sh"

set -x

mkdir -p $base_dir

gtf_filt="$base_dir/${gen}_filt.gtf"

cat "$gtf" \
    | awk -v FS="\t" -v OFS="\t" \
        '$9 ~ "transcript_support_level \"1\"" || $9 ~ "transcript_support_level \"1 " || $9 !~ "transcript_support_level"' \
    > "$gtf_filt"
