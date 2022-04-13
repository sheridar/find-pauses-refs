#! /usr/bin/env bash

bedtools closest -s -k 1 -D a \
    -a GRCh38_genes.bed.gz \
    -b ../GRCh38_HCT116_genes.bed.gz \
    | awk '$8 == $17 && ($2 != $11 || $3 != $12) && $9 == "protein_coding"' \
    | awk -v OFS="\t" '{print $0, $2 - $11, $3 - $12}' \
    > AFFECTED_GENES.bed
