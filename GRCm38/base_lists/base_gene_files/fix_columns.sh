#! /usr/bin/env bash

# This script adds a column with ensembl ID to bed file of genes
# This is required to make the genes bed file compatible with scripts
# copied from GRCh38

gns='GRCm38_genes.bed.gz'
fix='../GRCm38_genes_fixed.bed.gz'

zcat $gns \
    | awk -v FS='\t' -v OFS='\t' '{
        $9 = $8;
        $8 = $7;
        match($4, /ENSMUSG[0-9]+/);
        $7 = substr($4, RSTART, RLENGTH);
        print
    }' \
    | gzip \
    > $fix

