#! /usr/bin/env python3

import sys
from gtfparse import read_gtf

# Need to subtract 1 from start position since gtf start is 1-based
def fetch_genes(gtf_in):
    gtf = read_gtf(gtf_in)

    gtf_dict = dict()

    for i, row in gtf.iterrows():
        if row['feature'] == 'gene':
            chrom  = 'chr' + str(row['seqname'])
            start  = str(row['start'] - 1)  # subtract 1 from start
            end    = str(row['end'])
            sym    = row['gene_name']
            strand = row['strand']
            g_id   = row['gene_id']
            g_type = row['gene_biotype']

            g_name = g_id + "|" + sym
            g_name = chrom + ":" + start + "-" + end + strand + ";" + g_name

            print(
                "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s" %
                (chrom, start, end, g_name, ".", strand, g_id, sym, g_type)
            )

fetch_genes(sys.argv[1])




