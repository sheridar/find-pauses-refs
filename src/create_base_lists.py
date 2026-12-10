#! /usr/bin/env python3

import sys
from gtfparse import read_gtf

# Usage: create_base_lists.py GTF FEATURE [NA]
# * FEATURE is the feature to print, 'gene' or 'transcript'
# * the last column is the transcript support level, this is left empty for
#   features that do not have one, include NA as the last argument to print
#   NA instead

# Need to subtract 1 from start position since gtf start is 1-based
def fetch_genes(gtf_in, feat, supp_na = ''):
    gtf = read_gtf(gtf_in)

    for i, row in gtf.iterrows():
        if row['feature'] == feat:
            chrom  = 'chr' + str(row['seqname'])
            start  = str(row['start'] - 1)  # subtract 1 from start
            end    = str(row['end'])
            sym    = row['gene_name']
            strand = row['strand']
            nm_id  = row[feat + '_id']
            g_id   = row['gene_id']
            g_type = row['gene_biotype']
            t_id   = row['transcript_id']
            supp   = row['transcript_support_level']

            if supp == '':
                supp = supp_na

            g_name = nm_id + "|" + sym
            g_name = chrom + ":" + start + "-" + end + strand + ";" + g_name

            print(
                "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s" %
                (chrom, start, end, g_name, ".", strand, g_id, sym, g_type, t_id, supp)
            )

fetch_genes(*sys.argv[1:4])
