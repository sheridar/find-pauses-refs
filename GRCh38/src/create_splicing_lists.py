#! /usr/bin/env python3

import sys
from gtfparse import read_gtf

# Need to subtract 1 from start position since gtf start is 1-based
def fetch_exons(gtf_in, tsl):
    gtf = read_gtf(gtf_in)

    gtf_dict = dict()

    lvl = list(range(1, int(tsl) + 1))
    lvl = [str(x) for x in lvl]

    for i, row in gtf.iterrows():
        if row['feature'] == 'gene':
            if row['gene_id'] not in gtf_dict:
                gtf_dict[row['gene_id']] = {
                    'chrom':  'chr' + str(row['seqname']),
                    'start':  str(row['start'] - 1),        # subtract 1 from start
                    'end':    str(row['end']),
                    'sym':    row['gene_name'],
                    'strand': row['strand'],
                    'g_type': row['gene_biotype']
                }

        elif (row['feature'] == 'exon') & (row['transcript_support_level'] in lvl):
            g_id   = row['gene_id']
            g_info = gtf_dict[g_id]
    
            chrom  = g_info['chrom']
            start  = g_info['start']
            end    = g_info['end']
            sym    = g_info['sym']
            strand = g_info['strand']
            g_type = g_info['g_type']

            ex_st = str(row['start'] - 1)                   # subtract 1 from start
            ex_en = str(row['end']) 
            num   = str(row['exon_number'])
            trx   = row['transcript_name']
    
            g_name = g_id + "|" + sym
            g_name = chrom + ":" + start + "-" + end + strand + ";" + g_name
    
            print(
                "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s" %
                (chrom, ex_st, ex_en, g_name, num, strand, sym, trx, g_type)
            )

fetch_exons(sys.argv[1], sys.argv[2])


