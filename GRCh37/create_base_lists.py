#! /usr/bin/env python3

from gtfparse import read_gtf

gtf = '/beevol/home/rbilab/ref/annotation/human/GRCh37/gtf/'
gtf = gtf + 'Homo_sapiens.GRCh37.87.gtf'

df = read_gtf(gtf)

df = df[df['feature'] == 'gene']

for i, row in df.iterrows():
    print("chr%s\t%s\t%s\tchr%s:%s-%s%s;%s|%s\t.\t%s\t%s\t%s" % (row['seqname'], row['start'], row['end'], row['seqname'], row['start'], row['end'], row['strand'], row['gene_id'], row['gene_name'], row['strand'], row['gene_name'], row['transcript_biotype']))



