#! /usr/bin/env bash

set -o pipefail -o nounset -o errexit -x

base_gene_dir=$base_dir/base_gene_files

mkdir -p $base_gene_dir



# Filter GTF file to only include high confidence annotations
gtf="$gtf_dir/$spec.$gen.$rel.gtf"
gtf_filt="$base_dir/${gen}_filt.gtf"
 
if [ ! -s "$gtf_filt" ]
then
    cat "$gtf" \
        | awk -v FS="\t" -v OFS="\t" \
            '$9 ~ "transcript_support_level \"1\"" || $9 ~ "transcript_support_level \"1 " || $9 !~ "transcript_support_level"' \
        > "$gtf_filt"
fi


# Created base gene and transcript lists from gtf
# need to subtract 1 from start position since gtf start is 1-based
gtf_genes=$base_gene_dir/$gen\_genes.bed.gz
trns=$base_gene_dir/$gen\_transcripts.bed.gz

if [ ! -s $trns ]
then
    $src_dir/create_base_lists.py $gtf 'gene' \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $gtf_genes

    $src_dir/create_base_lists.py $gtf 'transcript' \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $trns
fi


# Create bed files for 300 bp downstream of TSS for genes and transcripts
g_tss=$base_gene_dir/$gen\_genes_TSSs.bed.gz
t_tss=$base_gene_dir/$gen\_transcripts_TSSs.bed.gz
sz=300

if [ ! -s $t_tss ]
then
    zcat $gtf_genes \
        | awk -v OFS="\t" '{$10 = $2; $11 = $3; print}' \
        | bedtools flank -g $chrom_sizes -i - -l 1 -r 0 -s \
        | bedtools flank -g $chrom_sizes -i - -l 0 -r $sz -s \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $g_tss

    zcat $trns \
        | bedtools flank -g $chrom_sizes -i - -l 1 -r 0 -s \
        | bedtools flank -g $chrom_sizes -i - -l 0 -r $sz -s \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $t_tss
fi


# Generate reads bed file
reads_from=$reads_dir/$reads_file
reads_name=$(basename -s '.bam' $reads_from)
reads=$base_gene_dir/${reads_name}.bed.gz

if [ ! -s $reads ]
then
    bamToBed -i $reads_from \
        | awk -v OFS="\t" '{
            if ($1 !~ "^chr") {
                $1 = "chr"$1
            };
            print $0, $3 - $2
        }' \
        | sort -S1G --parallel=6 -k1,1 -k2,2n \
        | pigz -p 6 \
        > $reads
fi


# Count reads for each gene and transcript TSS region
g_counts=$base_gene_dir/$gen\_genes_counts.bed.gz
t_counts=$base_gene_dir/$gen\_transcripts_counts.bed.gz

if [ ! -s $t_counts ]
then
    zcat $reads \
        | bedtools intersect -a $g_tss -b - -sorted -wa -c -s \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $g_counts
    
    zcat $reads \
        | bedtools intersect -a $t_tss -b - -sorted -wa -c -s \
        | sort -k1,1 -k2,2n \
        | gzip \
        > $t_counts
fi


# Join transcript and gene TSS counts
g_join=$base_gene_dir/$gen\_genes_join.bed.gz

if [ ! -s $g_join ]
then
    g_tmp=$(mktemp genes.XXXXX)
    t_tmp=$(mktemp trns.XXXXX)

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
fi


# Adjust gene coordinates based on TSS signal
# for a new start coordinate to be used, the signal within 300 bp must be
# greater than the signal within the same region for the original gene
# start
genes=$base_dir/$gen\_genes_fixed.bed.gz

if [ ! -s $genes ]
then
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
fi


