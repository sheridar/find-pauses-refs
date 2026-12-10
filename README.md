# gene_lists

This repository contains the workflow used to create the gene lists (bed files
for genes, gene regions, gene windows, and splice sites) that are used by the
[find-pauses](https://github.com/sheridar/find-pauses) pipeline.

The lists for human (GRCh38, Ensembl 95) and mouse (GRCm38, Ensembl 96) are
available for download, so the workflow only needs to be run to rebuild the
lists or to create lists for another genome or annotation.

* [Download the lists](#download-the-lists)
* [Create the lists](#create-the-lists)
* [Software](#software)
* [Config files](#config-files)
* [Files](#files)
* [Notes](#notes)


## Download the lists

The gene lists are available from Zenodo: `<ZENODO DOI>`

Each archive contains the lists for one genome. Extract the archive and use
the paths to the extracted files in the find-pauses config files.

```bash
tar -xf GRCh38_gene_lists_<version>.tar
```


## Create the lists

The workflow is run with [Snakemake](https://snakemake.readthedocs.io)
(version 7.24.0) using the config file for the genome. All steps are run in a
container with Singularity/Apptainer, see [Software](#software).

```bash
git clone https://github.com/sheridar/gene_lists
cd gene_lists

snakemake \
    --configfile configs/GRCh38.yaml \
    --cores 8 \
    --use-singularity
```

By default,

* the lists are written to `results/GRCh38`.
* the Ensembl GTF and genome sequence are downloaded to `resources/GRCh38`
  (about 4.5 GB). To use files that have already been downloaded, set `GTF`
  and `FASTA` in the config file, see [Input files](#input-files).
* the gene start coordinates are adjusted using the count tables in
  `inputs/GRCh38`. These tables are available from Zenodo with the lists
  (`gene_lists_inputs_<version>.tar`), extract this archive in the repository
  before running the workflow. To use your own reads, set `READS` in the config
  file, see [Gene start coordinates](#gene-start-coordinates).

Settings can also be changed on the command line, or with a second config file
that only includes the settings to change.

```bash
# Use local copies of the GTF and genome sequence, and write the lists to
# another directory
snakemake \
    --configfile configs/GRCh38.yaml \
    --config \
        OUT_DIR=/path/to/gene_lists \
        GTF=/path/to/ref/Homo_sapiens.GRCh38.95.gtf \
        FASTA=/path/to/ref/Homo_sapiens.GRCh38.dna.primary_assembly.UCSC.fa \
    --cores 8 \
    --use-singularity \
    --singularity-args "--bind /path/to"
```

Directories that are outside of the working directory, such as the reference
directory in the example above, must be made available in the container with
`--singularity-args "--bind ..."`.

Creating the lists for one genome takes about 30 minutes with 8 cores and
uses about 12 GB of memory. Use `-n` for a dry run that lists the steps that
will be run. A step is run again when its input files, its settings, or its
scripts in `src` have changed.

| rule | script | files created |
|---|---|---|
| `gene_starts` | `src/fix_gene_coords.sh` | `base_lists/base_gene_files`, gene list with adjusted starts |
| `base_lists` | `src/create_base_lists.sh` | `base_lists` |
| `gene_regions` | `src/create_gene_regions.sh` | `gene_regions` |
| `gene_windows` | `src/create_gene_windows.sh` | `gene_windows` |
| `splicing_lists` | `src/create_splicing_lists.sh` | `splicing_lists` |

A log file for each step, which includes the versions of the programs that
were used, is written to `OUT_DIR/GENOME/logs`.


## Software

All steps are run in the container that is listed in the config file
(`CONTAINER`). This is the container used for the find-pauses pipeline
(`rmsheridan/find-pauses:v1.3.0`), so Snakemake and Singularity/Apptainer are
the only software needed to run both the pipeline and this workflow.

Three programs that are used to create the lists are not included in versions
of the container before v1.3.0:

* gtfparse (python package, 1.2.1)
* gtfToGenePred (UCSC)
* genePredToBed (UCSC)

`docker/Dockerfile` adds these programs to v1.2.0 of the container.

```bash
docker build -t rmsheridan/find-pauses:v1.3.0 docker
```

To run the workflow without a container, leave out `--use-singularity`. The
following programs must then be installed: bedtools, R (tidyverse, valr,
docopt), python3 (gtfparse 1.2.1, pandas), gtfToGenePred, genePredToBed,
samtools, pigz, curl, GNU awk or mawk, and GNU sort, join, and gzip.

The workflow has been tested with Snakemake 7.24.0 in v1.2.0 of the
find-pauses container (bedtools v2.31.1, R 4.0.3, valr 0.6.4, python 3.7.12,
pandas 1.3.5, mawk 1.3.4) with gtfparse 1.2.1 and v349 of the UCSC tools
added. This
recreates the lists that are available for download, with the exception of
the exon frames (column 15) for a small number of transcripts in `pred.tsv`,
which depend on the version of gtfToGenePred. The exon frames are not used
to create the other files.


## Config files

A config file is provided for each genome in `configs`. The settings are
described in the config files.

### Input files

`GTF` and `FASTA` are the paths to the Ensembl GTF file and the genome
sequence. Files that exist are used as they are and are never modified. Files
that do not exist are downloaded from Ensembl (`ENSEMBL_RELEASE`), and are
checked with the checksums provided by Ensembl.

The sequence names in the genome sequence must match the chromosome names
used for the gene lists, which are the Ensembl names with `chr` added (`chr1`,
`chrX`, `chrMT`, `chrKI270728.1`). When the genome sequence is downloaded,
`chr` is added to the sequence names and a fasta index (`.fai`) is created.
The index is used as the chromosome sizes file.

### Gene start coordinates

The start coordinate of each gene is adjusted based on signal at the
transcript start sites annotated for the gene. Reads are counted for the
300 bp region downstream of the gene start and downstream of the start of
each transcript. The gene start is moved to the transcript start site with
the most reads, when this is greater than the number of reads for the
annotated gene start. The gene end coordinate is not changed.

The reads used for this are provided with `READS`, as a bed file or a bam
file.

The counts for each start site are saved in
`base_lists/base_gene_files/GENOME_genes_counts.bed.gz` and
`GENOME_transcripts_counts.bed.gz`. These tables can be provided with
`TSS_COUNTS` to create the lists when the reads are not available. This gives
the same lists as running the workflow with the reads. The tables can only be
used with the GTF file they were created with, this is checked when the
workflow is run.

### Regions and windows

The gene regions and gene windows that are created are listed in
`configs/regions.tsv` and `configs/windows.tsv`. To create other regions or
windows, add lines to these tables, the format is described in each table.


## Files

Files are written to `OUT_DIR/GENOME` and all file names start with the genome
name. All files are tab-delimited bed files with 0-based start coordinates
and are sorted by chromosome and start position (`sort -k1,1 -k2,2n` using the
locale `SORT_LOCALE`).

Gene names have the format `chrom:start-end(strand);gene ID|gene symbol`, e.g.
`chr1:923927-944581+;ENSG00000187634|SAMD11`. The coordinates in the name are
the coordinates of the gene after the start coordinate has been adjusted, and
the name is the same in every file.

### base_lists

| file | description |
|---|---|
| `HCT116_genes` (human), `genes_fixed` (mouse) | all genes with adjusted start coordinates. Columns: chrom, start, end, name, score (`.`), strand, gene ID, gene symbol, biotype |
| `1klong` | protein coding genes that are at least 1 kb long, the same 9 columns |
| `4_TSS_pAS` | the genes in `1klong`, columns 1-6. This is the list of genes used for all regions and windows |
| `0ksep`, `1ksep`, `2ksep`, `3ksep`, `5ksep` | genes in `4_TSS_pAS` that do not overlap another gene in the list (`0ksep`), or are at least 1, 2, 3, or 5 kb from the closest gene in the list. Genes on both strands are considered, genes that are not in `4_TSS_pAS` are not. A gene that is the only gene in the list on its chromosome or scaffold is not included |
| `TSSs`, `pASs` | 1 bp intervals for the first and last base of each gene in `4_TSS_pAS` |
| `snoRNAs`, `snRNAs`, `miRNAs`, `rRNAs` | genes with these biotypes, columns 1-6 |
| `filt.gtf` | GTF file filtered for transcripts with support level 1 or no support level, this is only created when `FILTERED_GTF` is set and is not used for the lists |
| `base_gene_files` | files used to adjust the gene start coordinates: genes and transcripts from the GTF, the 300 bp regions downstream of each start site (`TSSs`), and the read counts for these regions (`counts`, the last column is the number of reads) |

### gene_regions

Regions for each gene in `4_TSS_pAS`, columns 1-6. The file name describes the
region, the first number is the part of the gene the coordinates are relative
to (5, the TSS, 4, the gene body, 3, the pAS), followed by the start and
end of the region. For example, `5_-5kb_+5kb` is the region from 5 kb upstream
to 5 kb downstream of the TSS, and `4_+500bp_pAS` is the region from 500 bp
downstream of the TSS to the pAS. Genes that are too short to contain a region
are not included in the file. The regions are listed in `configs/regions.tsv`.

### gene_windows

Regions divided into windows. Columns: chrom, start, end, gene name, window
number, strand. Windows are numbered from the 5' end of the region, in the
direction of transcription. The file name includes the region, followed by
the window size (`_200bp`) or the number of windows (`_30w`). The windows are
listed in `configs/windows.tsv`.

`4_TSS_pAS_200bp` and `4_TSS_pAS_20bp` are windows for the genes in `0ksep`,
with the 3' end of each gene trimmed so the length is divisible by the window
size (`200bp_lengths`, `20bp_lengths`).

### splicing_lists

Exons, introns, and splice sites are created for all transcripts in the GTF,
regardless of the transcript support level.

| file | description |
|---|---|
| `pred.tsv`, `pred.bed` | transcripts in genePred and bed12 format (gtfToGenePred, genePredToBed), the names are `transcript ID;gene ID` |
| `exons` | one line for each exon of each transcript, with the intron downstream of the exon. Columns: chrom, start, end, exon name, exon number, strand, gene symbol, gene ID, gene name, transcript ID, exon coordinates, intron coordinates, exon length, intron length, biotype, splice site sequence |
| `introns` | one line for each intron of each transcript, with the exon upstream of the intron. The same columns, with the intron coordinates and name in columns 1-4. Only chromosomes 1-22, X, and Y (1-19, X, and Y for mouse) are included. Introns on scaffolds, 1 bp introns, and introns where the first or last two bases are not A, T, G, or C, are not included, and the exon upstream of these introns is not included in `exons` |
| `introns_filt` | the introns in `introns` where the intron and the upstream exon are both >50 bp, each intron is included once. Transcript IDs, exon coordinates, and exon lengths are separated by commas when the intron is present in more than one transcript |
| `5ss`, `3ss` | 1 bp intervals for the first (5' splice site) and last (3' splice site) base of each intron in `introns_filt`, each site is included once for each gene. Values are separated by semicolons when the site is shared by more than one intron |
| `5ss_50bp`, `3ss_50bp` | 100 bp regions around each splice site in `5ss` and `3ss` (the 50 bp upstream of the splice site base, the base, and the 49 bp downstream), only for regions that do not overlap the region for another site in the list |
| `5ss_50bp_1bp`, `3ss_50bp_1bp` | the regions in `5ss_50bp` and `3ss_50bp` divided into 1 bp windows, columns as described for gene windows |
| `5ss_all`, `3ss_all` | splice sites for all annotated introns, including the introns that are not included in `introns` and `introns_filt` |
| `5ss_2bp`, `3ss_2bp` | the region 2 bp upstream to 2 bp downstream (5 bp) of each splice site in `5ss_all` and `3ss_all`, columns 1-6. These are used to exclude pauses at splice sites |

Names in the splicing lists have the format
`coordinates;gene name;splice site sequence`, e.g.
`chr1:12227-12228;chr1:11868-14409+;ENSG00000223972|DDX11L1;GT-AG`. The
splice site sequence is the first two and last two bases of the intron and is
included once for each intron the site is part of (`GT-AG;GT-AG`), `NA` is
used when the sequence is not available.


## Notes

* The human and mouse lists were created at different times with slightly
  different versions of the scripts, and the files differ in the following
  ways. The settings that reproduce these differences are included in the
  config files.
    * the mouse exon, intron, and filtered intron bed files have column names
      as the first line (`EXON_INTRON_HEADER`).
    * the mouse exon and intron bed files include the gene start and end
      coordinates as two additional columns (`EXON_INTRON_GENE_COORDS`).
    * NA is used for transcripts that do not have a support level in the
      mouse `base_gene_files`, and the `genes` and `transcripts_TSSs` files
      have 11 columns instead of 9 (`SUPPORT_LEVEL`).
    * the filtered GTF is only present for mouse (`FILTERED_GTF`).
    * the gene list with adjusted start coordinates has a different name
      (`ADJUSTED_GENES_NAME`).
* The order of the lines in the gene lists depends on the locale that is used
  for sorting. When the lists are used with programs that require sorted
  input (e.g. `bedtools intersect -sorted`), the other files must be sorted
  with the same locale.
* `GRCh37` and `BDGP6` contain the scripts that were used to create lists for
  these genomes with an earlier version of the workflow. These are not
  maintained and are not used by this workflow.
* `extras/CHECK_MODIFIED_TSSs.Rmd` summarizes the genes that have adjusted
  start coordinates.
