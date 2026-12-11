# find-pauses-refs

This repository contains the workflow used to create the reference files that
are used by the [find-pauses](https://github.com/sheridar/find-pauses)
pipeline: the genome sequence, the bowtie2 index, the GTF, and the gene lists
(bed files for genes, gene regions, gene windows, and splice sites).

The files for human (GRCh38, Ensembl 95) are available for download, so the
workflow only needs to be run to rebuild the files or to create files for
another genome or annotation.

* [Download the files](#download-the-files)
* [Create the files](#create-the-files)
* [Software](#software)
* [Config files](#config-files)
* [Files](#files)
* [Notes](#notes)


## Download the files

The files are available from Zenodo: https://doi.org/10.5281/zenodo.25107679 (all versions; v1.0.0 is https://doi.org/10.5281/zenodo.25107680)

The record for each genome contains a separate archive for each type of file,
so only the files that are needed have to be downloaded. All archives extract
into the same directory structure, set `REF_DIR` in the find-pauses config to
this directory.

| archive | contents |
|---|---|
| `GRCh38_gene_lists_<version>.tar` | `gene_lists/GRCh38` |
| `GRCh38_genome_<version>.tar.gz` | `genome/GRCh38`, genome sequence and fasta index |
| `GRCh38_bowtie2_<version>.tar` | `bowtie2/GRCh38`, bowtie2 index |
| `GRCh38_annotation_<version>.tar.gz` | `annotation/GRCh38`, Ensembl GTF |
| `GRCh38_tss_counts_<version>.tar` | read counts used to adjust the gene start coordinates, only needed to recreate the gene lists |
| `GRCh38_md5sums.txt` | md5 checksums for the extracted files |

Each archive includes a `README.md` describing the files, in the directory the
archive creates. The archives are created from the output of the workflow with
`src/make_record.sh`.

```bash
mkdir refs
cd refs

tar -xf GRCh38_gene_lists_<version>.tar
tar -xzf GRCh38_genome_<version>.tar.gz
tar -xf GRCh38_bowtie2_<version>.tar

md5sum -c --ignore-missing GRCh38_md5sums.txt
```

### Using your own reference files

The genome sequence, bowtie2 index, and GTF do not need to be downloaded when
the same files are already available, set the paths to these files in the
find-pauses config. The files must be for the same assembly and annotation as
the gene lists (GRCh38, Ensembl 95 primary assembly).

* bowtie2 index, the sequence names can be the Ensembl names (`1`, `MT`) or
  the Ensembl names with `chr` added (`chr1`, `chrMT`), find-pauses adds `chr`
  to the names after alignment when it is not present. With the UCSC names
  (`chrM`, `chrUn_KI270728v1`), reads on the mitochondrial chromosome and on
  scaffolds will not match the gene lists.
* genome sequence and fasta index, the sequence names must be the Ensembl
  names with `chr` added, the names used for the gene lists.


## Create the files

The workflow is run with [Snakemake](https://snakemake.readthedocs.io)
(version 7.24.0) using the config file for the genome. All steps are run in a
container with Singularity/Apptainer, see [Software](#software).

```bash
git clone https://github.com/sheridar/find-pauses-gene-lists
cd find-pauses-gene-lists

snakemake \
    --configfile configs/GRCh38.yaml \
    --cores 8 \
    --use-singularity
```

By default,

* files are written to `refs` (`REF_DIR`), see [Files](#files).
* the Ensembl GTF and genome sequence are downloaded to
  `refs/annotation/GRCh38` and `refs/genome/GRCh38` (about 4.5 GB), and are
  checked with the md5 checksums in the config file. To use files that have
  already been downloaded, set `GTF` and `FASTA` in the config file, see
  [Input files](#input-files).
* the bowtie2 index is created in `refs/bowtie2/GRCh38`. Set `BOWTIE2_INDEX`
  to false to skip this step.
* the gene start coordinates are adjusted using the count tables that are
  available from Zenodo. Extract this archive in `inputs` before running the
  workflow (`mkdir inputs && tar -xf GRCh38_tss_counts_<version>.tar -C inputs`).
  To use your own reads, set `READS` in the config file, see
  [Gene start coordinates](#gene-start-coordinates).

Settings can also be changed on the command line, or with a second config file
that only includes the settings to change.

```bash
# Use local copies of the GTF and genome sequence, and write the lists to
# another directory
snakemake \
    --configfile configs/GRCh38.yaml \
    --config \
        REF_DIR=/path/to/refs \
        GTF=/path/to/ref/Homo_sapiens.GRCh38.95.gtf \
        FASTA=/path/to/ref/Homo_sapiens.GRCh38.dna.primary_assembly.UCSC.fa \
    --cores 8 \
    --use-singularity \
    --singularity-args "--bind /path/to"
```

Directories that are outside of the working directory, such as the reference
directory in the example above, must be made available in the container with
`--singularity-args "--bind ..."`.

Creating the gene lists for one genome takes about 30 minutes with 8 cores and
uses about 12 GB of memory. Creating the bowtie2 index takes about 45 minutes
with 16 cores and uses about 12 GB of memory. Use `-n` for a dry run that lists the steps that
will be run. A step is run again when its input files, its settings, or its
scripts in `src` have changed.

| rule | script | files created |
|---|---|---|
| `download_fasta`, `download_gtf` | `src/download_ensembl.sh` | `genome`, `annotation` |
| `bowtie2_index` | | `bowtie2` |
| `gene_starts` | `src/fix_gene_coords.sh` | `base_lists/base_gene_files`, gene list with adjusted starts |
| `base_lists` | `src/create_base_lists.sh` | `base_lists` |
| `gene_regions` | `src/create_gene_regions.sh` | `gene_regions` |
| `gene_windows` | `src/create_gene_windows.sh` | `gene_windows` |
| `splicing_lists` | `src/create_splicing_lists.sh` | `splicing_lists` |
| `md5sums` | | `GENOME_md5sums.txt` |

A log file for each step, which includes the versions of the programs that
were used, is written to `REF_DIR/logs/GENOME`.


## Software

All steps are run in the container that is listed in the config file
(`CONTAINER`). This is the container used for the find-pauses pipeline
(`rmsheridan/find-pauses:v1.4.0`), so Snakemake and Singularity/Apptainer are
the only software needed to run both the pipeline and this workflow. The
container is built from the Dockerfile in the find-pauses repository.

To run the workflow without a container, leave out `--use-singularity`. The
following programs must then be installed: bedtools, R (tidyverse, valr,
docopt), python3 (gtfparse 1.2.1, pandas), gtfToGenePred, genePredToBed,
samtools, bowtie2, pigz, curl, GNU awk or mawk, and GNU sort, join, and gzip.

The workflow has been tested with Snakemake 7.24.0 in v1.4.0 of the
find-pauses container (bedtools v2.31.1, R 4.0.3, valr 0.6.4, python 3.7.12,
pandas 1.3.5, gtfparse 1.2.1, bowtie2 2.5.1, samtools 1.12, UCSC tools 447).
This recreates the files that are available for download.


## Config files

A config file is provided for each genome in `configs`. The settings are
described in the config files.

### Input files

`GTF` and `FASTA` are the paths to the Ensembl GTF file and the genome
sequence, by default these are in `REF_DIR`. Files that exist are used as they
are and are never modified. Files that do not exist are downloaded from
Ensembl (`ENSEMBL_RELEASE`), and are checked with the checksums provided by
Ensembl and with `GTF_MD5` and `FASTA_MD5`.

The sequence names in the genome sequence must match the chromosome names
used for the gene lists, which are the Ensembl names with `chr` added (`chr1`,
`chrX`, `chrMT`, `chrKI270728.1`). When the genome sequence is downloaded,
`chr` is added to the sequence names and a fasta index (`.fai`) is created.
The index is used as the chromosome sizes file.

The bowtie2 index is created from the genome sequence with the Ensembl
sequence names (`chr` is removed), the find-pauses pipeline adds `chr` to the
names after alignment.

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

To create lists for a genome or annotation when reads are not available, set
`ADJUST_GENE_STARTS` to false. The annotated gene coordinates are then used,
and the gene list is named `genes_annotated` instead of `genes_adjusted`.

### Regions and windows

The gene regions and gene windows that are created are listed in
`configs/regions.tsv` and `configs/windows.tsv`. To create other regions or
windows, add lines to these tables, the format is described in each table.


## Files

Files are written to `REF_DIR`.

| directory | files |
|---|---|
| `genome/GENOME` | genome sequence with `chr` added to the Ensembl names, and fasta index |
| `bowtie2/GENOME` | bowtie2 index, the index prefix is `GENOME` |
| `annotation/GENOME` | Ensembl GTF |
| `gene_lists/GENOME` | gene lists, described below |
| `GENOME_md5sums.txt` | md5 checksums for all files for the genome |

All gene list file names start with the genome name. All files are tab-delimited bed files with 0-based start coordinates
and are sorted by chromosome and start position (`sort -k1,1 -k2,2n` using the
locale `en_US.UTF-8`, which is the locale used by the find-pauses pipeline).

Gene names have the format `chrom:start-end(strand);gene ID|gene symbol`, e.g.
`chr1:923927-944581+;ENSG00000187634|SAMD11`. The coordinates in the name are
the coordinates of the gene after the start coordinate has been adjusted, and
the name is the same in every file.

### base_lists

| file | description |
|---|---|
| `genes_adjusted` | all genes with adjusted start coordinates (`genes_annotated` when `ADJUST_GENE_STARTS` is false). Columns: chrom, start, end, name, score (`.`), strand, gene ID, gene symbol, biotype |
| `1klong` | protein coding genes that are at least 1 kb long, the same 9 columns |
| `4_TSS_pAS` | the genes in `1klong`, columns 1-6. This is the list of genes used for all regions and windows |
| `0ksep`, `1ksep`, `2ksep`, `5ksep` | genes in `4_TSS_pAS` that do not overlap another gene in the list (`0ksep`), or are at least 1, 2, or 5 kb from the closest gene in the list. Genes on both strands are considered, genes that are not in `4_TSS_pAS` are not. A gene that is the only gene in the list on its chromosome or scaffold is included |
| `TSSs`, `pASs` | 1 bp intervals for the first and last base of each gene in `4_TSS_pAS` |
| `snoRNAs`, `snRNAs`, `miRNAs`, `rRNAs` | genes with these biotypes, columns 1-6 |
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
the window size (`_200bp`). The windows are listed in `configs/windows.tsv`.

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
| `introns` | one line for each intron of each transcript, with the exon upstream of the intron. The same columns, with the intron coordinates and name in columns 1-4. Only chromosomes 1-22, X, and Y (1-19, X, and Y for mouse) are included. Introns on scaffolds, 1 bp introns, and introns where the first or last two bases are not A, T, G, or C, are not included, and the exon upstream of these introns is not included in `exons`. `exons` only includes chromosomes 1-22, X, Y, and MT (1-19, X, Y, and MT for mouse) |
| `5ss`, `3ss` | 1 bp intervals for the first (5' splice site) and last (3' splice site) base of each intron in `introns` where the intron and the upstream exon are both >50 bp, each site is included once for each gene. Values are separated by semicolons when the site is shared by more than one intron |
| `5ss_50bp`, `3ss_50bp` | 100 bp regions around each splice site in `5ss` and `3ss` (the 50 bp upstream of the splice site base, the base, and the 49 bp downstream), only for regions that do not overlap the region for another site in the list |
| `5ss_50bp_1bp`, `3ss_50bp_1bp` | the regions in `5ss_50bp` and `3ss_50bp` divided into 1 bp windows, columns as described for gene windows |
| `5ss_all`, `3ss_all` | splice sites for all annotated introns, including the introns that are not included in `introns` and the introns where the intron or the upstream exon is not >50 bp |
| `5ss_2bp`, `3ss_2bp` | the region 2 bp upstream to 2 bp downstream (5 bp) of each splice site in `5ss_all` and `3ss_all`, columns 1-6. These are used to exclude pauses at splice sites |

Names in the splicing lists have the format
`coordinates;gene name;splice site sequence`, e.g.
`chr1:12227-12228;chr1:11868-14409+;ENSG00000223972|DDX11L1;GT-AG`. The
splice site sequence is the first two and last two bases of the intron and is
included once for each intron the site is part of (`GT-AG;GT-AG`), `NA` is
used when the sequence is not available.


## Notes

* The order of the lines in the gene lists depends on the locale that is used
  for sorting. When the lists are used with programs that require sorted
  input (e.g. `bedtools intersect -sorted`), the other files must be sorted
  with the same locale.
