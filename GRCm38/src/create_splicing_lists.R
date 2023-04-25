suppressMessages(library(tidyverse, quietly = TRUE))
suppressMessages(library(bedr))
library(docopt)
library(valr)

doc <- "Usage: create_introns.R [--help] [--fa FASTA] [--sizes SIZES] [--genes GENES] [--pred PRED] [--out OUT] [--prefix PREFIX]

-f --fa FASTA         fasta file containing genome sequence
-c --sizes SIZES      chromosome sizes file
-g --genes GENES      bed file containing gene symbol and biotype to include in output files
-p --pred PRED        GenePred table containing transcripts
-o --out OUT          output directory
-r --prefix PREFIX    output file prefix
-h --help             display this help message"

opts <- docopt(doc)

print(opts)

# FUNCTIONS ----

# Function to add gene names to bed files
# * gene names and coordinates present in name come from provided gene list
# * note that coordinates in master gene list have been adjusted based on signal
# * this will cause some gene coordinates in gene list to differ from GTF
# * this will also cause some exons to have coordinates upstream of TSS
add_names <- function(bed_in) {
  res <- bed_in %>%
    separate(name, sep = ";", into = c("transcript", "gene_id")) %>%
    left_join(genes, by = "gene_id") %>%
    mutate(
      chrom     = str_c("chr", chrom),
      ex_coords = str_c(chrom, ":", start, "-", end),
      ex_name   = str_c(ex_coords, ";", name),
      ex_len    = end - start,
      in_coords = str_c(chrom, ":", in_start, "-", in_end),
      in_name   = str_c(in_coords, ";", name),
      in_len    = in_end - in_start
    ) %>%
    rename(
      "symbol"    = gene_name,
      "gene_name" = name
    ) %>%
    select(
      chrom,      start,     end,
      in_start,   in_end,    in_name,
      ex_name,    score,     strand,
      symbol,     gene_id,   gene_name,
      gene_start, gene_end,  transcript,
      ex_coords,  in_coords, ex_len,
      in_len,     biotype
    )
  
  res
}

# Function to create splice site bed files
# 5' splice site coordinates include the first base of the intron
# 3' splice site coordinates include the last base of the intron
get_splice_sites <- function(bed_in, site) {
  
  if (!site %in% c(5, 3)) {
    stop("Site must be either 5 or 3.")
  }
  
  # Collapse coordinates to 5' or 3' end
  left  <- 1
  right <- 0
  size  <- 1
  
  if (site == 3) {
    right <- left
    left  <- 0
    size  <- size * -1
  }
  
  res <- bed_in %>%
    bed_flank(genome = sizes, left = left, right = right, strand = TRUE) %>%
    group_by(strand) %>%
    bed_shift(genome = sizes, size = size)
  
  # Collapse sites with same coordinates into a single row
  # These originate from introns that have the 5' or 3' coordinate 
  # For these introns do the following to remove duplicate coordinates:
  # 1. Store the following columns as semicolon separated string,
  #    transcript, in_coords, in_len, ex_coords, ex_len, seq.
  #    Values separated by a comma are values from the same intron coordinates, but different transcript ID
  #    Values separated by a semicolon are from the same splice site coordinates, but different intron
  # 2. Use the lowest intron number
  grps <- c(
    "chrom",   "start",
    "end",     "name",
    "strand",  "symbol",
    "gene_id", "gene_name",
    "biotype"
  )
  
  collapse_grps <- c(
    "transcript", "in_coords",
    "in_len",     "ex_coords",
    "ex_len",     "seq"
  )
  
  res <- res %>%
    mutate(name = str_c(chrom, ":", start, "-", end, ";", gene_name)) %>%
    group_by(!!!syms(grps)) %>%
    summarize(
      across(all_of(collapse_grps), str_c, collapse = ";"),
      score = min(score),
      .groups = "drop"
    ) %>%
    mutate(name = str_c(name, ";", seq)) %>%
    select(all_of(colnames(bed_in))) %>%
    arrange(chrom, start)
  
  res
}

# LOAD FILES ----

# Load bed file with gene names and IDs
clmns <- c(
  "chrom",   "start",
  "end",     "name",
  "score",   "strand",
  "gene_id", "gene_name",
  "biotype"
)

genes <- opts$genes %>%
  read_tsv(col_names = clmns) %>%
  dplyr::select(
    gene_start = start,
    gene_end = end,
    name, gene_id,
    gene_name, biotype
  )

# Load chromosome sizes file
sizes <- read_genome(opts$sizes)

# Load bed12 file
pred <- read_bed12(opts$pred)

# CREATE TABLES ----

# Create file with exon and intron coordinates
exs_ins <- pred %>%
  bed12_to_exons() %>%
  group_by(name) %>%
  mutate(    
    in_start = ifelse(strand == "+", end, lag(end)),
    in_end   = ifelse(strand == "+", lead(start), start),
    in_start = ifelse(is.na(in_end), NA, in_start),
    in_end   = ifelse(is.na(in_start), NA, in_end)
  ) %>%
  ungroup() %>%
  filter(in_start < in_end | is.na(in_start)) %>%
  add_names()

# Get splice site sequences
# get.fasta does not like the orphan chromosomes
seqs <- exs_ins %>%
  mutate(name = ".", score = ".") %>%
  select(chrom, start = in_start, end = in_end, name, score, strand) %>%
  filter(!is.na(start)) %>%
  distinct() %>%
  filter(grepl("chr[0-9YX]{1,2}", chrom)) %>%
  bed_sort() %>%
  as.data.frame() %>%
  
  get.fasta(
    fasta   = opts$fa,
    strand  = TRUE,
    verbose = TRUE
  ) %>%
  
  as_tibble() %>%
  mutate(
    strand = str_extract(index, "(?<=\\()[-+]"),
    index  = str_remove_all(index, "[\\(\\)]")
  ) %>%
  distinct() %>%
  mutate(
    seq = str_extract(sequence, "^[ATGC]{2}"),
    seq = str_c(seq, "-", str_extract(sequence, "[ATGC]{2}$"))
  )

# Add splice site sequences to intron bed file
# NAs are from 1 bp intervals and orphan chromosomes
exs_ins_seqs <- exs_ins %>%
  mutate(index = str_c(in_coords, strand)) %>%
  left_join(seqs, by = c("index", "strand")) %>%
  select(-c(index, sequence)) %>%
  filter(!is.na(seq) | is.na(in_start))

# Create exon bed file
exs <- exs_ins_seqs %>%
  select(-c(in_start, in_end, in_name)) %>%
  rename("name" = ex_name) %>%
  arrange(chrom, start)

# Create intron bed file
ins <- exs_ins_seqs %>%
  select(-c(start, end, ex_name)) %>%
  rename("start" = in_start, "end" = in_end, "name" = in_name) %>%
  filter(!is.na(start)) %>%
  arrange(chrom, start)

# Collapse introns with the same coordinates into a single row
# The same intron can be associated with multiple transcript IDs
# For these introns do the following to remove duplicate coordinates:
# 1. Store the upstream exon coordinates (ex_coords) and transcript IDs (transcript) as a comma separated string
# 2. Use the lowest intron number
grps <- c(
  "chrom",     "start",
  "end",       "name",
  "strand",    "symbol",
  "gene_id",   "gene_name",
  "gene_start", "gene_end",
  "in_coords", "in_len",
  "biotype",   "seq"
)

collapse_grps <- c("transcript", "ex_coords", "ex_len")

ins_filt <- ins %>%
  filter(ex_len > 50, in_len > 50) %>%      # Only include rows where intron and upstream exon are >50 bases long
  mutate(name = str_c(name, ";", seq)) %>%
  group_by(!!!syms(grps)) %>%
  summarize(
    across(all_of(collapse_grps), str_c, collapse = ","),
    score = min(score),
    .groups = "drop"
  ) %>%
  select(all_of(colnames(ins))) %>%
  arrange(chrom, start)

# Create splice site bed files
ss5 <- ins_filt %>%
  get_splice_sites(5)

ss3 <- ins_filt %>%
  get_splice_sites(3)

# WRITE FILES ----

# Write bed files
exs %>%
  write_tsv(
    str_c(opts$out, "/", opts$prefix, "_exons.bed.gz"),
    col_names = FALSE
  )

ins %>%
  write_tsv(
    str_c(opts$out, "/", opts$prefix, "_introns.bed.gz"),
    col_names = FALSE
  )

ins_filt %>%
  write_tsv(
    str_c(opts$out, "/", opts$prefix, "_introns_filt.bed.gz"),
    col_names = FALSE
  )

ss5 %>%
  write_tsv(
    str_c(opts$out, "/", opts$prefix, "_5ss.bed.gz"),
    col_names = FALSE
  )

ss3 %>%
  write_tsv(
    str_c(opts$out, "/", opts$prefix, "_3ss.bed.gz"),
    col_names = FALSE
  )

