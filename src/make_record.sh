#!/usr/bin/env bash

# Create the archives for the Zenodo record for one genome
#
# Usage: make_record.sh REF_DIR CONFIG VERSION OUT_DIR
#
# * Run once for each genome with the same OUT_DIR to create one record for
#   several genomes.
#
# * REF_DIR is the directory the workflow was run with, CONFIG is the config
#   file for the genome.
# * The files are checked with the checksums written by the workflow
#   (REF_DIR/GENOME_md5sums.txt) before the archives are created.
# * Each archive extracts into the REF_DIR directory structure and includes a
#   README.md in the directory it creates.

set -o pipefail -o nounset -o errexit

ref=$(realpath "$1")
config=$(realpath "$2")
ver=$3
out=$4

get() {
    awk -v key="$1:" '$1 == key {getline; gsub(/^[ \t]+|[ \t"]+$|"/, ""); print; exit}' "$config"
}

gen=$(get GENOME)
species=$(get SPECIES)
release=$(get ENSEMBL_RELEASE)
container=$(get CONTAINER)

mkdir -p "$out"
out=$(realpath "$out")

cd "$ref"

# Check the files
md5sum --quiet -c ${gen}_md5sums.txt

listed=$(awk '{print $2}' ${gen}_md5sums.txt | LC_ALL=C sort)
present=$(find genome/$gen bowtie2/$gen annotation/$gen gene_lists/$gen -type f ! -name README.md | LC_ALL=C sort)

if [[ "$listed" != "$present" ]]
then
    echo "ERROR: the files in $ref do not match ${gen}_md5sums.txt" >&2
    exit 1
fi


# READMEs
counts_dir=gene_lists/$gen/base_lists/base_gene_files
counts=($counts_dir/${gen}_genes_counts.bed.gz $counts_dir/${gen}_transcripts_counts.bed.gz)
fa=$species.$gen.dna.primary_assembly.UCSC.fa
gtf=$species.$gen.$release.gtf
url=https://ftp.ensembl.org/pub/release-$release

common="Part of the find-pauses reference files for $gen (Ensembl release
$release), version $ver. The files were created with the find-pauses-refs
workflow using the container $container.
md5 checksums for the extracted files are in ${gen}_md5sums.txt."

cat > genome/$gen/README.md <<END
# Genome sequence, $gen

$common

* \`$fa\`, the Ensembl primary assembly
  ($url/fasta/${species,,}/dna/$species.$gen.dna.primary_assembly.fa.gz) with
  \`chr\` added to the sequence names (\`chr1\`, \`chrMT\`), the names used for
  the gene lists.
* \`$fa.fai\`, fasta index (samtools faidx), used as the chromosome sizes file.

The find-pauses pipeline uses the sequence for the sequence logos in the
report, and the index for the chromosome sizes.
END

cat > bowtie2/$gen/README.md <<END
# bowtie2 index, $gen

$common

bowtie2 index for the Ensembl primary assembly, the index prefix is \`$gen\`.
The index was created with bowtie2-build from the sequence in
\`genome/$gen\` with the Ensembl sequence names (\`1\`, \`MT\`, \`chr\` is
removed). The find-pauses pipeline adds \`chr\` to the names after alignment.
END

cat > annotation/$gen/README.md <<END
# Annotation, $gen

$common

* \`$gtf\`, the Ensembl GTF file ($url/gtf/${species,,}/$gtf.gz). The gene
  lists were created from this file.
END

cat > gene_lists/$gen/README.md <<END
# Gene lists, $gen

$common

Bed files for genes, gene regions, gene windows, exons, introns, and splice
sites that are used by the find-pauses pipeline. All files are tab-delimited
with 0-based start coordinates, and are sorted with \`sort -k1,1 -k2,2n\` using
the locale en_US.UTF-8.

* \`base_lists\`, gene lists, the list of all genes with adjusted start
  coordinates (\`${gen}_genes_adjusted.bed.gz\`) is used to create all other
  lists
* \`base_lists/base_gene_files\`, genes and transcripts from the GTF and the
  regions used to adjust the gene start coordinates
* \`gene_regions\`, regions for each gene relative to the TSS and pAS
* \`gene_windows\`, gene regions divided into windows
* \`splicing_lists\`, exons, introns, and splice sites

The read counts used to adjust the gene start coordinates are in a separate
archive (\`${gen}_tss_counts_$ver.tar\`), these are only needed to recreate
the lists. The files and their columns are described in the README for the
record and in the README for the find-pauses-refs workflow.
END

cat > $counts_dir/README.md <<END
# Read counts for gene start sites, $gen

$common

These tables are only needed to recreate the gene lists with the
find-pauses-refs workflow, they are not used by the find-pauses pipeline.

* \`${gen}_genes_counts.bed.gz\`, the 300 bp region downstream of the annotated
  start of each gene
* \`${gen}_transcripts_counts.bed.gz\`, the 300 bp region downstream of the
  start of each transcript

The last column is the number of reads in the region. The start of each gene
is moved to the start of the transcript with the most reads when this is
greater than the number of reads for the annotated gene start. To recreate the
lists, extract this archive in the \`inputs\` directory of the workflow, the
config files use these paths for \`TSS_COUNTS\`.
END


# Archives
make_tar() {
    local name=$1
    local compress=$2
    shift 2

    local file=$out/${gen}_${name}_$ver.tar

    [[ $compress == 'gz' ]] && file=$file.gz

    tar --sort=name --owner=0 --group=0 --numeric-owner \
        --mtime="$(date -u +%Y-%m-%d)" -cf - "$@" \
        | if [[ $compress == 'gz' ]]; then pigz -n -9; else cat; fi \
        > "$file"

    echo "$(basename "$file"): $(tar -tf "$file" | grep -vc '/$') files" >&2
}

make_tar gene_lists plain \
    --exclude=${counts[0]} --exclude=${counts[1]} \
    --exclude=$counts_dir/README.md \
    gene_lists/$gen

make_tar tss_counts plain ${counts[@]} $counts_dir/README.md
make_tar genome     gz    genome/$gen
make_tar bowtie2    plain bowtie2/$gen
make_tar annotation gz    annotation/$gen

cp ${gen}_md5sums.txt "$out"

# Checksums for the archives of all genomes in OUT_DIR, so the archives for
# several genomes can be in the same record
cd "$out"

md5sum $(ls *_$ver.tar* *_md5sums.txt | LC_ALL=C sort) > md5sums.txt
