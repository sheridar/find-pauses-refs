# Snakemake workflow to create the reference files used by the find-pauses
# pipeline for one genome: genome sequence, bowtie2 index, GTF, and gene lists
#
# Usage, from the directory containing this file:
#
#   snakemake --configfile configs/GRCh38.yaml --cores 4 --use-singularity
#
# See README.md for a description of the config files, the software that is
# required, and the files that are created.

import hashlib
import os

from snakemake.exceptions import WorkflowError
from snakemake.utils import min_version

min_version("7.24.0")


# CONFIG ----

def get_config(key, default = None, required = False):
    val = config.get(key, default)

    if val is None or val == "":
        if required:
            raise WorkflowError(
                f"{key} is missing from the config, provide a config file "
                "with --configfile, e.g. --configfile configs/GRCh38.yaml"
            )

        val = default

    return val


def as_flag(val):
    """Convert a config value (true, false, "true", "false") to a bool"""
    return str(val).strip().lower() in ("true", "yes", "1")


def workflow_path(path):
    """Paths to files provided with the workflow can be relative to the
    working directory or to the directory containing the Snakefile"""
    if os.path.isabs(path) or os.path.exists(path):
        return path

    return os.path.join(workflow.basedir, path)


def read_table(path, ncol):
    """Read a tab-delimited table, skipping comments and empty lines"""
    res = []

    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")

            if line == "" or line.startswith("#"):
                continue

            row = line.split("\t")

            if len(row) != ncol:
                raise WorkflowError(
                    f"{path} must have {ncol} tab-delimited columns, found "
                    f"{len(row)} for the line: {line}"
                )

            res.append(row)

    return res



GEN     = get_config("GENOME", required = True)
SPECIES = get_config("SPECIES", required = True)
RELEASE = get_config("ENSEMBL_RELEASE", required = True)
REF_DIR = get_config("REF_DIR", required = True)
OUT     = os.path.join(REF_DIR, "gene_lists", GEN)
GTF     = get_config("GTF") or os.path.join(
    REF_DIR, "annotation", GEN, f"{SPECIES}.{GEN}.{RELEASE}.gtf"
)
FASTA   = get_config("FASTA") or os.path.join(
    REF_DIR, "genome", GEN, f"{SPECIES}.{GEN}.dna.primary_assembly.UCSC.fa"
)
SIZES   = get_config("CHROM_SIZES", FASTA + ".fai")
SRC     = os.path.join(workflow.basedir, "src")
LOGS    = os.path.join(REF_DIR, "logs", GEN)

# Adjust the gene start coordinates using reads, or tables with read counts.
# When ADJUST_GENE_STARTS is false the annotated gene coordinates are used and
# READS and TSS_COUNTS are not needed.
ADJUST = as_flag(get_config("ADJUST_GENE_STARTS", True))
READS  = get_config("READS", "") if ADJUST else ""
COUNTS = get_config("TSS_COUNTS", {}) if ADJUST else {}

COUNTS_GENES = COUNTS.get("genes") or ""
COUNTS_TRNS  = COUNTS.get("transcripts") or ""

if READS:
    COUNTS_GENES = COUNTS_TRNS = ""

elif ADJUST and not (COUNTS_GENES and COUNTS_TRNS):
    raise WorkflowError(
        "Either READS, or TSS_COUNTS (genes and transcripts), must be "
        "provided in the config to adjust the gene start coordinates, or "
        "ADJUST_GENE_STARTS must be false"
    )

# Name of the gene list used to create all other lists
GENES_NAME = "genes_adjusted" if ADJUST else "genes_annotated"

# Tables listing the regions and windows to create
REGIONS_TABLE = workflow_path(get_config("REGIONS", "configs/regions.tsv"))
WINDOWS_TABLE = workflow_path(get_config("WINDOWS", "configs/windows.tsv"))

REGIONS = read_table(REGIONS_TABLE, 4)
WINDOWS = read_table(WINDOWS_TABLE, 4)

# Container used to run all rules with --use-singularity
if get_config("CONTAINER"):
    container: config["CONTAINER"]


# FILES ----

def out_path(dir, name, ext = ".bed.gz"):
    return os.path.join(OUT, dir, GEN + "_" + name + ext)


def shell_env(**kwargs):
    """Variables used by the scripts in src, see src/common.sh"""
    vals = {
        "gen":         GEN,
        "out_dir":     OUT,
        "src_dir":     SRC,
        "chrom_sizes": SIZES,
        "genes_list":  GENES_NAME
    }

    vals.update(kwargs)

    return "export " + " ".join(f"{k}='{v}'" for k, v in vals.items()) + ";"


def scripts(*names):
    """The scripts used for a step, these are included as input files"""
    return [os.path.join(SRC, nm) for nm in ("common.sh", "list_funs.sh") + names]


def digest(*paths):
    """md5 for the content of the scripts and tables used for a step. This
    is included in the params so a step is run again when a script is
    modified. The modification time of an input file is not sufficient for
    this, since it is not always updated correctly on network file systems."""
    md5 = hashlib.md5()

    for path in paths:
        with open(path, "rb") as f:
            md5.update(f.read())

    return md5.hexdigest()


# Gene starts
BASE_GENE_FILES = expand(
    os.path.join(OUT, "base_lists/base_gene_files", GEN + "_{name}.bed.gz"),
    name = [
        "genes",        "transcripts",
        "genes_TSSs",   "transcripts_TSSs",
        "genes_counts", "transcripts_counts",
        "genes_join"
    ] if ADJUST else ["genes", "transcripts"]
)

GENES = out_path("base_lists", GENES_NAME)

# Base lists
GENES_BED = out_path("base_lists", "4_TSS_pAS")
SEP_0K    = out_path("base_lists", "0ksep")
TSSS      = out_path("base_lists", "TSSs")
PASS      = out_path("base_lists", "pASs")

BASE_LISTS = [GENES_BED, SEP_0K, TSSS, PASS] + [
    out_path("base_lists", nm) for nm in [
        "1klong", "snoRNAs", "snRNAs", "miRNAs", "rRNAs",
        "1ksep",  "2ksep",   "5ksep"
    ]
]

# Gene regions
REGION_SOURCES = {"TSSs": TSSS, "genes": GENES_BED, "pASs": PASS}

for name, source, left, right in REGIONS:
    if source not in REGION_SOURCES:
        raise WorkflowError(
            f"The source for region {name} must be TSSs, genes, or pASs, "
            f"found '{source}' ({REGIONS_TABLE})"
        )

REGION_FILES = {row[0]: out_path("gene_regions", row[0]) for row in REGIONS}

# Gene windows
WINDOW_FILES  = []
WINDOW_INPUTS = set()

for name, source, option, size in WINDOWS:
    WINDOW_FILES.append(out_path("gene_windows", name))

    if source == "genes":
        WINDOW_INPUTS.add(GENES_BED)

    elif source == "0ksep_lengths":
        WINDOW_INPUTS.add(SEP_0K)

        lengths = out_path("gene_windows", size + "bp_lengths")

        if lengths not in WINDOW_FILES:
            WINDOW_FILES.append(lengths)

    elif source in REGION_FILES:
        WINDOW_INPUTS.add(REGION_FILES[source])

    else:
        raise WorkflowError(
            f"The source for windows {name} must be genes, 0ksep_lengths, or "
            f"a region listed in {REGIONS_TABLE}, found '{source}' "
            f"({WINDOWS_TABLE})"
        )

# Splicing lists
SPLICING_FILES = [
    out_path("splicing_lists", "pred", ".tsv"),
    out_path("splicing_lists", "pred", ".bed")
] + [
    out_path("splicing_lists", nm) for nm in [
        "exons",   "introns",
        "5ss",     "3ss",      "5ss_all",  "3ss_all",
        "5ss_2bp", "3ss_2bp",  "5ss_50bp", "3ss_50bp",
        "5ss_50bp_1bp",        "3ss_50bp_1bp"
    ]
]


# RULES ----

# bowtie2 index, built from the genome sequence with the Ensembl sequence
# names (1, MT, KI270728.1), chr is added to the names after alignment by
# the find-pauses pipeline
BOWTIE2_INDEX = as_flag(get_config("BOWTIE2_INDEX", True))
BOWTIE2       = os.path.join(REF_DIR, "bowtie2", GEN, GEN)
BOWTIE2_FILES = [
    f"{BOWTIE2}.{nm}.bt2" for nm in ["1", "2", "3", "4", "rev.1", "rev.2"]
] if BOWTIE2_INDEX else []

# md5 checksums for all files in REF_DIR for the genome
MD5SUMS = os.path.join(REF_DIR, f"{GEN}_md5sums.txt")


rule all:
    input:
        MD5SUMS


# Create md5 checksums for all files created for the genome
rule md5sums:
    input:
        BOWTIE2_FILES,
        FASTA,
        FASTA + ".fai",
        GTF,
        BASE_GENE_FILES,
        GENES,
        BASE_LISTS,
        list(REGION_FILES.values()),
        WINDOW_FILES,
        SPLICING_FILES
    output:
        MD5SUMS
    params:
        ref_dir = REF_DIR
    resources:
        mem_gb = 2
    shell:
        """
        out=$(realpath -m {output})
        files=$(realpath --relative-to {params.ref_dir} {input} | LC_ALL=C sort)

        cd {params.ref_dir}
        md5sum $files > "$out"
        """


# Create the bowtie2 index
rule bowtie2_index:
    input:
        FASTA
    output:
        BOWTIE2_FILES
    params:
        prefix = BOWTIE2
    threads:
        16
    resources:
        mem_gb = 32
    log:
        os.path.join(LOGS, "bowtie2_index.log")
    shell:
        """
        # Remove chr from the sequence names to recreate the Ensembl names
        tmp_fa=$(mktemp {params.prefix}.XXXXXX.fa)
        trap 'rm -f "$tmp_fa"' EXIT

        awk -v gen={GEN} '/^>/ {{sub(/^>chr/, ">"); sub(gen ":chr", gen ":")}} {{print}}' {input} \
            > "$tmp_fa"

        bowtie2-build --threads {threads} -f "$tmp_fa" {params.prefix} > {log} 2>&1
        """


# Create only the gene lists
rule gene_lists:
    input:
        BASE_GENE_FILES,
        GENES,
        BASE_LISTS,
        list(REGION_FILES.values()),
        WINDOW_FILES,
        SPLICING_FILES


# Adjust gene start coordinates based on TSS signal
rule gene_starts:
    input:
        gtf     = GTF,
        sizes   = SIZES,
        reads   = READS if READS else [],
        counts  = [COUNTS_GENES, COUNTS_TRNS] if COUNTS_GENES else [],
        scripts = scripts("fix_gene_coords.sh", "create_base_lists.py")
    output:
        BASE_GENE_FILES,
        GENES
    params:
        env = shell_env(
            gtf          = GTF,
            adjust       = str(ADJUST).lower(),
            reads        = READS,
            counts_genes = COUNTS_GENES,
            counts_trns  = COUNTS_TRNS
        ),
        md5 = digest(*scripts("fix_gene_coords.sh", "create_base_lists.py"))
    threads: 6
    resources:
        mem_gb = 16
    log:
        os.path.join(LOGS, "gene_starts.log")
    shell:
        "{params.env} export threads={threads}; "
        "bash {SRC}/fix_gene_coords.sh > {log} 2>&1"


# Create base gene lists
rule base_lists:
    input:
        genes   = GENES,
        sizes   = SIZES,
        scripts = scripts("create_base_lists.sh")
    output:
        BASE_LISTS
    params:
        env = shell_env(),
        md5 = digest(*scripts("create_base_lists.sh"))
    resources:
        mem_gb = 4
    log:
        os.path.join(LOGS, "base_lists.log")
    shell:
        "{params.env} bash {SRC}/create_base_lists.sh > {log} 2>&1"


# Create gene region bed files
rule gene_regions:
    input:
        beds    = [TSSS, GENES_BED, PASS],
        sizes   = SIZES,
        table   = REGIONS_TABLE,
        scripts = scripts("create_gene_regions.sh")
    output:
        list(REGION_FILES.values())
    params:
        env = shell_env(regions_table = REGIONS_TABLE),
        md5 = digest(*scripts("create_gene_regions.sh"), REGIONS_TABLE)
    resources:
        mem_gb = 4
    log:
        os.path.join(LOGS, "gene_regions.log")
    shell:
        "{params.env} bash {SRC}/create_gene_regions.sh > {log} 2>&1"


# Create gene window bed files
rule gene_windows:
    input:
        beds    = sorted(WINDOW_INPUTS),
        table   = WINDOWS_TABLE,
        scripts = scripts("create_gene_windows.sh")
    output:
        WINDOW_FILES
    params:
        env = shell_env(windows_table = WINDOWS_TABLE),
        md5 = digest(*scripts("create_gene_windows.sh"), WINDOWS_TABLE)
    resources:
        mem_gb = 16
    log:
        os.path.join(LOGS, "gene_windows.log")
    shell:
        "{params.env} bash {SRC}/create_gene_windows.sh > {log} 2>&1"


# Create splicing bed files
rule splicing_lists:
    input:
        gtf     = GTF,
        fa      = FASTA,
        sizes   = SIZES,
        genes   = GENES,
        scripts = scripts("create_splicing_lists.sh", "create_splicing_lists.R")
    output:
        SPLICING_FILES
    params:
        env = shell_env(gtf = GTF, fa = FASTA),
        md5 = digest(*scripts("create_splicing_lists.sh", "create_splicing_lists.R"))
    resources:
        mem_gb = 32
    log:
        os.path.join(LOGS, "splicing_lists.log")
    shell:
        "{params.env} bash {SRC}/create_splicing_lists.sh > {log} 2>&1"


# INPUT FILES ----

# The rules below download the GTF and genome sequence from Ensembl and are
# only used for files that do not exist. Files that are already present at the
# paths provided in the config are used as they are and are never modified.

ENSEMBL_URL = get_config("ENSEMBL_URL", "https://ftp.ensembl.org/pub")
ENSEMBL_DIR = f"{ENSEMBL_URL}/release-{RELEASE}"
SPECIES_DIR = SPECIES.lower()

if not os.path.exists(GTF):
    rule download_gtf:
        input:
            scripts = os.path.join(SRC, "download_ensembl.sh")
        output:
            GTF
        params:
            url = get_config(
                "GTF_URL",
                f"{ENSEMBL_DIR}/gtf/{SPECIES_DIR}/{SPECIES}.{GEN}.{RELEASE}.gtf.gz"
            ),
            md5 = get_config("GTF_MD5", "")
        resources:
            mem_gb = 2
        log:
            os.path.join(LOGS, "download_gtf.log")
        shell:
            "bash {SRC}/download_ensembl.sh gtf {params.url} {output} {params.md5} > {log} 2>&1"


if not os.path.exists(FASTA):
    rule download_fasta:
        input:
            scripts = os.path.join(SRC, "download_ensembl.sh")
        output:
            fa  = FASTA,
            fai = FASTA + ".fai"
        params:
            url = get_config(
                "FASTA_URL",
                f"{ENSEMBL_DIR}/fasta/{SPECIES_DIR}/dna/{SPECIES}.{GEN}.dna.primary_assembly.fa.gz"
            ),
            md5 = get_config("FASTA_MD5", "")
        resources:
            mem_gb = 4
        log:
            os.path.join(LOGS, "download_fasta.log")
        shell:
            "bash {SRC}/download_ensembl.sh fasta {params.url} {output.fa} {params.md5} > {log} 2>&1"

elif SIZES == FASTA + ".fai" and not os.path.exists(SIZES):
    rule index_fasta:
        input:
            FASTA
        output:
            FASTA + ".fai"
        resources:
            mem_gb = 4
        log:
            os.path.join(LOGS, "index_fasta.log")
        shell:
            "samtools faidx {input} > {log} 2>&1"
