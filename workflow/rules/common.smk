import math
import os
import re

import pandas as pd
from snakemake.utils import min_version

min_version("8.0")

# The programs of a rule's environment come first. Conda puts an environment's folder where the previous
# environment's was in PATH, not at the front, so a folder that ~/.bashrc adds to PATH can stay ahead of it
# and its programs are then run instead of the environment's (it happened with UCSC tools kept in a
# personal folder: built for a newer system, they stopped with "GLIBC_2.34 not found").
shell.prefix("export PATH=${{CONDA_PREFIX:+$CONDA_PREFIX/bin:}}$PATH; ")

# bwa-mem2 and ATLAS: those of the environments of the rules (workflow/envs/bwa_mem2.yaml, atlas.yaml), unless
# tools: of the config gives the full path of a copy to use in their place
TOOLS = config.get("tools") or {}
BWA_MEM2 = TOOLS.get("bwa_mem2") or "bwa-mem2.avx2"
ATLAS = TOOLS.get("atlas") or "atlas"

# units file: one row per pair of read files of a bird
# (sample, unit, library, flowcell, platform, lane, sample_id, barcode, fq1, fq2, kb1, kb2)
units = pd.read_table(config["units"], dtype=str).set_index(["sample", "unit"], drop=False)
SAMPLES = list(units["sample"].unique())
DATA_PREFIX = config.get("data_parent_dir", "")

# one row per bird: sample, population, latitude, longitude, period (and what the setup adds from Table S1)
samples_table = pd.read_table(config["samples"], dtype={"sample": str}).set_index("sample", drop=False)
missing = sorted(set(SAMPLES) - set(samples_table.index))
if missing:
    raise ValueError(f"birds of the units file without a row in {config['samples']}: {', '.join(missing)}")

# resources/genome.fasta and its index are put in place by the setup script
fai = pd.read_table("resources/genome.fasta.fai", header=None, usecols=[0, 1], names=["chrom", "length"], dtype={"chrom": str})
SEX_CHROMOSOMES = [str(c) for c in config["genome"]["sex_chromosomes"]]
unknown = sorted(set(SEX_CHROMOSOMES) - set(fai["chrom"]))
if unknown:
    raise ValueError(f"sex chromosomes not found in the genome index: {', '.join(unknown)}")
# assembled chromosomes (not unplaced scaffolds, not the mitochondrion)
CHROMOSOMES = [
    c for c in fai["chrom"]
    if re.search(config["genome"]["chromosome_regex"], c) and c not in config["genome"].get("not_chromosomes", [])
]
if not CHROMOSOMES:
    raise ValueError("no sequence name matches genome: chromosome_regex")
AUTOSOMES = [c for c in CHROMOSOMES if c not in SEX_CHROMOSOMES]


def read_files_gb(wildcards):
    """Size (GB) of the two compressed read files of a unit."""
    return sum(os.path.getsize(f) for f in get_fastq(wildcards).values() if os.path.exists(f)) / 1e9


def map_threads(wildcards):
    """Threads for bwa-mem2: 8 for every 3 GB of reads, up to 32, so that a very deep bird does not hold the run back.

    Measured on another species with 8 threads: 43 min for 2.2 GB, 1 h 40 min for 4.7 GB, 5 h 43 min for 15 GB.
    """
    return min(32, 8 * max(1, math.ceil(read_files_gb(wildcards) / 3)))


wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLES),
    unit="|".join(re.escape(u) for u in units["unit"].unique()),


def get_fastq(wildcards):
    fq = units.loc[(wildcards.sample, wildcards.unit), ["fq1", "fq2"]]
    return {"r1": DATA_PREFIX + fq.fq1, "r2": DATA_PREFIX + fq.fq2}


##### more resources when a job is tried again #####
# A job that fails (out of memory, out of time, a node going down) is submitted again, up to `restart-times`
# of the profile, each time with double the memory and a longer time limit. The defaults of the profile do
# that for every rule (3.74 GB per thread; 12 h, then 24 h, then 3 days). These two are for the rules that
# need more memory than that, or that start with a 24-h limit.

def grow(mb):
    """Memory (MB) of a rule: doubled each time the job is tried again."""
    return lambda wildcards, attempt: mb * 2 ** (attempt - 1)


def long_time(wildcards, attempt):
    """Time limit of the steps that can take a day: 24 h, then 3 and 7 days (the profile sends those to the long queue)."""
    return ["23:59:59", "3-00:00:00", "7-00:00:00"][min(attempt, 3) - 1]


def short_time(hours):
    """Time limit of a step known to be short: so many hours, then four times as many (a day at most), then 3 days.

    A job at the bottom of the priority list of a busy cluster starts only in the gaps left by the jobs
    ahead of it, and a gap takes a job only if it ends in time: the 12 h of the profile kept jobs of a
    few minutes waiting for hours.
    """
    def limit(wildcards, attempt):
        if attempt >= 3:
            return "3-00:00:00"
        h = hours * 4 ** (attempt - 1)
        return f"{h}:00:00" if h < 24 else "23:59:59"
    return limit
