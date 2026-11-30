# The ladder: from the pipeline of Liu et al. 2026 to one that deals with overlapping mates, sequencing errors
# and post-mortem damage, one change at a time. After every step the heterozygosity of each bird is estimated
# the same way (site allele frequency likelihoods of the bird, realSFS, second value of the spectrum over the
# sum), on both sets of sites of the replication (neutral_sites, as_published).
#
#   published      their pipeline (workflow/rules/replication.smk); nothing is run here
#   clipped        + where the two mates of a pair cover the same bases, one of them is clipped (bamUtil
#                    clipOverlap): a fragment is then counted once. ANGSD as in their script (-GL 1, SAMtools)
#   gatk           + the GATK likelihood (-GL 2) in place of the SAMtools one, same alignments. ATLAS computes
#                    its likelihoods as GATK does, so this step measures the change of likelihood by itself,
#                    before any error model
#   atlas_nomodel  check: ATLAS without an error model. For the modern birds it must give the value of `gatk`
#                  (same alignments, another program). For the museum birds it also leaves out the quality
#                  rescaling of mapDamage, which the next step replaces
#   error_model    + sequencing errors and post-mortem damage of each bird, estimated together by ATLAS
#                    (estimateErrors on the ultraconserved elements) and used in the likelihoods. For the museum
#                    birds this takes the place of mapDamage
#
# The museum birds keep the rescaled qualities of mapDamage in `clipped` and `gatk`: their pipeline with one
# thing changed. ATLAS starts from the alignments before mapDamage.
#
# ATLAS writes its likelihoods (GLF, then saf) in the format "safv4", which realSFS 0.928 does not read;
# realSFS 0.940 does, and gives the same spectrum as 0.928 on the files of ANGSD 0.928 (tested on the fantail).
#
# Equal depth (ladder: equal_depth_steps of the config): the same steps with every bird brought down to the
# depth of the least covered one. Depth is counted after clipping, on the bases the analyses use: in a museum
# bird most pairs cover the same bases twice, and its coverage before clipping counts every fragment twice.

LAD = config.get("ladder", {})
LAD_DIR = "results/ladder"
# steps run by ANGSD, with the likelihood of each (-GL), and steps run by ATLAS
LAD_ANGSD_STEPS = {"clipped": 1, "gatk": 2}
LAD_ATLAS_STEPS = ["atlas_nomodel", "error_model"]
LAD_STEPS = list(LAD_ANGSD_STEPS) + LAD_ATLAS_STEPS
LAD_EQUAL_STEPS = list(LAD.get("equal_depth_steps", ["clipped", "error_model"]))
unknown = sorted(set(LAD_EQUAL_STEPS) - set(LAD_STEPS))
if unknown:
    raise ValueError(f"ladder: equal_depth_steps takes {', '.join(LAD_STEPS)}")


def lad_filter(option):
    """A filter of their ANGSD command (replication: angsd of the config), so that ATLAS and the depth use the same."""
    found = re.search(rf"-{option}\s+(\d+)", REP["angsd"])
    if not found:
        raise ValueError(f"replication: angsd of the config has no -{option}")
    return int(found.group(1))


LAD_MIN_MAPQ = lad_filter("minMapQ")
LAD_MIN_BASEQ = lad_filter("minQ")

wildcard_constraints:
    depth="full|equal",
    source="dedup|rescaled",
    angsd_step="|".join(LAD_ANGSD_STEPS),
    atlas_step="|".join(LAD_ATLAS_STEPS),


def lad_source(sample, step):
    """Alignments a step starts from: with the qualities rescaled by mapDamage (museum birds, steps of ANGSD), or
    as they were after the duplicates were removed."""
    if step in LAD_ANGSD_STEPS and REP_PERIOD[sample] == REP["historical"]:
        return "rescaled"
    return "dedup"


def lad_bam(sample, source, depth):
    folder = "clipped" if depth == "full" else "equal_depth"
    return f"{LAD_DIR}/{folder}/{sample}.{source}.bam"


def lad_step_bam(sample, step, sites, depth):
    """Alignments of a step: the reads that overlap a neutral site for as_published, all of them otherwise.
    The steps of ANGSD get them without the reads that clipping left with no aligned base (rule lad_angsd_bam)."""
    source = lad_source(sample, step)
    if step in LAD_ANGSD_STEPS:
        folder = "angsd_neutral_bam" if sites == "as_published" else "angsd_bam"
        return f"{LAD_DIR}/{folder}/{depth}/{sample}.{source}.bam"
    if sites == "as_published":
        return f"{LAD_DIR}/neutral_bam/{depth}/{sample}.{source}.bam"
    return lad_bam(sample, source, depth)


##### alignments #####

# Where the two mates of a pair cover the same bases, one of them is clipped (bamUtil clipOverlap)
rule lad_clip:
    input:
        lambda wildcards: rep_final_bam(wildcards.sample) if wildcards.source == "rescaled" else f"{REP_DIR}/dedup/{wildcards.sample}_dedup.bam",
    output:
        bam=f"{LAD_DIR}/clipped/{{sample}}.{{source}}.bam",
        bai=f"{LAD_DIR}/clipped/{{sample}}.{{source}}.bam.bai",
    log:
        clip="results/logs/ladder/clip/{sample}.{source}.log",
        index="results/logs/ladder/clip/{sample}.{source}.index.log",
    benchmark:
        "results/benchmarks/ladder/clip/{sample}.{source}.bmk"
    # one core; measured on the fantail: 25 min to 1 h 40. No limit above 3 h in this file: on a busy day the
    # jobs of 6 h waited an hour and started at once when their limit was lowered to 3 h.
    # Memory: clipOverlap keeps records waiting (up to poolSize of them, about 480 bytes each: 24 GB), and
    # with the alignments of the replication it does fill up (duplicates are marked, not removed, and bwa -M
    # flags split reads as secondary). A
    # museum fantail with 46% of duplicates reached 24.1 GB on its largest chromosome alone.
    threads: 2
    resources:
        time=short_time(3),
        mem_mb=grow(30000),
    conda:
        "../envs/bamutil_samtools.yaml"
    shell:
        " bam clipOverlap --in {input} --out {output.bam} --stats --poolSize 50000000 2> {log.clip} && "
        " samtools index {output.bam} 2> {log.index} "


# Depth of a bird after clipping, on the bases the analyses use: reads in proper pairs with the mapping quality
# of their ANGSD command, bases with its base quality, duplicates and clipped bases not counted. From the
# alignments before mapDamage (it lowers the quality of a few bases of the museum birds below the limit).
rule lad_depth:
    input:
        bam=f"{LAD_DIR}/clipped/{{sample}}.dedup.bam",
        bai=f"{LAD_DIR}/clipped/{{sample}}.dedup.bam.bai",
    output:
        f"{LAD_DIR}/depth/{{sample}}.txt",
    log:
        "results/logs/ladder/depth/{sample}.log",
    benchmark:
        "results/benchmarks/ladder/depth/{sample}.bmk"
    params:
        mapq=LAD_MIN_MAPQ,
        baseq=LAD_MIN_BASEQ,
    threads: 4
    resources:
        time=short_time(3),
    conda:
        "../envs/samtools.yaml"
    shell:
        " ( samtools view -u -@ 2 -f 2 -q {params.mapq} {input.bam} | samtools depth -a -q {params.baseq} - | "
        "   awk '{{ s += $3 }} END {{ printf \"{wildcards.sample}\\t%.0f\\t%d\\t%.6f\\n\", s, NR, s / NR }}' > {output} ) 2> {log} "


# The depth every bird is brought down to (that of the least covered one) and the fraction of its pairs kept
rule lad_depth_table:
    input:
        expand(f"{LAD_DIR}/depth/{{sample}}.txt", sample=SAMPLES),
    output:
        f"{LAD_DIR}/depth/equal_depth.tsv",
    run:
        depth = {}
        for f in input:
            sample, bases, positions, mean = open(f).read().split()
            depth[sample] = float(mean)
        target = min(depth.values())
        with open(output[0], "w") as out:
            out.write("sample\tperiod\tdepth\tequal_depth\tfraction\n")
            for sample in SAMPLES:
                fraction = "1" if depth[sample] == target else f"{target / depth[sample]:.6f}"
                out.write(f"{sample}\t{REP_PERIOD[sample]}\t{depth[sample]:.4f}\t{target:.4f}\t{fraction}\n")


# Pairs are kept or dropped by their name and the seed: the two kinds of alignments of a museum bird keep the
# same pairs. The least covered bird is copied.
rule lad_downsample:
    input:
        bam=f"{LAD_DIR}/clipped/{{sample}}.{{source}}.bam",
        bai=f"{LAD_DIR}/clipped/{{sample}}.{{source}}.bam.bai",
        table=f"{LAD_DIR}/depth/equal_depth.tsv",
    output:
        bam=f"{LAD_DIR}/equal_depth/{{sample}}.{{source}}.bam",
        bai=f"{LAD_DIR}/equal_depth/{{sample}}.{{source}}.bam.bai",
    log:
        "results/logs/ladder/downsample/{sample}.{source}.log",
    benchmark:
        "results/benchmarks/ladder/downsample/{sample}.{source}.bmk"
    threads: 4
    resources:
        time=short_time(3),
    conda:
        "../envs/samtools.yaml"
    shell:
        " ( FRAC=$(awk -F'\\t' 'NR > 1 && $1 == \"{wildcards.sample}\" {{print $5}}' {input.table}); "
        "   [ -n \"$FRAC\" ] || {{ echo 'bird not in the table of depths'; exit 1; }}; "
        "   if [ \"$FRAC\" = \"1\" ]; then "
        "     cp {input.bam} {output.bam}; "
        "   else "
        "     samtools view -@ {threads} --subsample $FRAC --subsample-seed 1 -b {input.bam} > {output.bam}; "
        "   fi; "
        "   samtools index {output.bam} ) 2> {log} "


# The reads that overlap a neutral site (as_published), as rep_neutral_bam, here after clipping: clipping needs
# both mates of a pair, and this selection can keep one of the two.
rule lad_neutral_bam:
    input:
        bam=lambda wildcards: lad_bam(wildcards.sample, wildcards.source, wildcards.depth),
        bed="results/neutral/neutral.merged.bed",
    output:
        bam=temp(f"{LAD_DIR}/neutral_bam/{{depth}}/{{sample}}.{{source}}.bam"),
        bai=temp(f"{LAD_DIR}/neutral_bam/{{depth}}/{{sample}}.{{source}}.bam.bai"),
    log:
        "results/logs/ladder/neutral_bam/{depth}/{sample}.{source}.log",
    benchmark:
        "results/benchmarks/ladder/neutral_bam/{depth}/{sample}.{source}.bmk"
    threads: 4
    resources:
        time=short_time(3),
    conda:
        "../envs/replication_bwa.yaml"
    shell:
        " ( samtools view -@ {threads} -bh {input.bam} -L {input.bed} > {output.bam} && samtools index {output.bam} ) 2> {log} "


# Alignments for ANGSD. When the two mates of a pair cover the same bases, clipOverlap clips one of them, often
# all of it: the read stays in the file with no aligned base (cigar 150S). ANGSD 0.928 can stop reading at such
# reads without saying so: for a museum bird of Enicurus scouleri it stopped in the middle of a chromosome
# (its output was cut short there, and on that region alone it ended normally with half the sites). Without
# those reads it reads to the end, and where it did not stop the likelihoods are the same with and without
# them (tested on that bird). They hold no data, so they are left out here; ATLAS keeps the files as they are.
# For as_published the reads that overlap a neutral site are taken in the same pass, as lad_neutral_bam does.
rule lad_angsd_bam:
    input:
        bam=lambda wildcards: lad_bam(wildcards.sample, wildcards.source, wildcards.depth),
        bed="results/neutral/neutral.merged.bed",
    output:
        bam=temp(f"{LAD_DIR}/{{angsd_reads}}/{{depth}}/{{sample}}.{{source}}.bam"),
        bai=temp(f"{LAD_DIR}/{{angsd_reads}}/{{depth}}/{{sample}}.{{source}}.bam.bai"),
    wildcard_constraints:
        angsd_reads="angsd_bam|angsd_neutral_bam",
    log:
        "results/logs/ladder/{angsd_reads}/{depth}/{sample}.{source}.log",
    benchmark:
        "results/benchmarks/ladder/{angsd_reads}/{depth}/{sample}.{source}.bmk"
    params:
        neutral=lambda wildcards, input: f"-L {input.bed}" if wildcards.angsd_reads == "angsd_neutral_bam" else "",
    threads: 4
    resources:
        time=short_time(3),
    conda:
        "../envs/samtools.yaml"
    shell:
        " ( samtools view -@ {threads} -bh -e 'rlen > 0' {params.neutral} {input.bam} > {output.bam} && "
        "   samtools index {output.bam} ) 2> {log} "


##### steps of ANGSD: clipped (-GL 1), gatk (-GL 2) #####

def lad_angsd_options(wildcards):
    """Their ANGSD options with the likelihood of the step."""
    options, n = re.subn(r"-GL\s+\d+", f"-GL {LAD_ANGSD_STEPS[wildcards.angsd_step]}", REP["angsd"])
    if n != 1:
        raise ValueError("replication: angsd of the config has no -GL")
    return options


rule lad_saf_angsd:
    input:
        bam=lambda wildcards: lad_step_bam(wildcards.sample, wildcards.angsd_step, wildcards.sites, wildcards.depth),
        sites=rep_sites_files,
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
        angsd=f"{REP_ANGSD}/angsd",
    output:
        temp(multiext(f"{LAD_DIR}/{{depth}}/{{sites}}/{{angsd_step}}/{{sample}}", ".saf.idx", ".saf.gz", ".saf.pos.gz")),
    log:
        "results/logs/ladder/saf/{depth}/{sites}/{angsd_step}/{sample}.log",
    benchmark:
        "results/benchmarks/ladder/saf/{depth}/{sites}/{angsd_step}/{sample}.bmk"
    params:
        options=lad_angsd_options,
        sites=rep_sites_option,
        prefix=lambda wildcards, output: output[0][: -len(".saf.idx")],
    # measured in the replication: 13 to 27 min a bird
    threads: 4
    resources:
        time=short_time(3),
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " {input.angsd} -i {input.bam} {params.options} {params.sites} -P {threads} -anc {input.ref} -out {params.prefix} &> {log} "


# the three files are inputs, so that none is removed before realSFS has read it
rule lad_sfs_angsd:
    input:
        saf=multiext(f"{LAD_DIR}/{{depth}}/{{sites}}/{{angsd_step}}/{{sample}}", ".saf.idx", ".saf.gz", ".saf.pos.gz"),
        realsfs=f"{REP_ANGSD}/realSFS",
    output:
        f"{LAD_DIR}/{{depth}}/{{sites}}/{{angsd_step}}/{{sample}}.ml",
    log:
        "results/logs/ladder/sfs/{depth}/{sites}/{angsd_step}/{sample}.log",
    benchmark:
        "results/benchmarks/ladder/sfs/{depth}/{sites}/{angsd_step}/{sample}.bmk"
    threads: 4
    resources:
        time=short_time(1),
        mem_mb=lambda wildcards, attempt: (48000 if wildcards.sites == "as_published" else 16000) * 2 ** (attempt - 1),
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " {input.realsfs} {input.saf[0]} -P {threads} > {output} 2> {log} "


##### steps of ATLAS: atlas_nomodel, error_model #####

# Sequencing errors (what a reported base quality really is, by position in the read, neighbouring base,
# fragment length and mapping quality) and post-mortem damage (C read as T and G as A, by distance from the
# ends of the fragment), estimated together for each read group of the bird on the ultraconserved elements,
# from all its reads (also when the likelihoods are then computed at equal depth).
rule lad_error_model:
    input:
        bam=f"{LAD_DIR}/clipped/{{sample}}.dedup.bam",
        bai=f"{LAD_DIR}/clipped/{{sample}}.dedup.bam.bai",
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
        regions="results/recalibration/uce_regions.bed",
    output:
        f"{LAD_DIR}/error_models/{{sample}}_RGInfo.json",
    log:
        "results/logs/ladder/error_model/{sample}.log",
    benchmark:
        "results/benchmarks/ladder/error_model/{sample}.bmk"
    params:
        atlas=ATLAS,
        prefix=lambda wildcards, output: output[0][: -len("_RGInfo.json")],
        mapq=LAD_MIN_MAPQ,
    # one core; 8 to 38 min a bird
    threads: 2
    resources:
        time=short_time(3),
    conda:
        "../envs/atlas.yaml"
    shell:
        " {params.atlas} estimateErrors --bam {input.bam} --fasta {input.ref} --regions {input.regions} "
        "   --filterMQ '[{params.mapq},256]' --out {params.prefix} --logFile {params.prefix}.log &> {log} "


# Genotype likelihoods of every site with data, with the filters of their ANGSD command (ATLAS leaves out
# duplicates and improper pairs by itself). For neutral_sites ATLAS is given the neutral sites as regions.
# On one chromosome of a museum fantail, without an error model, the values are those of ANGSD -GL 2 on the
# same alignments (same sites, heterozygosity equal to the sixth decimal).
rule lad_glf:
    input:
        bam=lambda wildcards: lad_step_bam(wildcards.sample, wildcards.atlas_step, wildcards.sites, wildcards.depth),
        bai=lambda wildcards: lad_step_bam(wildcards.sample, wildcards.atlas_step, wildcards.sites, wildcards.depth) + ".bai",
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
        model=lambda wildcards: [f"{LAD_DIR}/error_models/{wildcards.sample}_RGInfo.json"] if wildcards.atlas_step == "error_model" else [],
        regions=lambda wildcards: ["results/neutral/neutral.merged.bed"] if wildcards.sites == "neutral_sites" else [],
    output:
        temp(f"{LAD_DIR}/{{depth}}/{{sites}}/{{atlas_step}}/{{sample}}.glf.gz"),
    log:
        "results/logs/ladder/glf/{depth}/{sites}/{atlas_step}/{sample}.log",
    benchmark:
        "results/benchmarks/ladder/glf/{depth}/{sites}/{atlas_step}/{sample}.bmk"
    params:
        atlas=ATLAS,
        prefix=lambda wildcards, output: output[0][: -len(".glf.gz")],
        model=lambda wildcards, input: f"--RGInfo {input.model[0]}" if input.model else "",
        regions=lambda wildcards, input: f"--regions {input.regions[0]}" if input.regions else "",
        mapq=LAD_MIN_MAPQ,
        baseq=LAD_MIN_BASEQ,
    # one core. Measured on one chromosome (8 Mb) of a museum fantail: 9 to 17 s, which is 20 to 40 min for
    # the genome; the 97 million intervals of the neutral sites take a minute and 3.6 GB to read
    threads: 2
    resources:
        time=short_time(3),
        mem_mb=grow(7400),
    conda:
        "../envs/atlas.yaml"
    shell:
        " {params.atlas} GLF --bam {input.bam} --fasta {input.ref} {params.model} {params.regions} "
        "   --filterMQ '[{params.mapq},256]' --filterBaseQual '[{params.baseq},93]' --out {params.prefix} --noLogFile &> {log} "


rule lad_saf_atlas:
    input:
        glf=f"{LAD_DIR}/{{depth}}/{{sites}}/{{atlas_step}}/{{sample}}.glf.gz",
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
    output:
        temp(multiext(f"{LAD_DIR}/{{depth}}/{{sites}}/{{atlas_step}}/{{sample}}", ".saf.idx", ".saf.gz", ".saf.pos.gz")),
    log:
        "results/logs/ladder/saf/{depth}/{sites}/{atlas_step}/{sample}.log",
    benchmark:
        "results/benchmarks/ladder/saf/{depth}/{sites}/{atlas_step}/{sample}.bmk"
    params:
        atlas=ATLAS,
        prefix=lambda wildcards, output: output[0][: -len(".saf.idx")],
    threads: 2
    resources:
        time=short_time(3),
    conda:
        "../envs/atlas.yaml"
    shell:
        " {params.atlas} saf --glf {input.glf} --fasta {input.ref} --out {params.prefix} --noLogFile &> {log} "


rule lad_sfs_atlas:
    input:
        saf=multiext(f"{LAD_DIR}/{{depth}}/{{sites}}/{{atlas_step}}/{{sample}}", ".saf.idx", ".saf.gz", ".saf.pos.gz"),
    output:
        f"{LAD_DIR}/{{depth}}/{{sites}}/{{atlas_step}}/{{sample}}.ml",
    log:
        "results/logs/ladder/sfs/{depth}/{sites}/{atlas_step}/{sample}.log",
    benchmark:
        "results/benchmarks/ladder/sfs/{depth}/{sites}/{atlas_step}/{sample}.bmk"
    threads: 4
    resources:
        time=short_time(1),
        mem_mb=lambda wildcards, attempt: (48000 if wildcards.sites == "as_published" else 16000) * 2 ** (attempt - 1),
    conda:
        "../envs/ladder_angsd.yaml"
    shell:
        " realSFS {input.saf[0]} -P {threads} > {output} 2> {log} "


##### periods: Watterson's theta, pi and Tajima's D after each step #####

# The birds of a period together, as rep_saf_period and rep_theta_period do for their pipeline: site allele
# frequency likelihoods of the period on the sites where every bird has data, folded spectrum, thetas of every
# site, windows of thetaStat. The steps of ANGSD use the programs of the replication (0.928); the steps of
# ATLAS need realSFS and thetaStat 0.940, which read its files.
LAD_PERIOD = f"{LAD_DIR}/periods/{{depth}}/{{sites}}"


rule lad_saf_period_angsd:
    input:
        bams=lambda wildcards: [lad_step_bam(s, wildcards.angsd_step, wildcards.sites, wildcards.depth)
                                for s in rep_samples_of_period(wildcards.period)],
        sites=rep_sites_files,
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
        angsd=f"{REP_ANGSD}/angsd",
    output:
        saf=temp(multiext(f"{LAD_PERIOD}/{{angsd_step}}/{{period}}", ".saf.idx", ".saf.gz", ".saf.pos.gz")),
        bam_list=f"{LAD_PERIOD}/{{angsd_step}}/{{period}}.bam_list.txt",
    log:
        "results/logs/ladder/saf_period/{depth}/{sites}/{angsd_step}/{period}.log",
    benchmark:
        "results/benchmarks/ladder/saf_period/{depth}/{sites}/{angsd_step}/{period}.bmk"
    params:
        options=lad_angsd_options,
        sites=rep_sites_option,
        birds=lambda wildcards, input: len(input.bams),
        prefix=lambda wildcards, output: output.saf[0][: -len(".saf.idx")],
    # measured in the replication: 39 to 48 min for four fantails
    threads: 8
    resources:
        time=short_time(3),
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " printf '%s\\n' {input.bams} > {output.bam_list}; "
        " {input.angsd} -b {output.bam_list} {params.options} {params.sites} -P {threads} -minInd {params.birds} "
        "   -anc {input.ref} -out {params.prefix} &> {log} "


# `atlas saf` on the likelihood files of the birds of a period. By itself it keeps every site where one bird has
# data; minSamplesWithData makes it keep those where all have, as -minInd does for ANGSD.
rule lad_saf_period_atlas:
    input:
        glf=lambda wildcards: expand(f"{LAD_DIR}/{wildcards.depth}/{wildcards.sites}/{wildcards.atlas_step}/{{sample}}.glf.gz",
                                     sample=rep_samples_of_period(wildcards.period)),
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
    output:
        saf=temp(multiext(f"{LAD_PERIOD}/{{atlas_step}}/{{period}}", ".saf.idx", ".saf.gz", ".saf.pos.gz")),
    log:
        "results/logs/ladder/saf_period/{depth}/{sites}/{atlas_step}/{period}.log",
    benchmark:
        "results/benchmarks/ladder/saf_period/{depth}/{sites}/{atlas_step}/{period}.bmk"
    params:
        atlas=ATLAS,
        glf=lambda wildcards, input: ",".join(input.glf),
        birds=lambda wildcards, input: len(input.glf),
        prefix=lambda wildcards, output: output.saf[0][: -len(".saf.idx")],
    threads: 2
    resources:
        time=short_time(3),
        mem_mb=grow(7400),
    conda:
        "../envs/atlas.yaml"
    shell:
        " {params.atlas} saf --glf {params.glf} --fasta {input.ref} --minSamplesWithData {params.birds} "
        "   --out {params.prefix} --noLogFile &> {log} "


LAD_THETA_SHELL = (
    " ( {params.bin}realSFS {input.saf[0]} -P {threads} -fold 1 > {output.sfs} && "
    "   {params.bin}realSFS saf2theta {input.saf[0]} -sfs {output.sfs} -outname {params.prefix} -fold 1 && "
    "   {params.bin}thetaStat do_stat {output.thetas[0]} -win {params.window} -step {params.step} "
    "     -outnames {params.windows} ) 2> {log} "
)


# memory of realSFS as for rep_theta_period (rep_theta_mem: by the number of birds of the period)
rule lad_theta_period_angsd:
    input:
        saf=multiext(f"{LAD_PERIOD}/{{angsd_step}}/{{period}}", ".saf.idx", ".saf.gz", ".saf.pos.gz"),
        realsfs=f"{REP_ANGSD}/realSFS",
        thetastat=f"{REP_ANGSD}/thetaStat",
    output:
        sfs=f"{LAD_PERIOD}/{{angsd_step}}/{{period}}.sfs",
        thetas=temp(multiext(f"{LAD_PERIOD}/{{angsd_step}}/{{period}}", ".thetas.idx", ".thetas.gz")),
        windows=f"{LAD_PERIOD}/{{angsd_step}}/{{period}}_windows.pestPG",
    log:
        "results/logs/ladder/theta_period/{depth}/{sites}/{angsd_step}/{period}.log",
    benchmark:
        "results/benchmarks/ladder/theta_period/{depth}/{sites}/{angsd_step}/{period}.bmk"
    params:
        bin=f"{REP_ANGSD}/",
        prefix=lambda wildcards, output: output.thetas[0][: -len(".thetas.idx")],
        windows=lambda wildcards, output: output.windows[: -len(".pestPG")],
        window=REP["theta_window"],
        step=REP["theta_step"],
    threads: 8
    resources:
        time=short_time(2),
        mem_mb=rep_theta_mem,
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        LAD_THETA_SHELL


rule lad_theta_period_atlas:
    input:
        saf=multiext(f"{LAD_PERIOD}/{{atlas_step}}/{{period}}", ".saf.idx", ".saf.gz", ".saf.pos.gz"),
    output:
        sfs=f"{LAD_PERIOD}/{{atlas_step}}/{{period}}.sfs",
        thetas=temp(multiext(f"{LAD_PERIOD}/{{atlas_step}}/{{period}}", ".thetas.idx", ".thetas.gz")),
        windows=f"{LAD_PERIOD}/{{atlas_step}}/{{period}}_windows.pestPG",
    log:
        "results/logs/ladder/theta_period/{depth}/{sites}/{atlas_step}/{period}.log",
    benchmark:
        "results/benchmarks/ladder/theta_period/{depth}/{sites}/{atlas_step}/{period}.bmk"
    params:
        bin="",
        prefix=lambda wildcards, output: output.thetas[0][: -len(".thetas.idx")],
        windows=lambda wildcards, output: output.windows[: -len(".pestPG")],
        window=REP["theta_window"],
        step=REP["theta_step"],
    threads: 8
    resources:
        time=short_time(2),
        mem_mb=rep_theta_mem,
    conda:
        "../envs/ladder_angsd.yaml"
    shell:
        LAD_THETA_SHELL


def lad_period_windows(wildcards=None):
    files = []
    for sites in REP_SITES:
        for step in LAD_STEPS:
            for depth in ["full"] + (["equal"] if step in LAD_EQUAL_STEPS else []):
                files += expand(f"{LAD_DIR}/periods/{depth}/{sites}/{step}/{{period}}_windows.pestPG", period=REP_PERIODS)
    return files


rule lad_periods_table:
    input:
        published=expand(f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}_windows.pestPG", sites=REP_SITES, period=REP_PERIODS),
        windows=lad_period_windows,
    output:
        periods=f"{LAD_DIR}/periods.tsv",
        steps=f"{LAD_DIR}/period_steps.tsv",
        text=f"{LAD_DIR}/periods.txt",
    log:
        "results/logs/ladder/periods_table.log",
    params:
        ladder=LAD_DIR,
        replication=REP_DIR,
        historical=REP["historical"],
        periods=REP_PERIODS,
        sites=REP_SITES,
        steps=LAD_STEPS,
        equal_steps=LAD_EQUAL_STEPS,
    script:
        "../scripts/ladder_periods_table.py"


##### periods: FST between the two periods after each step #####

# Differentiation between the museum and the modern birds, with the commands of their script:
#
#   realSFS species_modern.saf.idx species_history.saf.idx > species_fst.ml
#   realSFS fst index species_modern.saf.idx species_history.saf.idx -sfs species_fst.ml -fstout species_fst
#   realSFS fst stats species_fst.fst.idx > species_fst.fst.txt
#
# that is: the joint spectrum of the two periods from the site allele frequency likelihoods of each (those of
# the period rules above; for `published`, those of the replication), `fst index` with that spectrum as prior
# and the estimator realSFS uses by default (-whichFst 0, Reynolds), and `fst stats` for the whole genome. The
# likelihoods are those of the sites where every bird of the period has data; realSFS keeps the sites present
# in both periods.
#
# Two things differ from their commands, neither of which changes the value:
# - the joint spectrum has (2a + 1)(2b + 1) values a site for a and b birds, too many to hold for a genome:
#   realSFS takes the sites in blocks (-nSites) and writes one spectrum a block, and the blocks are added.
#   On 4 million sites of the fantail FST is 0.070756 with blocks and 0.070758 without;
# - realSFS 0.940, which the steps of ATLAS need, stops its iterations at a change a thousand times smaller
#   than 0.928 does, and takes many times longer for the same spectrum: both are given the limits of 0.928
#   (-tole 1e-6 -maxIter 100).
#
# A second estimator is written next to theirs (-whichFst 1, Hudson's as in Bhatia et al. 2013, which ANGSD
# advises for small samples): with four or five birds a period the default one is far from zero for two
# samples of one population.
#
# The likelihoods of a period are temporary files. In a run from nothing they serve the thetas and FST and are
# then removed; on a finished run `snakemake ladder_fst` makes them again (and nothing else).
LAD_FST = f"{LAD_DIR}/fst/{{depth}}/{{sites}}"
# modern first, as in their commands
LAD_FST_PERIODS = [p for p in REP_PERIODS if p != REP["historical"]] + [REP["historical"]]
if len(LAD_FST_PERIODS) != 2:
    raise ValueError("FST of the ladder is between two periods; the samples table has " + ", ".join(REP_PERIODS))
LAD_FST_ESTIMATORS = {"as_published": 0, "hudson": 1}
LAD_FST_BLOCK = int(LAD.get("fst_block_sites", 20000000))
LAD_FST_STEPS = list(LAD.get("fst_steps", ["published", "clipped", "error_model"]))
unknown = sorted(set(LAD_FST_STEPS) - set(["published"] + LAD_STEPS))
if unknown:
    raise ValueError(f"ladder: fst_steps takes published, {', '.join(LAD_STEPS)}")


def lad_fst_saf(step, sites, depth):
    """The three files of each period, modern first (the .saf.idx are at 0 and 3)."""
    folder = f"{REP_DIR}/angsd/{sites}/periods" if step == "published" else f"{LAD_DIR}/periods/{depth}/{sites}/{step}"
    return [f"{folder}/{period}{ext}" for period in LAD_FST_PERIODS for ext in (".saf.idx", ".saf.gz", ".saf.pos.gz")]


def lad_fst_mem(wildcards, attempt):
    """Memory of realSFS on a block of sites: in proportion to the values a site (measured: 0.16 GB a million
    sites for four birds and four), with room to spare, doubled at each new try."""
    values = 1
    for period in LAD_FST_PERIODS:
        values *= 2 * len(rep_samples_of_period(period)) + 1
    return int(max(16000, 3 * 160 * (values / 81) * LAD_FST_BLOCK / 1e6) * 2 ** (attempt - 1))


LAD_FST_SHELL = (
    " ( {params.bin}realSFS {input.saf[0]} {input.saf[3]} -P {threads} -nSites {params.block} -tole 1e-6 -maxIter 100 "
    "     > {output.blocks} && "
    "   awk '{{ for (i = 1; i <= NF; i++) s[i] += $i; if (NF > n) n = NF }} "
    "        END {{ for (i = 1; i <= n; i++) printf \"%.6f%s\", s[i], (i < n ? \" \" : \"\\n\") }}' {output.blocks} > {output.sfs} && "
    "   for estimator in {params.estimators}; do "
    "     name=${{estimator%:*}}; "
    "     {params.bin}realSFS fst index {input.saf[0]} {input.saf[3]} -sfs {output.sfs} -whichFst ${{estimator#*:}} "
    "       -fstout {params.folder}/$name -P {threads} && "
    "     {params.bin}realSFS fst stats {params.folder}/$name.fst.idx > {params.folder}/$name.fst.txt && "
    "     rm -f {params.folder}/$name.fst.idx {params.folder}/$name.fst.gz || exit 1; "
    "   done ) 2> {log} "
)


rule lad_fst_angsd:
    input:
        saf=lambda wildcards: lad_fst_saf(wildcards.fst_angsd_step, wildcards.sites, wildcards.depth),
        realsfs=f"{REP_ANGSD}/realSFS",
    output:
        blocks=f"{LAD_FST}/{{fst_angsd_step}}/joint_blocks.sfs",
        sfs=f"{LAD_FST}/{{fst_angsd_step}}/joint.sfs",
        fst=[f"{LAD_FST}/{{fst_angsd_step}}/{estimator}.fst.txt" for estimator in LAD_FST_ESTIMATORS],
    wildcard_constraints:
        fst_angsd_step="|".join(["published"] + list(LAD_ANGSD_STEPS)),
    log:
        "results/logs/ladder/fst/{depth}/{sites}/{fst_angsd_step}.log",
    benchmark:
        "results/benchmarks/ladder/fst/{depth}/{sites}/{fst_angsd_step}.bmk"
    params:
        bin=f"{REP_ANGSD}/",
        block=LAD_FST_BLOCK,
        estimators=" ".join(f"{name}:{which}" for name, which in LAD_FST_ESTIMATORS.items()),
        folder=lambda wildcards, output: os.path.dirname(output.sfs),
    threads: 8
    resources:
        time=short_time(6),
        mem_mb=lad_fst_mem,
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        LAD_FST_SHELL


rule lad_fst_atlas:
    input:
        saf=lambda wildcards: lad_fst_saf(wildcards.atlas_step, wildcards.sites, wildcards.depth),
    output:
        blocks=f"{LAD_FST}/{{atlas_step}}/joint_blocks.sfs",
        sfs=f"{LAD_FST}/{{atlas_step}}/joint.sfs",
        fst=[f"{LAD_FST}/{{atlas_step}}/{estimator}.fst.txt" for estimator in LAD_FST_ESTIMATORS],
    log:
        "results/logs/ladder/fst/{depth}/{sites}/{atlas_step}.log",
    benchmark:
        "results/benchmarks/ladder/fst/{depth}/{sites}/{atlas_step}.bmk"
    params:
        bin="",
        block=LAD_FST_BLOCK,
        estimators=" ".join(f"{name}:{which}" for name, which in LAD_FST_ESTIMATORS.items()),
        folder=lambda wildcards, output: os.path.dirname(output.sfs),
    threads: 8
    resources:
        time=short_time(6),
        mem_mb=lad_fst_mem,
    conda:
        "../envs/ladder_angsd.yaml"
    shell:
        LAD_FST_SHELL


def lad_fst_steps():
    """(depth, step) of every FST: the steps of ladder: fst_steps at full depth; at equal depth only if asked for."""
    steps = [("full", step) for step in LAD_FST_STEPS]
    if LAD.get("fst_equal_depth", False):
        steps += [("equal", step) for step in LAD_FST_STEPS if step in LAD_EQUAL_STEPS]
    return steps


rule lad_fst_table:
    input:
        fst=[f"{LAD_DIR}/fst/{depth}/{sites}/{step}/{estimator}.fst.txt"
             for sites in REP_SITES for depth, step in lad_fst_steps() for estimator in LAD_FST_ESTIMATORS],
        sfs=[f"{LAD_DIR}/fst/{depth}/{sites}/{step}/joint.sfs" for sites in REP_SITES for depth, step in lad_fst_steps()],
    output:
        table=f"{LAD_DIR}/fst.tsv",
        text=f"{LAD_DIR}/fst.txt",
    log:
        "results/logs/ladder/fst_table.log",
    params:
        ladder=LAD_DIR,
        sites=REP_SITES,
        steps=lad_fst_steps(),
        estimators=list(LAD_FST_ESTIMATORS),
        periods=LAD_FST_PERIODS,
    script:
        "../scripts/ladder_fst_table.py"


##### table #####

def lad_spectra(wildcards=None):
    files = []
    for sites in REP_SITES:
        for step in LAD_STEPS:
            for depth in ["full"] + (["equal"] if step in LAD_EQUAL_STEPS else []):
                files += expand(f"{LAD_DIR}/{depth}/{sites}/{step}/{{sample}}.ml", sample=SAMPLES)
    return files


rule lad_table:
    input:
        samples=config["samples"],
        published=expand(f"{REP_DIR}/angsd/{{sites}}/birds/{{sample}}.ml", sites=REP_SITES, sample=SAMPLES),
        spectra=lad_spectra,
        depth=f"{LAD_DIR}/depth/equal_depth.tsv",
    output:
        birds=f"{LAD_DIR}/heterozygosity.tsv",
        steps=f"{LAD_DIR}/steps.tsv",
        text=f"{LAD_DIR}/ladder.txt",
    log:
        "results/logs/ladder/table.log",
    params:
        ladder=LAD_DIR,
        replication=REP_DIR,
        historical=REP["historical"],
        sites=REP_SITES,
        steps=LAD_STEPS,
        equal_steps=LAD_EQUAL_STEPS,
    script:
        "../scripts/ladder_table.py"
