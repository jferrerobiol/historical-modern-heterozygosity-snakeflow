# Replication of Liu et al. 2026 (Science 394:525): from raw reads to the heterozygosity of every bird, with
# their commands, options and program versions. Sources: the scripts they deposited (doi 10.57760/sciencedb.32463,
# "2.Sequence alignment and processing.sh" and "4.diversity estimation and population differentiation.sh") and
# the methods of their supplement. Nothing here is meant to be right: it is meant to be what they did.
#
# Where their scripts and their text leave a choice, the choice made here is said next to the rule.

REP = config["replication"]
REP_DIR = "results/replication"
REP_PERIOD = samples_table["period"].to_dict()
REP_PERIODS = sorted(set(REP_PERIOD.values()))
REP_ANGSD = f"resources/soft/angsd-{REP['angsd_version']}"

# Sites ANGSD works on (replication: sites of the config), one set of results for each:
#   neutral_sites   only the sites with GERP < 0: ANGSD gets their list (-sites)
#   as_published    their script: ANGSD gets the reads that overlap a neutral site and no list of sites, so
#                   it uses every site those reads cover, neutral or not
REP_SITES = list(REP["sites"])
unknown = sorted(set(REP_SITES) - {"neutral_sites", "as_published"})
if unknown or not REP_SITES:
    raise ValueError("replication: sites of the config takes neutral_sites and/or as_published")

wildcard_constraints:
    period="|".join(re.escape(p) for p in REP_PERIODS),
    sites="neutral_sites|as_published",


def rep_samples_of_period(period):
    return [s for s in SAMPLES if REP_PERIOD[s] == period]


##### reference #####

# "the processed reads were then mapped to the autosomes of species-specific reference genomes" (supplement):
# the assembled autosomes only, without Z, W, the unlocalised pieces and the unplaced contigs. Their coverage
# values agree with that: with the whole assembly as reference they would need more bases than the birds have.
rule rep_reference:
    input:
        fasta="resources/genome.fasta",
        fai="resources/genome.fasta.fai",
    output:
        fasta=f"{REP_DIR}/reference/autosomes.fasta",
    log:
        "results/logs/replication/reference.log",
    params:
        autosomes=" ".join(AUTOSOMES),
    conda:
        "../envs/replication_bwa.yaml"
    shell:
        " samtools faidx {input.fasta} {params.autosomes} > {output.fasta} 2> {log} "


# The index in a rule of its own, a moment later: Snakemake gives the outputs of a rule the time the job
# ended, to the same second, and ANGSD 0.928 stops when an index is not at least a second newer than its file
# ("looks older than corresponding fastafile. Please reindex").
rule rep_reference_index:
    input:
        f"{REP_DIR}/reference/autosomes.fasta",
    output:
        f"{REP_DIR}/reference/autosomes.fasta.fai",
    log:
        "results/logs/replication/reference_index.log",
    conda:
        "../envs/replication_bwa.yaml"
    shell:
        " sleep 2; samtools faidx {input} 2> {log} "


rule rep_bwa_index:
    input:
        f"{REP_DIR}/reference/autosomes.fasta",
    output:
        multiext(f"{REP_DIR}/reference/autosomes.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa"),
    log:
        "results/logs/replication/bwa_index.log",
    threads: 4
    conda:
        "../envs/replication_bwa.yaml"
    shell:
        "bwa index {input} &> {log}"


##### reads #####

# their command, with the memory and the threads of the job. No adapter sequence is given to bbduk.sh: it
# trims by quality, drops short reads and reads with many N, trims poly-A/G/C tails, and with ecco=t makes
# the two reads of a pair agree where they overlap.
# "When modern individuals originally intended for genome assembly were included in the final population
# genomic dataset (see details in table S1), we downsampled their sequencing data using Seqtk" (supplement);
# Table S1 marks them with an asterisk and says "downsampled to 30%"; their script has
#   seqtk sample -s100 sample.fq.gz 0.3 | gzip > sample.downsampled.fq.gz
# The same command, on each of the two files of the bird as the archive has them: with the same seed seqtk
# keeps the same reads of both. The samples table says which birds (column downsampled_in_paper).
# Checked on Trochalopteron subunicolor: with all its reads the assembled bird has 44.9x against their 13.5x
# (30.0%), while every other bird has their coverage to the second decimal.
REP_DOWNSAMPLED = (
    set(samples_table.index[samples_table["downsampled_in_paper"].astype(str).str.lower() == "yes"])
    if "downsampled_in_paper" in samples_table.columns else set()
)


def rep_raw_fastq(wildcards):
    """The reads their pipeline starts from: the files of the archive, or the 30% of them for the assembled bird."""
    if wildcards.sample in REP_DOWNSAMPLED:
        return {m: f"{REP_DIR}/reads/{wildcards.sample}---{wildcards.unit}.{k}.downsampled.fq.gz" for m, k in [("r1", 1), ("r2", 2)]}
    return get_fastq(wildcards)


rule rep_seqtk:
    input:
        unpack(get_fastq),
    output:
        r1=temp(f"{REP_DIR}/reads/{{sample}}---{{unit}}.1.downsampled.fq.gz"),
        r2=temp(f"{REP_DIR}/reads/{{sample}}---{{unit}}.2.downsampled.fq.gz"),
    log:
        "results/logs/replication/seqtk/{sample}---{unit}.log",
    benchmark:
        "results/benchmarks/replication/seqtk/{sample}---{unit}.bmk"
    params:
        seed=REP.get("downsample_seed", 100),
        fraction=REP.get("downsample_fraction", 0.3),
    threads: 4
    resources:
        time=short_time(3),
    conda:
        "../envs/replication_seqtk.yaml"
    shell:
        " ( seqtk sample -s{params.seed} {input.r1} {params.fraction} | gzip > {output.r1} ) 2> {log} & one=$!; "
        " ( seqtk sample -s{params.seed} {input.r2} {params.fraction} | gzip > {output.r2} ) 2> {log}.2 & two=$!; "
        " wait $one; a=$?; wait $two; b=$?; cat {log}.2 >> {log}; rm -f {log}.2; [ $a -eq 0 ] && [ $b -eq 0 ] "


rule rep_clumpify:
    input:
        unpack(rep_raw_fastq),
    output:
        r1=temp(f"{REP_DIR}/reads/{{sample}}---{{unit}}.1.clumped.fq.gz"),
        r2=temp(f"{REP_DIR}/reads/{{sample}}---{{unit}}.2.clumped.fq.gz"),
    log:
        "results/logs/replication/clumpify/{sample}---{unit}.log",
    benchmark:
        "results/benchmarks/replication/clumpify/{sample}---{unit}.bmk"
    threads: 8
    resources:
        time=short_time(3),
    conda:
        "../envs/replication_bbmap.yaml"
    shell:
        " clumpify.sh -Xmx$(( {resources.mem_mb} * 8 / 10000 ))g threads={threads} in1={input.r1} in2={input.r2} "
        "   out1={output.r1} out2={output.r2} pigz dedupe &> {log} "


rule rep_bbduk:
    input:
        r1=f"{REP_DIR}/reads/{{sample}}---{{unit}}.1.clumped.fq.gz",
        r2=f"{REP_DIR}/reads/{{sample}}---{{unit}}.2.clumped.fq.gz",
    output:
        r1=temp(f"{REP_DIR}/reads/{{sample}}---{{unit}}.1.trim.fq.gz"),
        r2=temp(f"{REP_DIR}/reads/{{sample}}---{{unit}}.2.trim.fq.gz"),
    log:
        "results/logs/replication/bbduk/{sample}---{unit}.log",
    benchmark:
        "results/benchmarks/replication/bbduk/{sample}---{unit}.bmk"
    params:
        options=REP["bbduk"],
    threads: 8
    resources:
        time=short_time(3),
    conda:
        "../envs/replication_bbmap.yaml"
    shell:
        " bbduk.sh -Xmx$(( {resources.mem_mb} * 8 / 10000 ))g threads={threads} in1={input.r1} in2={input.r2} "
        "   out1={output.r1} out2={output.r2} pigz ordered {params.options} &> {log} "


##### alignments #####

# bwa mem 0.7.17 with -M and their read group; sorted by samtools as in their script (their text says Sambamba)
rule rep_map:
    input:
        r1=f"{REP_DIR}/reads/{{sample}}---{{unit}}.1.trim.fq.gz",
        r2=f"{REP_DIR}/reads/{{sample}}---{{unit}}.2.trim.fq.gz",
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        idx=rules.rep_bwa_index.output,
    output:
        temp(f"{REP_DIR}/mapped/{{sample}}---{{unit}}.sorted.bam"),
    log:
        "results/logs/replication/map/{sample}---{unit}.log",
    benchmark:
        "results/benchmarks/replication/map/{sample}---{unit}.bmk"
    params:
        read_group=lambda wildcards: r"'@RG\tID:{s}\tLB:{s}\tSM:{s}\tPL:illumina\tPU:{s}'".format(s=wildcards.sample),
    # no more than 16 cores and 6 h: larger jobs wait for many hours when the account's priority is low.
    # Measured on the fantail: 48 min with 24 cores for 7 GB of reads
    threads: lambda wildcards: min(16, map_threads(wildcards))
    resources:
        time=short_time(6),
    conda:
        "../envs/replication_bwa.yaml"
    shell:
        " BASE=${{SLURM_SCRATCH:-results/snake-tmp}}; mkdir -p $BASE; T=$(mktemp -d -p $BASE); trap \"rm -rf $T\" EXIT; "
        " ( bwa mem -t {threads} -M -R {params.read_group} {input.ref} {input.r1} {input.r2} | "
        "   samtools sort -@ $(( {threads} - 1 )) -m 2G -T $T/sort -O bam -o {output} - ) 2> {log} "


# GATK 4.0.3 MarkDuplicates with its defaults: duplicates are marked, not removed (ANGSD leaves them out with
# -remove_bads 1). --CREATE_INDEX stands for their "samtools index". The bioconda package of this version
# installs the launcher of GATK under its older name, gatk-launch (same script, same options).
rule rep_mark_duplicates:
    input:
        mapped=lambda wildcards: expand(
            f"{REP_DIR}/mapped/{{sample}}---{{unit}}.sorted.bam",
            sample=wildcards.sample, unit=units.loc[units["sample"] == wildcards.sample, "unit"],
        ),
    output:
        bam=f"{REP_DIR}/dedup/{{sample}}_dedup.bam",
        bai=f"{REP_DIR}/dedup/{{sample}}_dedup.bai",
        metrics=f"{REP_DIR}/dedup/{{sample}}_dedup_metrics.txt",
    log:
        "results/logs/replication/mark_duplicates/{sample}.log",
    benchmark:
        "results/benchmarks/replication/mark_duplicates/{sample}.bmk"
    params:
        inputs=lambda wildcards, input: " ".join(f"-I {b}" for b in input.mapped),
    threads: 4
    resources:
        time=short_time(6),
    conda:
        "../envs/replication_gatk.yaml"
    shell:
        " T=$(mktemp -d -p results/snake-tmp); trap \"rm -rf $T\" EXIT; "
        " GATK=$(command -v gatk || command -v gatk-launch); "
        " $GATK --java-options \"-Xmx$(( {resources.mem_mb} * 8 / 10000 ))G -Djava.io.tmpdir=$T\" MarkDuplicates {params.inputs} "
        "   -O {output.bam} -M {output.metrics} --CREATE_INDEX true &> {log} "


# "We applied mapDamage v2.2.1 to rescale quality scores at damage sites in historical genomes": museum birds only
rule rep_mapdamage:
    input:
        bam=f"{REP_DIR}/dedup/{{sample}}_dedup.bam",
        ref=f"{REP_DIR}/reference/autosomes.fasta",
    output:
        bam=f"{REP_DIR}/mapdamage/{{sample}}/{{sample}}_dedup.rescaled.bam",
        misincorporation=f"{REP_DIR}/mapdamage/{{sample}}/misincorporation.txt",
    log:
        "results/logs/replication/mapdamage/{sample}.log",
    benchmark:
        "results/benchmarks/replication/mapdamage/{sample}.bmk"
    params:
        folder=lambda wildcards, output: os.path.dirname(output.bam),
    # one process, little memory. Measured on one chromosome of a museum fantail: 16,000 reads a second to read,
    # 20,000 a second to rescale, 3 minutes for the model: about 4 h for 113 million reads
    threads: 2
    resources:
        time=short_time(12),
    conda:
        "../envs/replication_mapdamage.yaml"
    # the temporary folder is given as a full path: Snakemake sets a relative one, and R, which compiles a small
    # program for the damage model from inside its own temporary folder, then does not find it and stops
    shell:
        " export TMPDIR=$(mktemp -d -p $PWD/results/snake-tmp); trap \"rm -rf $TMPDIR\" EXIT; "
        " mapDamage -i {input.bam} -r {input.ref} -d {params.folder} --rescale &> {log} "


def rep_final_bam(sample):
    """Final alignments of a bird: rescaled by mapDamage for the museum birds, as they are for the others."""
    if REP_PERIOD[sample] == REP["historical"]:
        return f"{REP_DIR}/mapdamage/{sample}/{sample}_dedup.rescaled.bam"
    return f"{REP_DIR}/dedup/{sample}_dedup.bam"


def rep_angsd_bam(sample, sites):
    """Alignments ANGSD reads: all of them when it is given the list of neutral sites (the reads elsewhere
    are not used), and the reads that overlap a neutral site when it is not (as_published)."""
    if sites == "as_published":
        return f"{REP_DIR}/neutral_bam/{sample}_neutral_region.bam"
    return rep_final_bam(sample)


def rep_sites_files(wildcards):
    """The indexed list of neutral sites, for the set of results that uses it."""
    if wildcards.sites == "neutral_sites":
        return multiext("results/neutral/neutral.sites.gz", "", ".bin", ".idx")
    return []


def rep_sites_option(wildcards, input):
    return f"-sites {input.sites[0]}" if wildcards.sites == "neutral_sites" else ""


# Their way of restricting the analysis to the neutral sites (as_published): the reads that overlap a neutral
# site are kept, whole, and ANGSD then uses every site those reads cover (it is given no list of sites).
# The sites are passed here with touching ones joined into intervals: the same reads are kept.
rule rep_neutral_bam:
    input:
        bam=lambda wildcards: rep_final_bam(wildcards.sample),
        bed="results/neutral/neutral.merged.bed",
    output:
        bam=temp(f"{REP_DIR}/neutral_bam/{{sample}}_neutral_region.bam"),
    log:
        "results/logs/replication/neutral_bam/{sample}.log",
    benchmark:
        "results/benchmarks/replication/neutral_bam/{sample}.bmk"
    threads: 4
    resources:
        time=short_time(6),
    conda:
        "../envs/replication_bwa.yaml"
    shell:
        " samtools view -@ {threads} -bh {input.bam} -L {input.bed} > {output.bam} 2> {log} "


##### quality control, to compare with their Table S1 (coverage, insert size, mapping quality) #####

rule rep_qualimap:
    input:
        f"{REP_DIR}/dedup/{{sample}}_dedup.bam",
    output:
        f"{REP_DIR}/qc/qualimap/{{sample}}/genome_results.txt",
    log:
        "results/logs/replication/qualimap/{sample}.log",
    benchmark:
        "results/benchmarks/replication/qualimap/{sample}.bmk"
    params:
        folder=lambda wildcards, output: os.path.dirname(output[0]),
    threads: 4
    resources:
        time=short_time(6),
    conda:
        "../envs/replication_qualimap.yaml"
    shell:
        " unset DISPLAY; qualimap bamqc -bam {input} -outformat HTML -outdir {params.folder} -nt {threads} "
        "   --java-mem-size=$(( {resources.mem_mb} * 8 / 10000 ))G &> {log} "


rule rep_pileup:
    input:
        f"{REP_DIR}/dedup/{{sample}}_dedup.bam",
    output:
        stats=f"{REP_DIR}/qc/pileup/{{sample}}_stats.txt",
        hist=f"{REP_DIR}/qc/pileup/{{sample}}_histogram.txt",
    log:
        "results/logs/replication/pileup/{sample}.log",
    threads: 4
    resources:
        time=short_time(4),
    conda:
        "../envs/replication_bbmap.yaml"
    shell:
        " pileup.sh -Xmx$(( {resources.mem_mb} * 8 / 10000 ))g in={input} out={output.stats} hist={output.hist} &> {log} "


##### ANGSD #####

# ANGSD 0.928 is not on bioconda (0.923 and 0.931 are): built from the tagged source with htslib of the time.
# The compilers of conda add -DNDEBUG, which removes every assert(); ANGSD reads and writes files inside
# asserts (the list of sites, the index of the saf files, realSFS, thetaStat), so a build with that flag runs
# without an error and gives empty or unreadable results. The flag is taken out, and the rule fails if it is
# found in the compiler calls.
rule rep_build_angsd:
    output:
        angsd=f"{REP_ANGSD}/angsd",
        realsfs=f"{REP_ANGSD}/realSFS",
        thetastat=f"{REP_ANGSD}/thetaStat",
    log:
        "results/logs/replication/build_angsd.log",
    params:
        version=REP["angsd_version"],
        htslib=REP["htslib_version"],
        folder=REP_ANGSD,
    threads: 4
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " ( B=$(realpath {params.folder})/build; rm -rf $B; mkdir -p $B; cd $B; "
        "   CPPFLAGS=${{CPPFLAGS:-}}; CFLAGS=${{CFLAGS:-}}; CXXFLAGS=${{CXXFLAGS:-}}; "
        "   export CPPFLAGS=\"${{CPPFLAGS//-DNDEBUG/}}\" CFLAGS=\"${{CFLAGS//-DNDEBUG/}}\" CXXFLAGS=\"${{CXXFLAGS//-DNDEBUG/}}\"; "
        "   curl -sSL https://github.com/samtools/htslib/releases/download/{params.htslib}/htslib-{params.htslib}.tar.bz2 | tar xj; "
        "   curl -sSL https://github.com/ANGSD/angsd/archive/refs/tags/{params.version}.tar.gz | tar xz; "
        "   cd htslib-{params.htslib}; ./configure; make -j {threads} lib-static; cd ..; "
        "   cd angsd-{params.version}; "
        "   make -j {threads} angsd HTSSRC=../htslib-{params.htslib} PACKAGE_VERSION={params.version}; "
        "   make -C misc realSFS thetaStat HTSSRC=$B/htslib-{params.htslib}; "
        "   cp angsd misc/realSFS misc/thetaStat ../..; cd ../..; rm -rf $B; "
        "   (./angsd || true) > version.txt 2>&1; grep -m 1 'angsd version' version.txt ) &> {log}; "
        " if grep -q -e '-DNDEBUG' {log}; then "
        "   echo 'compiled with -DNDEBUG: the programs are not usable and were removed' >> {log}; rm -f {output}; exit 1; fi "


# The neutral sites as ANGSD takes a list of sites: one line per site (sequence and position, counted from 1),
# from the intervals of neutral.merged.bed, and ANGSD's index of it
rule rep_neutral_sites_list:
    input:
        bed="results/neutral/neutral.merged.bed",
    output:
        "results/neutral/neutral.sites.gz",
    log:
        "results/logs/replication/neutral_sites_list.log",
    benchmark:
        "results/benchmarks/replication/neutral_sites_list.bmk"
    threads: 4
    resources:
        time=short_time(4),
    shell:
        " ( awk 'BEGIN {{OFS = \"\\t\"}} {{for (i = $2 + 1; i <= $3; i++) print $1, i}}' {input.bed} | gzip -c > {output} ) 2> {log} "


# ANGSD's index of the list, in a rule of its own for the reason given at rep_reference_index: with the list
# and its index stamped in the same second ANGSD stops ("looks newer than files ... Please delete").
rule rep_neutral_sites_index:
    input:
        sites="results/neutral/neutral.sites.gz",
        angsd=f"{REP_ANGSD}/angsd",
    output:
        multiext("results/neutral/neutral.sites.gz", ".bin", ".idx"),
    log:
        "results/logs/replication/neutral_sites_index.log",
    threads: 2
    resources:
        time=short_time(2),
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " sleep 2; {input.angsd} sites index {input.sites} &> {log} "


# "Individual-based heterozygosity (h) was computed following the standard ANGSD workflow": the site allele
# frequency likelihoods of one bird with the reference as ancestral state, the filters of their script
# (-remove_bads 1 -only_proper_pairs 1 -minMapQ 30 -minQ 20), then realSFS without folding.
# Their script shows the commands for a population; -minInd applies only there.
rule rep_saf_bird:
    input:
        bam=lambda wildcards: rep_angsd_bam(wildcards.sample, wildcards.sites),
        sites=rep_sites_files,
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
        angsd=f"{REP_ANGSD}/angsd",
    output:
        multiext(f"{REP_DIR}/angsd/{{sites}}/birds/{{sample}}", ".saf.idx", ".saf.gz", ".saf.pos.gz"),
    log:
        "results/logs/replication/saf_bird/{sites}/{sample}.log",
    benchmark:
        "results/benchmarks/replication/saf_bird/{sites}/{sample}.bmk"
    params:
        options=REP["angsd"],
        sites=rep_sites_option,
        prefix=lambda wildcards, output: output[0][: -len(".saf.idx")],
    threads: 4
    resources:
        time=long_time,
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " {input.angsd} -i {input.bam} {params.options} {params.sites} -P {threads} -anc {input.ref} -out {params.prefix} &> {log} "


rule rep_sfs_bird:
    input:
        saf=f"{REP_DIR}/angsd/{{sites}}/birds/{{sample}}.saf.idx",
        realsfs=f"{REP_ANGSD}/realSFS",
    output:
        f"{REP_DIR}/angsd/{{sites}}/birds/{{sample}}.ml",
    log:
        "results/logs/replication/sfs_bird/{sites}/{sample}.log",
    benchmark:
        "results/benchmarks/replication/sfs_bird/{sites}/{sample}.bmk"
    # realSFS holds every site in memory, about 43 bytes each for one bird. Measured on the fantail: 49 s and
    # 10.3 GB for the 238 million neutral sites of a bird; the sites under reads that touch a neutral site
    # (as_published) are three times as many
    threads: 4
    resources:
        time=short_time(1),
        mem_mb=lambda wildcards, attempt: (48000 if wildcards.sites == "as_published" else 16000) * 2 ** (attempt - 1),
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " {input.realsfs} {input.saf} -P {threads} > {output} 2> {log} "


# Watterson's theta and Tajima's D of the birds of one period, as in their script: all the birds of the period
# must have data at a site (-minInd), folded spectrum, windows of 50 kb every 20 kb
rule rep_saf_period:
    input:
        bams=lambda wildcards: [rep_angsd_bam(s, wildcards.sites) for s in rep_samples_of_period(wildcards.period)],
        sites=rep_sites_files,
        ref=f"{REP_DIR}/reference/autosomes.fasta",
        fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
        angsd=f"{REP_ANGSD}/angsd",
    output:
        saf=multiext(f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}", ".saf.idx", ".saf.gz", ".saf.pos.gz"),
        bam_list=f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}.bam_list.txt",
    log:
        "results/logs/replication/saf_period/{sites}/{period}.log",
    benchmark:
        "results/benchmarks/replication/saf_period/{sites}/{period}.bmk"
    params:
        options=REP["angsd"],
        sites=rep_sites_option,
        birds=lambda wildcards, input: len(input.bams),
        prefix=lambda wildcards, output: output.saf[0][: -len(".saf.idx")],
    threads: 8
    resources:
        time=long_time,
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " printf '%s\\n' {input.bams} > {output.bam_list}; "
        " {input.angsd} -b {output.bam_list} {params.options} {params.sites} -P {threads} -minInd {params.birds} "
        "   -anc {input.ref} -out {params.prefix} &> {log} "


def rep_theta_mem(wildcards, attempt):
    """Memory of realSFS on the birds of a period: as measured for four birds (9 values a site: 13.6 GB on the
    neutral sites, 41.3 GB for as_published), in proportion for more birds (2n + 1 values), doubled at each new try.
    Five birds ran out of memory with the figures of four."""
    birds = len(rep_samples_of_period(wildcards.period))
    base = 48000 if wildcards.sites == "as_published" else 20000
    return int(base * max(1, (2 * birds + 1) / 9) * 2 ** (attempt - 1))


rule rep_theta_period:
    input:
        saf=f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}.saf.idx",
        realsfs=f"{REP_ANGSD}/realSFS",
        thetastat=f"{REP_ANGSD}/thetaStat",
    output:
        sfs=f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}.sfs",
        thetas=f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}.thetas.idx",
        windows=f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}_windows.pestPG",
    log:
        "results/logs/replication/theta_period/{sites}/{period}.log",
    benchmark:
        "results/benchmarks/replication/theta_period/{sites}/{period}.bmk"
    params:
        prefix=lambda wildcards, output: output.thetas[: -len(".thetas.idx")],
        windows=lambda wildcards, output: output.windows[: -len(".pestPG")],
        window=REP["theta_window"],
        step=REP["theta_step"],
    # the memory of realSFS, by the measure of one bird (43 bytes a site with 3 values): the birds of a period
    # together have 9 values a site, about 70 bytes, on no more sites than one bird. Measured on the modern
    # fantails: 13.6 GB and 13 min on the neutral sites, 41.3 GB and 33 min for as_published
    threads: 8
    resources:
        time=short_time(2),
        mem_mb=rep_theta_mem,
    conda:
        "../envs/replication_angsd_build.yaml"
    shell:
        " ( {input.realsfs} {input.saf} -P {threads} -fold 1 > {output.sfs} && "
        "   {input.realsfs} saf2theta {input.saf} -sfs {output.sfs} -outname {params.prefix} -fold 1 && "
        "   {input.thetastat} do_stat {output.thetas} -win {params.window} -step {params.step} "
        "     -outnames {params.windows} ) 2> {log} "


##### tables #####

rule rep_tables:
    input:
        samples=config["samples"],
        sfs=expand(f"{REP_DIR}/angsd/{{sites}}/birds/{{sample}}.ml", sites=REP_SITES, sample=SAMPLES),
        qualimap=expand(f"{REP_DIR}/qc/qualimap/{{sample}}/genome_results.txt", sample=SAMPLES),
        metrics=expand(f"{REP_DIR}/dedup/{{sample}}_dedup_metrics.txt", sample=SAMPLES),
        pileup=expand(f"{REP_DIR}/qc/pileup/{{sample}}_stats.txt", sample=SAMPLES),
        windows=expand(f"{REP_DIR}/angsd/{{sites}}/periods/{{period}}_windows.pestPG", sites=REP_SITES, period=REP_PERIODS),
        neutral="results/neutral/neutral_summary.txt",
    output:
        birds=f"{REP_DIR}/heterozygosity.tsv",
        periods=f"{REP_DIR}/periods.tsv",
        text=f"{REP_DIR}/replication.txt",
    log:
        "results/logs/replication/tables.log",
    params:
        folder=REP_DIR,
        historical=REP["historical"],
        sites=REP_SITES,
        periods=REP_PERIODS,
    script:
        "../scripts/replication_tables.py"
