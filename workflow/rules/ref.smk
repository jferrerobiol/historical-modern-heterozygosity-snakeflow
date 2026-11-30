# resources/genome.fasta and resources/genome.fasta.fai are put in place by the setup script of the analysis.

# bwa-mem2 gives the same alignments as bwa mem (checked on two runs of another species: every record identical)
# in about half the time. Its AVX2 build is called explicitly: the launcher would pick the AVX-512
# build on some nodes, and that build does not run on AMD processors.
rule bwa_mem2_index:
    input:
        "resources/genome.fasta",
    output:
        multiext("resources/genome.fasta", ".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac"),
    log:
        "results/logs/ref/bwa_mem2_index.log",
    params:
        bwa_mem2=BWA_MEM2,
    threads: 16
    conda:
        "../envs/bwa_mem2.yaml"
    shell:
        "{params.bwa_mem2} index {input} &> {log}"
