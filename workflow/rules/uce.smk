# Regions of the ultraconserved elements, where the ladder estimates the sequencing errors and the post-mortem
# damage of each bird (rule lad_error_model of workflow/rules/ladder.smk; ATLAS, Kousathanas et al. 2017,
# Genetics 205:317).
#
# Almost no real variation is expected in ultraconserved elements (Faircloth et al. 2012), so a difference
# among the reads of a bird there is an error or damage; the same elements exist in every bird species, and
# those of the sex chromosomes are left out so that every bird can be treated as diploid.
#
# Settings: recalibration: of the config (the name of the section is kept from earlier versions).

RECAL = config["recalibration"]


# The probes are not kept in this repository: they are fetched once from the repository of their authors
# (Faircloth et al. 2012, Syst. Biol. 61:717) and checked against the md5 of the file the analyses used.
# The address and the md5 can be changed in the config (recalibration: uce_probes_url, uce_probes_md5).
UCE_PROBES_URL = "https://raw.githubusercontent.com/faircloth-lab/uce-probe-sets/master/V1/uce-5k-probe-set/uce-5k-probes.fasta"
UCE_PROBES_MD5 = "bc0e103adf6b75cc75264d34580896d4"


rule uce_probes:
    output:
        RECAL["uce_probes"],
    log:
        "results/logs/uce_probes.log",
    params:
        url=RECAL.get("uce_probes_url", UCE_PROBES_URL),
        md5=RECAL.get("uce_probes_md5", UCE_PROBES_MD5),
    shell:
        " ( mkdir -p $(dirname {output}) && curl -fsSL --retry 3 -o {output}.tmp {params.url} && "
        "   echo '{params.md5}  {output}.tmp' | md5sum -c - && mv {output}.tmp {output} ) &> {log} "


# The probes are mapped like reads; a probe that maps to one place marks its element (the stretch of the
# genome under it). Elements on the sex chromosomes are left out, so that every bird can be treated as
# diploid; the others are widened by the flank and overlapping pieces are joined.
rule uce_regions:
    input:
        probes=RECAL["uce_probes"],
        ref="resources/genome.fasta",
        fai="resources/genome.fasta.fai",
        idx=rules.bwa_mem2_index.output,
    output:
        bed="results/recalibration/uce_regions.bed",
        report="results/recalibration/uce_regions.txt",
    log:
        "results/logs/uce_regions.log",
    params:
        bwa_mem2=BWA_MEM2,
        minq=RECAL["probe_min_mapping_quality"],
        flank=RECAL["flank"],
        autosomes=AUTOSOMES,
    threads: 8
    conda:
        "../envs/bwa_mem2.yaml"
    shell:
        " BASE=${{SLURM_SCRATCH:-results/snake-tmp}}; mkdir -p $BASE; T=$(mktemp -d -p $BASE); trap \"rm -rf $T\" EXIT; "
        " ( printf '%s\\n' {params.autosomes} > $T/autosomes.txt && "
        "   {params.bwa_mem2} mem -t {threads} {input.ref} {input.probes} > $T/probes.sam && "
        "   samtools view -F 0x904 -q {params.minq} $T/probes.sam | awk -F'\\t' -v OFS='\\t' '{{ c = $6; len = 0; "
        "       while (match(c, /^[0-9]+[MIDNSHP=X]/)) {{ n = substr(c, 1, RLENGTH - 1) + 0; op = substr(c, RLENGTH, 1); "
        "                                                if (op ~ /[MDN=X]/) len += n; c = substr(c, RLENGTH + 1) }} "
        "       print $3, $4 - 1, $4 - 1 + len }}' > $T/probes.bed && "
        "   awk -F'\\t' -v OFS='\\t' -v f={params.flank} 'FILENAME == ARGV[1] {{ keep[$1] = 1; next }} FILENAME == ARGV[2] {{ len[$1] = $2; next }} "
        "       ($1 in keep) {{ s = $2 - f; if (s < 0) s = 0; e = $3 + f; if (e > len[$1]) e = len[$1]; print $1, s, e }}' "
        "       $T/autosomes.txt {input.fai} $T/probes.bed | sort -k1,1 -k2,2n | "
        "   awk -F'\\t' -v OFS='\\t' 'c != $1 || $2 > e {{ if (c != \"\") print c, s, e; c = $1; s = $2; e = $3; next }} $3 > e {{ e = $3 }} "
        "       END {{ if (c != \"\") print c, s, e }}' > {output.bed} && "
        "   [ -s {output.bed} ] && "
        "   {{ echo \"probes: $(grep -c '>' {input.probes})\"; "
        "      echo \"probes mapped to one place (mapping quality {params.minq} or more): $(wc -l < $T/probes.bed)\"; "
        "      echo \"of those on the ordinary chromosomes: $(awk 'FILENAME == ARGV[1] {{ k[$1] = 1; next }} ($1 in k)' $T/autosomes.txt $T/probes.bed | wc -l)\"; "
        "      awk '{{ n += $3 - $2 }} END {{ print \"regions (probes plus {params.flank} bp on each side, joined): \" NR \", \" n \" bp\" }}' {output.bed}; "
        "   }} > {output.report} ) 2> {log} "
