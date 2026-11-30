# Neutral sites as Liu et al. 2026 define them: sites of the reference whose GERP score, carried over from the
# zebra finch, is below 0. Their recipe ("4.diversity estimation and population differentiation.sh" of
# doi 10.57760/sciencedb.32463): the zebra finch genome is aligned to the reference with lastz, the alignments
# are chained and netted with the UCSC tools into a liftOver chain file, the GERP scores of Ensembl (alignment
# of 27 sauropsids, zebra finch coordinates) are carried over with liftOver, and the sites with a score < 0 kept.
# Neither the positions nor the chain files are in their deposits, so they are made again here.
#
# Two things differ from their script, and neither changes what is computed:
# - the zebra finch genome goes to lastz in a fixed number of parts (whole sequences, the large chromosomes
#   alone and the small scaffolds together) instead of one file per sequence, and "liftUp" is not needed
#   because no sequence is cut;
# - their chainNet and liftOver calls need chains with the zebra finch as target, while their lastz and
#   axtChain calls give chains with the reference as target: the chains are swapped (chainSwap) in between.
#   As written, their commands cannot run one after the other, so a step like this one was there.

NEU = config["neutral"]
NEU_DIR = "results/neutral"
NEU_PARTS = [f"{i:02d}" for i in range(1, int(NEU["parts"]) + 1)]

wildcard_constraints:
    part="[0-9]+",


rule neu_zebra_finch_genome:
    output:
        fasta=f"{NEU_DIR}/zebra_finch/genome.fasta",
        sizes=f"{NEU_DIR}/zebra_finch/genome.sizes",
    log:
        "results/logs/neutral/zebra_finch_genome.log",
    params:
        url=NEU["zebra_finch_fasta_url"],
    conda:
        "../envs/neutral.yaml"
    shell:
        # names cut at the first blank, as in the bigWig of the scores
        " ( curl -sSL --retry 5 {params.url} | gunzip -c | sed -e '/^>/ s/[[:space:]].*//' > {output.fasta} && "
        "   awk '/^>/ {{if (name != \"\") print name \"\\t\" n; name = substr($0, 2); n = 0; next}} {{n += length($0)}} "
        "        END {{print name \"\\t\" n}}' {output.fasta} > {output.sizes} ) 2> {log} "


rule neu_gerp_scores:
    output:
        f"{NEU_DIR}/zebra_finch/gerp_conservation_scores.bw",
    log:
        "results/logs/neutral/gerp_scores.log",
    params:
        url=NEU["gerp_bigwig_url"],
    conda:
        "../envs/neutral.yaml"
    shell:
        "curl -sSL --retry 5 -o {output} {params.url} 2> {log}"


rule neu_split_zebra_finch:
    input:
        f"{NEU_DIR}/zebra_finch/genome.fasta",
    output:
        expand(f"{NEU_DIR}/zebra_finch/parts/part_{{part}}.fasta", part=NEU_PARTS),
    log:
        "results/logs/neutral/split_zebra_finch.log",
    params:
        folder=f"{NEU_DIR}/zebra_finch/parts",
        parts=len(NEU_PARTS),
    conda:
        "../envs/neutral.yaml"
    shell:
        "python workflow/scripts/split_fasta.py {input} {params.folder} {params.parts} &> {log}"


# their command: the whole reference as target, zebra finch sequences as queries
rule neu_lastz:
    input:
        target=f"{REP_DIR}/reference/autosomes.fasta",
        query=f"{NEU_DIR}/zebra_finch/parts/part_{{part}}.fasta",
    output:
        temp(f"{NEU_DIR}/lastz/part_{{part}}.axt"),
    log:
        "results/logs/neutral/lastz/part_{part}.log",
    benchmark:
        "results/benchmarks/neutral/lastz/part_{part}.bmk"
    params:
        options=NEU["lastz"],
    threads: 4
    resources:
        time=short_time(2),
    conda:
        "../envs/neutral.yaml"
    shell:
        "lastz '{input.target}[multiple]' {input.query} {params.options} > {output} 2> {log}"


rule neu_axt_chain:
    input:
        axt=f"{NEU_DIR}/lastz/part_{{part}}.axt",
        target=f"{REP_DIR}/reference/autosomes.fasta",
        query=f"{NEU_DIR}/zebra_finch/genome.fasta",
    output:
        f"{NEU_DIR}/chain_raw/part_{{part}}.chain",
    log:
        "results/logs/neutral/axt_chain/part_{part}.log",
    benchmark:
        "results/benchmarks/neutral/axt_chain/part_{part}.bmk"
    threads: 2
    resources:
        time=short_time(2),
    conda:
        "../envs/neutral.yaml"
    shell:
        "axtChain -linearGap=medium -faQ -faT {input.axt} {input.target} {input.query} {output} &> {log}"


# chains of all the parts together and turned round (zebra finch as target), the net of the zebra finch,
# and the chains of that net: the file liftOver needs to go from zebra finch to reference coordinates
rule neu_over_chain:
    input:
        chains=expand(f"{NEU_DIR}/chain_raw/part_{{part}}.chain", part=NEU_PARTS),
        zebra_finch_sizes=f"{NEU_DIR}/zebra_finch/genome.sizes",
        reference_fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
    output:
        all_chains=temp(f"{NEU_DIR}/chain/zebrafinch_reference.all.chain"),
        net=f"{NEU_DIR}/chain/zebrafinch_reference.net",
        over=f"{NEU_DIR}/chain/zebrafinch_reference.over.chain",
    log:
        "results/logs/neutral/over_chain.log",
    benchmark:
        "results/benchmarks/neutral/over_chain.bmk"
    threads: 4
    resources:
        time=short_time(4),
    conda:
        "../envs/neutral.yaml"
    shell:
        " ( T=$(mktemp -d -p results/snake-tmp); trap \"rm -rf $T\" EXIT; "
        "   cut -f 1,2 {input.reference_fai} > $T/reference.sizes; "
        "   chainMergeSort {input.chains} | chainSwap stdin $T/swapped.chain; "
        "   chainMergeSort $T/swapped.chain > {output.all_chains}; "
        "   chainNet {output.all_chains} {input.zebra_finch_sizes} $T/reference.sizes {output.net} /dev/null; "
        "   netChainSubset {output.net} {output.all_chains} {output.over} ) &> {log} "


# scores of the zebra finch sequences of one part carried over to the reference.
# liftOver walks a chain from its first block for every line, and one chain covers most of a chromosome, so
# lifting the scores of a large chromosome in one go takes more than a day. The scores are lifted in pieces of
# consecutive lines instead, each with the chains reduced to the blocks its stretch overlaps
# (workflow/scripts/lift_pieces.py): liftOver decides on a line from the blocks that overlap it only, so the
# lifted lines are the same (checked on the fantail against whole chromosomes lifted in one go).
rule neu_lift_scores:
    input:
        scores=f"{NEU_DIR}/zebra_finch/gerp_conservation_scores.bw",
        chain=f"{NEU_DIR}/chain/zebrafinch_reference.over.chain",
        part=f"{NEU_DIR}/zebra_finch/parts/part_{{part}}.fasta",
    output:
        lifted=temp(f"{NEU_DIR}/lifted/part_{{part}}.bed"),
        counts=f"{NEU_DIR}/lifted/part_{{part}}.counts.tsv",
    log:
        "results/logs/neutral/lift_scores/part_{part}.log",
    benchmark:
        "results/benchmarks/neutral/lift_scores/part_{part}.bmk"
    params:
        lines=NEU["lift_lines"],
    threads: 4
    resources:
        time=short_time(2),
    conda:
        "../envs/neutral.yaml"
    shell:
        " ( T=$(mktemp -d -p results/snake-tmp); trap \"rm -rf $T\" EXIT; export LC_ALL=C; "
        "   bigWigInfo -chroms {input.scores} | awk '/^\\t/ {{print $1}}' | sort > $T/with_scores; "
        "   grep '^>' {input.part} | cut -c 2- | sort > $T/in_part; "
        "   for c in $(comm -12 $T/with_scores $T/in_part); do bigWigToBedGraph -chrom=$c {input.scores} stdout; done > $T/scores.bedGraph; "
        "   python workflow/scripts/lift_pieces.py $T/scores.bedGraph {input.chain} $T/pieces {params.lines}; "
        "   find $T/pieces -name '*.bedGraph' | sort | xargs -r -P {threads} -n 1 sh -c "
        "     'p=${{1%.bedGraph}}; liftOver $1 $p.chain $p.lifted $p.unmapped 2> $p.log || {{ cat $p.log >&2; exit 255; }}' sh; "
        "   find $T/pieces -name '*.lifted' | sort | xargs -r cat | sort -k1,1 -k2,2n -S 8G --parallel={threads} -T $T > {output.lifted}; "
        "   printf 'part\\tsequences_in_part\\tsequences_with_scores\\tzebra_finch_bp_with_score\\tbp_carried_over\\n' > {output.counts}; "
        "   printf '%s\\t%s\\t%s\\t%s\\t%s\\n' {wildcards.part} $(wc -l < $T/in_part) $(comm -12 $T/with_scores $T/in_part | wc -l) "
        "     $(awk '{{n += $3 - $2}} END {{print n + 0}}' $T/scores.bedGraph) $(awk '{{n += $3 - $2}} END {{print n + 0}}' {output.lifted}) >> {output.counts} ) &> {log} "


# every site of the reference that received a score (kept for the later steps, which also need the
# conserved sites), and the neutral ones: their "awk '$4 < 0'"
rule neu_neutral_sites:
    input:
        lifted=expand(f"{NEU_DIR}/lifted/part_{{part}}.bed", part=NEU_PARTS),
        counts=expand(f"{NEU_DIR}/lifted/part_{{part}}.counts.tsv", part=NEU_PARTS),
        reference_fai=f"{REP_DIR}/reference/autosomes.fasta.fai",
    output:
        scores=f"{NEU_DIR}/gerp.reference.bed.gz",
        scores_tbi=f"{NEU_DIR}/gerp.reference.bed.gz.tbi",
        neutral=f"{NEU_DIR}/neutral.bed.gz",
        neutral_tbi=f"{NEU_DIR}/neutral.bed.gz.tbi",
        merged=f"{NEU_DIR}/neutral.merged.bed",
        summary=f"{NEU_DIR}/neutral_summary.txt",
    log:
        "results/logs/neutral/neutral_sites.log",
    benchmark:
        "results/benchmarks/neutral/neutral_sites.bmk"
    params:
        below=NEU["neutral_below"],
    threads: 8
    resources:
        time=short_time(8),
    conda:
        "../envs/neutral.yaml"
    shell:
        " ( T=$(mktemp -d -p results/snake-tmp); trap \"rm -rf $T\" EXIT; export LC_ALL=C; "
        "   sort -m -k1,1 -k2,2n --batch-size=64 -T $T {input.lifted} | bgzip -@ {threads} > {output.scores}; "
        "   tabix -p bed {output.scores}; "
        "   bgzip -dc -@ {threads} {output.scores} | awk '$4 < {params.below}' | bgzip -@ {threads} > {output.neutral}; "
        "   tabix -p bed {output.neutral}; "
        "   bgzip -dc -@ {threads} {output.neutral} | cut -f 1-3 | bedtools merge -i stdin > {output.merged}; "
        "   bgzip -dc -@ {threads} {output.scores} | cut -f 1-3 | bedtools merge -i stdin > $T/scored.merged.bed; "
        "   python workflow/scripts/neutral_summary.py {input.reference_fai} $T/scored.merged.bed {output.merged} "
        "     {params.below} {input.counts} > {output.summary} ) &> {log} "
