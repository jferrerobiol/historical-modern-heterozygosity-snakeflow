"""How much of the reference received a GERP score from the zebra finch, and how much of it is neutral.

Use:  neutral_summary.py reference.fai scored.merged.bed neutral.merged.bed threshold part_counts.tsv ...
"""
import sys

fai, scored_bed, neutral_bed, threshold = sys.argv[1:5]
count_files = sys.argv[5:]


def bed_length(path):
    total = intervals = 0
    with open(path) as f:
        for line in f:
            chrom, start, end = line.split("\t")[:3]
            total += int(end) - int(start)
            intervals += 1
    return total, intervals


reference = sum(int(line.split("\t")[1]) for line in open(fai))
scored, _ = bed_length(scored_bed)
neutral, neutral_intervals = bed_length(neutral_bed)

zebra_finch = carried = 0
for path in count_files:
    with open(path) as f:
        f.readline()
        fields = f.readline().split("\t")
        zebra_finch += int(fields[3])
        carried += int(fields[4])

print(f"reference (the sequences the reads are mapped to): {reference:,} bp")
print(f"zebra finch sites with a GERP score: {zebra_finch:,}")
print(f"of them carried over to the reference by liftOver: {carried:,} ({100 * carried / max(zebra_finch, 1):.1f}%)")
print(f"sites of the reference with a score: {scored:,} bp ({100 * scored / reference:.1f}% of the reference)")
print(f"  (the difference with the line above: sites of the reference reached from more than one zebra finch site)")
print(f"neutral sites (score < {threshold}): {neutral:,} bp in {neutral_intervals:,} intervals")
print(f"  {100 * neutral / reference:.1f}% of the reference, {100 * neutral / max(scored, 1):.1f}% of the sites with a score")
print("Liu et al. 2026: GERP < 0 'classified ~64% of the genomic landscape as putatively neutral across all species'")
