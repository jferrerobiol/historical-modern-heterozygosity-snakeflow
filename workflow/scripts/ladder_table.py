"""Tables of the ladder (workflow/rules/ladder.smk): heterozygosity of every bird after each step.

Heterozygosity of a bird is, at every step, the second value of its site frequency spectrum over the sum of
the three (realSFS on the site allele frequency likelihoods of that bird alone).

heterozygosity.tsv  one line per set of sites, depth, step and bird
steps.tsv           one line per set of sites, depth and step: mean of the museum birds, mean of the modern
                    birds, change from museum to modern, and how each mean moved from the step before
ladder.txt          the same, to read
"""
import sys

import pandas as pd

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

LABELS = {
    "published": "their pipeline",
    "clipped": "+ overlapping mates clipped",
    "gatk": "+ GATK likelihood in place of SAMtools",
    "atlas_nomodel": "check: ATLAS, no error model, no mapDamage",
    "error_model": "+ errors and damage modelled (ATLAS), no mapDamage",
}
# the step each step is compared with: atlas_nomodel is a check next to the ladder, not a step of it
BEFORE = {"clipped": "published", "gatk": "clipped", "atlas_nomodel": "gatk", "error_model": "gatk"}

ladder, replication = snakemake.params.ladder, snakemake.params.replication
historical = snakemake.params.historical
samples = pd.read_table(snakemake.input.samples, dtype={"sample": str})
depths = pd.read_table(snakemake.input.depth, dtype={"sample": str}).set_index("sample")


def spectrum(path):
    values = [float(x) for x in open(path).read().split()]
    if len(values) != 3 or sum(values) <= 0:
        raise ValueError(f"{path}: not the spectrum of one bird")
    return values


rows = []
for sites in snakemake.params.sites:
    for step in ["published"] + list(snakemake.params.steps):
        for depth in ["full"] + (["equal"] if step in snakemake.params.equal_steps else []):
            for _, bird in samples.iterrows():
                sample = bird["sample"]
                if step == "published":
                    path = f"{replication}/angsd/{sites}/birds/{sample}.ml"
                else:
                    path = f"{ladder}/{depth}/{sites}/{step}/{sample}.ml"
                sfs = spectrum(path)
                rows.append({
                    "sites": sites,
                    "depth": depth,
                    "step": step,
                    "sample": sample,
                    "period": bird["period"],
                    "heterozygosity": sfs[1] / sum(sfs),
                    "sites_used": round(sum(sfs)),
                    "heterozygosity_paper": bird.get("h_paper"),
                    "depth_after_clipping": depths.loc[sample, "depth"],
                    "depth_used": depths.loc[sample, "equal_depth"] if depth == "equal" else depths.loc[sample, "depth"],
                })
birds = pd.DataFrame(rows)

# Every step of a bird works on the same sites, within a little (clipping and the rescaled qualities take a few
# away). A step with clearly fewer has lost part of the genome: ANGSD 0.928 has been seen to stop reading in
# the middle of the alignments of one bird and end as if nothing had happened. No table is written then.
counts = birds[birds["step"] != "published"].groupby(["sites", "depth", "sample"])["sites_used"].agg(["min", "max"])
counts["published"] = birds[birds["step"] == "published"].set_index(["sites", "depth", "sample"])["sites_used"]
short = counts[(counts["min"] < 0.98 * counts["max"]) | (counts["published"] < 0.9 * counts["max"])]
if len(short):
    lost = birds.merge(short.reset_index()[["sites", "depth", "sample"]])
    raise ValueError("steps with fewer sites than the other steps of the same bird (a result cut short):\n"
                     + lost[["sites", "depth", "sample", "step", "sites_used"]].to_string(index=False))
birds.to_csv(snakemake.output.birds, sep="\t", index=False, float_format="%.6g")

rows = []
for (sites, depth, step), group in birds.groupby(["sites", "depth", "step"], sort=False):
    old = group.loc[group["period"] == historical, "heterozygosity"]
    new = group.loc[group["period"] != historical, "heterozygosity"]
    rows.append({
        "sites": sites,
        "depth": depth,
        "step": step,
        "what": LABELS.get(step, step),
        "museum_birds": len(old),
        "modern_birds": len(new),
        "museum_mean": old.mean(),
        "modern_mean": new.mean(),
        "museum_min": old.min(),
        "museum_max": old.max(),
        "change_museum_to_modern_percent": 100 * (new.mean() / old.mean() - 1),
    })
steps = pd.DataFrame(rows)

# how the mean of each period moved from the step before (at the same depth when that step was run at it,
# at full depth otherwise)
key = steps.set_index(["sites", "depth", "step"])
for i, row in steps.iterrows():
    before = BEFORE.get(row["step"])
    if before is None:
        continue
    at = (row["sites"], row["depth"], before)
    if at not in key.index:
        at = (row["sites"], "full", before)
    for period in ["museum", "modern"]:
        steps.loc[i, f"{period}_from_step_before_percent"] = 100 * (row[f"{period}_mean"] / key.loc[at, f"{period}_mean"] - 1)
    steps.loc[i, "step_before"] = before if at[1] == row["depth"] else f"{before} (full depth)"
steps.to_csv(snakemake.output.steps, sep="\t", index=False, float_format="%.6g")

with open(snakemake.output.text, "w") as out:
    out.write("The ladder: heterozygosity of the birds after each step\n\n")
    out.write("Depth after clipping (bases used: proper pairs, mapping and base quality of their ANGSD command)\n")
    out.write(depths.reset_index().to_string(index=False) + "\n\n")
    for (sites, depth), group in steps.groupby(["sites", "depth"], sort=False):
        out.write(f"{sites}, {'every bird at its own depth' if depth == 'full' else 'every bird at the depth of the least covered one'}\n")
        shown = group[["what", "museum_mean", "modern_mean", "change_museum_to_modern_percent",
                       "museum_from_step_before_percent", "modern_from_step_before_percent", "step_before"]]
        out.write(shown.to_string(index=False, float_format=lambda v: f"{v:.5g}", na_rep="") + "\n\n")
    wide = birds.pivot_table(index=["sites", "depth", "period", "sample", "heterozygosity_paper"], columns="step",
                             values="heterozygosity", sort=False)
    out.write(wide.reset_index().to_string(index=False, float_format=lambda v: f"{v:.5g}", na_rep="") + "\n")
