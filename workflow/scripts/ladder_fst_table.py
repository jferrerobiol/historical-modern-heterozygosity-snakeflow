"""
The ladder, for the differentiation between the two periods: FST between the museum and the modern birds after
each step, from `realSFS fst stats` (two values: the mean of the ratios of the sites, "unweighted", and the
ratio of the sums, "weighted", which is the one to quote for a genome). Estimator `as_published` is the one
their commands use (the default of realSFS); `hudson` is the one advised for small samples.

sites_in_both is the sum of the joint spectrum: the sites where every bird of both periods has data.
"""
import pandas as pd

LABELS = {
    "published": "their pipeline",
    "clipped": "+ overlapping mates clipped",
    "gatk": "+ GATK likelihood in place of SAMtools",
    "atlas_nomodel": "check: ATLAS, no error model, no mapDamage",
    "error_model": "+ errors and damage modelled (ATLAS), no mapDamage",
}
ladder = snakemake.params.ladder

rows = []
for sites in snakemake.params.sites:
    for depth, step in snakemake.params.steps:
        folder = f"{ladder}/fst/{depth}/{sites}/{step}"
        with open(f"{folder}/joint.sfs") as handle:
            in_both = sum(float(value) for value in handle.read().split())
        for estimator in snakemake.params.estimators:
            with open(f"{folder}/{estimator}.fst.txt") as handle:
                values = handle.read().split()
            if len(values) < 2:
                raise ValueError(f"{folder}/{estimator}.fst.txt: two values expected from realSFS fst stats, found {values}")
            rows.append({
                "sites": sites,
                "depth": depth,
                "step": step,
                "what": LABELS[step],
                "estimator": estimator,
                "sites_in_both": in_both,
                "fst_unweighted": float(values[0]),
                "fst_weighted": float(values[1]),
            })
fst = pd.DataFrame(rows)

# Every step works on the same sites, within a little: a step with clearly fewer has lost part of the genome
# (see ladder_table.py). No table is written then.
counts = fst.groupby(["sites", "depth"])["sites_in_both"].agg(["min", "max"])
short = counts[counts["min"] < 0.95 * counts["max"]]
if len(short):
    lost = fst.merge(short.reset_index()[["sites", "depth"]]).drop_duplicates(["sites", "depth", "step"])
    raise ValueError("steps with fewer sites than the other steps (a result cut short):\n"
                     + lost[["sites", "depth", "step", "sites_in_both"]].to_string(index=False))
fst.to_csv(snakemake.output.table, sep="\t", index=False, float_format="%.6g")

with open(snakemake.output.text, "w") as out:
    out.write(f"The ladder: FST between {snakemake.params.periods[0]} and {snakemake.params.periods[1]} birds after each step "
              "(weighted: ratio of the sums over the sites)\n")
    wide = fst.pivot_table(index=["sites", "depth", "step", "what", "sites_in_both"], columns="estimator",
                           values="fst_weighted", sort=False).reset_index()
    for (sites, depth), table in wide.groupby(["sites", "depth"], sort=False):
        out.write(f"\n{sites}, {'every bird at its own depth' if depth == 'full' else 'every bird at the depth of the least covered one'}\n")
        out.write(table.drop(columns=["sites", "depth", "step"]).to_string(index=False, float_format=lambda v: f"{v:.5g}") + "\n")
