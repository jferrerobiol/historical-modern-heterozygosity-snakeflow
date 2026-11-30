"""
The ladder, for the periods: Watterson's theta, pi and Tajima's D of the museum birds and of the modern birds
after each step, from the windows of thetaStat (as replication_tables.py does for their pipeline).

theta and pi are given per site: their sum over the windows divided by the number of sites of those windows
(the windows overlap, which weights every site the same way in both sums). Tajima's D is the mean and the
median of the windows.
"""
import pandas as pd

LABELS = {
    "published": "their pipeline",
    "clipped": "+ overlapping mates clipped",
    "gatk": "+ GATK likelihood in place of SAMtools",
    "atlas_nomodel": "check: ATLAS, no error model, no mapDamage",
    "error_model": "+ errors and damage modelled (ATLAS), no mapDamage",
}
historical = snakemake.params.historical
ladder, replication = snakemake.params.ladder, snakemake.params.replication

rows = []
for sites in snakemake.params.sites:
    for depth, steps in [("full", ["published"] + list(snakemake.params.steps)), ("equal", list(snakemake.params.equal_steps))]:
        for step in steps:
            for period in snakemake.params.periods:
                if step == "published":
                    path = f"{replication}/angsd/{sites}/periods/{period}_windows.pestPG"
                else:
                    path = f"{ladder}/periods/{depth}/{sites}/{step}/{period}_windows.pestPG"
                windows = pd.read_table(path)
                windows = windows[windows["nSites"] > 0]
                rows.append({
                    "sites": sites,
                    "depth": depth,
                    "step": step,
                    "what": LABELS[step],
                    "period": "museum" if period == historical else "modern",
                    "windows": len(windows),
                    "sites_in_windows_mean": windows["nSites"].mean(),
                    "theta_w_per_site": windows["tW"].sum() / windows["nSites"].sum(),
                    "pi_per_site": windows["tP"].sum() / windows["nSites"].sum(),
                    "tajimas_d_mean": windows["Tajima"].mean(),
                    "tajimas_d_median": windows["Tajima"].median(),
                })
periods = pd.DataFrame(rows)

# Every step of a period works on the same sites, within a little: a step with clearly fewer has lost part of
# the genome (see ladder_table.py). No table is written then.
periods["sites_in_windows"] = periods["windows"] * periods["sites_in_windows_mean"]
counts = periods.groupby(["sites", "depth", "period"])["sites_in_windows"].agg(["min", "max"])
short = counts[counts["min"] < 0.95 * counts["max"]]
if len(short):
    lost = periods.merge(short.reset_index()[["sites", "depth", "period"]])
    raise ValueError("steps with fewer sites than the other steps of the same period (a result cut short):\n"
                     + lost[["sites", "depth", "period", "step", "windows", "sites_in_windows"]].to_string(index=False))
periods = periods.drop(columns="sites_in_windows")
periods.to_csv(snakemake.output.periods, sep="\t", index=False, float_format="%.6g")

# one line a step: museum and modern side by side, and the change from museum to modern
values = ["theta_w_per_site", "pi_per_site", "tajimas_d_mean"]
keys = ["sites", "depth", "step", "what"]
wide = periods.pivot_table(index=keys, columns="period", values=values, sort=False)
wide.columns = [f"{value}_{period}" for value, period in wide.columns]
wide = wide.reset_index()
if {"theta_w_per_site_museum", "theta_w_per_site_modern"} <= set(wide.columns):
    for value in ["theta_w_per_site", "pi_per_site"]:
        wide[f"{value}_change_percent"] = 100 * (wide[f"{value}_modern"] / wide[f"{value}_museum"] - 1)
    wide["tajimas_d_change"] = wide["tajimas_d_mean_modern"] - wide["tajimas_d_mean_museum"]
wide.to_csv(snakemake.output.steps, sep="\t", index=False, float_format="%.6g")

with open(snakemake.output.text, "w") as out:
    out.write("The ladder: Watterson's theta, pi (per site) and Tajima's D (mean of the windows) of each period after each step\n")
    for (sites, depth), table in wide.groupby(["sites", "depth"], sort=False):
        out.write(f"\n{sites}, {'every bird at its own depth' if depth == 'full' else 'every bird at the depth of the least covered one'}\n")
        out.write(table.drop(columns=["sites", "depth", "step"]).to_string(index=False, float_format=lambda v: f"{v:.5g}") + "\n")
