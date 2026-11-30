"""Tables of the replication of Liu et al. 2026: every bird next to the values of their Table S1.

Heterozygosity of a bird is, as in their script, the second value of its site frequency spectrum over the sum
of the three (realSFS on the site allele frequency likelihoods of that bird alone).

There is one set of rows for each set of sites ANGSD worked on (column `sites`): neutral_sites, only the
sites with GERP < 0, and as_published, every site covered by a read that overlaps a neutral site.
"""
import re
import sys

import pandas as pd

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

folder = snakemake.params.folder
samples = pd.read_table(snakemake.input.samples, dtype={"sample": str})


def qualimap(sample):
    """Mean coverage, median insert size and mean mapping quality from Qualimap's genome_results.txt."""
    text = open(f"{folder}/qc/qualimap/{sample}/genome_results.txt").read().replace(",", "")
    values = {}
    for name, pattern in [
        ("coverage", r"mean coverageData = ([\d.]+)X"),
        ("insert_size", r"median insert size = ([\d.]+)"),
        ("mapping_quality", r"mean mapping quality = ([\d.]+)"),
    ]:
        found = re.search(pattern, text)
        values[name] = float(found.group(1)) if found else float("nan")
    return values


def duplicates(sample):
    """Fraction of reads marked as duplicates (the libraries of a bird together)."""
    lines = open(f"{folder}/dedup/{sample}_dedup_metrics.txt").read().split("\n")
    start = next(i for i, line in enumerate(lines) if line.startswith("LIBRARY"))
    header = lines[start].split("\t")
    examined = marked = 0
    for line in lines[start + 1:]:
        if not line.strip():
            break
        row = dict(zip(header, line.split("\t")))
        examined += int(row["UNPAIRED_READS_EXAMINED"]) + 2 * int(row["READ_PAIRS_EXAMINED"])
        marked += int(row["UNPAIRED_READ_DUPLICATES"]) + 2 * int(row["READ_PAIR_DUPLICATES"])
    return marked / examined if examined else float("nan")


def pileup_coverage(sample):
    """Mean depth over the reference from the per-sequence table of pileup.sh (Avg_fold weighted by Length)."""
    table = pd.read_table(f"{folder}/qc/pileup/{sample}_stats.txt")
    return (table["Avg_fold"] * table["Length"]).sum() / table["Length"].sum()


quality = {}
for sample in samples["sample"]:
    quality[sample] = dict(qualimap(sample), coverage_pileup=pileup_coverage(sample), duplicates=duplicates(sample))

rows = []
for sites in snakemake.params.sites:
    for _, bird in samples.iterrows():
        sample = bird["sample"]
        sfs = [float(x) for x in open(f"{folder}/angsd/{sites}/birds/{sample}.ml").read().split()]
        q = quality[sample]
        row = {
            "sites": sites,
            "sample": sample,
            "period": bird["period"],
            "heterozygosity": sfs[1] / sum(sfs),
            "heterozygosity_paper": bird.get("h_paper"),
            "sites_used": round(sum(sfs)),
            "coverage_qualimap": q["coverage"],
            "coverage_pileup": q["coverage_pileup"],
            "coverage_paper": bird.get("coverage_paper"),
            "insert_size": q["insert_size"],
            "insert_size_paper": bird.get("insert_size_paper"),
            "mapping_quality": q["mapping_quality"],
            "duplicates": q["duplicates"],
        }
        if pd.notna(row["heterozygosity_paper"]):
            row["percent_from_paper"] = 100 * (row["heterozygosity"] / float(row["heterozygosity_paper"]) - 1)
        rows.append(row)
birds = pd.DataFrame(rows)
birds.to_csv(snakemake.output.birds, sep="\t", index=False, float_format="%.6g")

# Watterson's theta and Tajima's D of each period (windows of thetaStat)
rows = []
for sites in snakemake.params.sites:
    for period in snakemake.params.periods:
        windows = pd.read_table(f"{folder}/angsd/{sites}/periods/{period}_windows.pestPG")
        windows = windows[windows["nSites"] > 0]
        of_period = birds[(birds["sites"] == sites) & (birds["period"] == period)]
        rows.append({
            "sites": sites,
            "period": period,
            "birds": len(of_period),
            "heterozygosity_mean": of_period["heterozygosity"].mean(),
            "heterozygosity_paper_mean": pd.to_numeric(of_period["heterozygosity_paper"], errors="coerce").mean(),
            "windows": len(windows),
            "sites_in_windows_mean": windows["nSites"].mean(),
            "theta_w_per_site": windows["tW"].sum() / windows["nSites"].sum(),
            "theta_w_per_window_mean": windows["tW"].mean(),
            "tajimas_d_mean": windows["Tajima"].mean(),
            "tajimas_d_median": windows["Tajima"].median(),
        })
periods = pd.DataFrame(rows)
periods.to_csv(snakemake.output.periods, sep="\t", index=False, float_format="%.6g")

historical = snakemake.params.historical
with open(snakemake.output.text, "w") as out:
    out.write("Replication of Liu et al. 2026\n\n")
    out.write(open(snakemake.input.neutral).read() + "\n")
    out.write(birds.to_string(index=False, float_format=lambda v: f"{v:.5g}") + "\n\n")
    out.write(periods.to_string(index=False, float_format=lambda v: f"{v:.5g}") + "\n\n")
    for sites in snakemake.params.sites:
        old = periods[(periods["sites"] == sites) & (periods["period"] == historical)]
        new = periods[(periods["sites"] == sites) & (periods["period"] != historical)]
        if len(old) != 1 or len(new) != 1:
            continue
        out.write(f"{sites}\n")
        for name, label in [("heterozygosity_mean", "heterozygosity, here"), ("heterozygosity_paper_mean", "heterozygosity, their Table S1"),
                            ("theta_w_per_site", "Watterson's theta, here")]:
            a, b = float(old[name].iloc[0]), float(new[name].iloc[0])
            out.write(f"  change of {label}: {100 * (b - a) / a:+.1f}%\n")
        out.write(f"  change of Tajima's D, here: {float(new['tajimas_d_mean'].iloc[0]) - float(old['tajimas_d_mean'].iloc[0]):+.3f}\n")
