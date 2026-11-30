"""Checks of Liu et al. 2026 (Science 394:525) that need only their own tables: no reads, no reanalysis.

Table S1 gives, for each of 588 birds, the heterozygosity (h), the coverage, the median insert size (the
fragment length), the mean mapping quality and the sampling year. Table S3 gives, for each species, the
change per generation of Watterson's theta, of h and of Tajima's D.

1. Spread. Birds of one population and period should have similar h. The spread among the museum birds of
   a species is compared with the spread among its modern birds.
2. Technical covariates. Within a species and period, h should not depend on how fragmented the DNA of a
   specimen is, nor on its coverage or mapping quality. Values are centred on the mean of the species and
   period; the test shuffles the covariate among the birds of the same species (10,000 times).
3. Shape of the difference across species. A loss of diversity is a proportion of what was there: the
   museum mean of a species would be the modern mean times a factor (a line through the origin). Error adds
   the same amount whatever the diversity: a line of slope 1 with an intercept.
4. Tajima's D. Errors are alleles seen once, which raise Watterson's theta more than h and make D negative.
5. Fragment length among modern birds: h of each bird against the other modern birds of its species, by
   how much shorter or longer its fragments are than theirs.
6. The effective population size that the reported loss needs, if it were drift: h falls by 1/(2N) per
   generation, so N = 1 / (2 (1 - (modern/museum)^(1/generations))).

Use:  python 03_table_checks.py Liu2026_tableS1.tsv science.aef3063_sm.pdf results/table_checks
"""
import math
import re
import sys

import numpy as np
import pandas as pd

RNG = np.random.default_rng(1)
PERMUTATIONS = 10000
COVARIATES = ["insert_size", "coverage", "mapping_quality", "year"]


def table_s3(pdf_path):
    """Species, change per generation of theta, h (both x 1e-4) and Tajima's D, and the population abundance
    (number of birds of the species, from their reference 73), from the supplementary PDF."""
    import pdfplumber
    lines = []
    with pdfplumber.open(pdf_path) as pdf:
        start = next(i for i, p in enumerate(pdf.pages) if (p.extract_text() or "").lstrip().startswith("Table S3"))
        for p in pdf.pages[start:]:
            text = p.extract_text() or ""
            if p.page_number > start + 1 and not re.search(r"-?\d+\.\d+ -?\d+\.\d+ -?0\.\d{4} ", text):
                break
            lines += text.splitlines()
    # change of theta, of h, of D, then hand-wing index, adult survival, clutch size and population abundance
    numbers = r"(-?\d+\.\d+) (-?\d+\.\d+) (-?\d\.\d{4}) \d+(?:\.\d+)? \d\.\d+ \d+(?:\.\d+)? ([\d,]+) "
    rows = []
    for i, line in enumerate(lines):
        m = re.match(r"(?:([A-Z][a-z]+ [a-z]+) )?" + numbers, line)
        if not m:
            continue
        # a name too long for its cell is written on the lines above and below the numbers
        name = m.group(1) or f"{lines[i - 1].strip()} {lines[i + 1].strip()}"
        rows.append({"species": name, "d_theta": float(m.group(2)), "d_h": float(m.group(3)), "d_D": float(m.group(4)),
                     "abundance": int(m.group(5).replace(",", ""))})
    return pd.DataFrame(rows)


def sign_test(k, n):
    """Two-sided exact probability of k or a more extreme count out of n when both signs are equally likely."""
    tail = sum(math.comb(n, i) for i in range(max(k, n - k), n + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def spearman(x, y):
    return pd.Series(x).rank().corr(pd.Series(y).rank())


def bootstrap(function, n, times=5000):
    """2.5% and 97.5% points of function(rows) over samples of the n rows with replacement."""
    values = np.array([function(RNG.integers(0, n, n)) for _ in range(times)])
    return np.nanpercentile(values, [2.5, 97.5], axis=0)


def within_species(birds, covariate):
    """Correlation and slope of h on a covariate among the birds of the same species (values centred on the
    species mean), with the probability of a correlation as strong when the covariate is shuffled within species."""
    g = birds.groupby("species")
    h = (birds["h_paper"] - g["h_paper"].transform("mean")).to_numpy()
    # h as a fraction of the species mean, so that species of high and low diversity weigh the same
    h_rel = (birds["h_paper"] / g["h_paper"].transform("mean") - 1).to_numpy()
    x = (birds[covariate] - g[covariate].transform("mean")).to_numpy()
    groups = [np.flatnonzero(birds["species"].to_numpy() == s) for s in birds["species"].unique()]
    observed = np.corrcoef(x, h_rel)[0, 1]
    shuffled = np.empty(PERMUTATIONS)
    for k in range(PERMUTATIONS):
        xp = x.copy()
        for idx in groups:
            xp[idx] = x[RNG.permutation(idx)]
        shuffled[k] = np.corrcoef(xp, h_rel)[0, 1]
    per_species = [np.corrcoef(d[covariate], d["h_paper"])[0, 1] for _, d in g if d[covariate].nunique() > 1]
    negative = int(sum(r < 0 for r in per_species))
    return {"covariate": covariate, "birds": len(birds), "r_within_species": observed,
            "p_shuffled": (np.sum(np.abs(shuffled) >= abs(observed)) + 1) / (PERMUTATIONS + 1),
            "slope_h_per_unit": (x * h).sum() / (x * x).sum(),
            "slope_percent_of_species_mean_per_unit": 100 * (x * h_rel).sum() / (x * x).sum(),
            "species_with_negative_r": negative, "species": len(per_species),
            "p_sign": sign_test(negative, len(per_species))}


def line(x, y):
    """Ordinary least squares and major-axis (both variables with noise) slope and intercept of y on x."""
    slope = np.cov(x, y)[0, 1] / np.var(x, ddof=1)
    major = np.sign(slope) * np.std(y, ddof=1) / np.std(x, ddof=1)
    return np.array([slope, np.mean(y) - slope * np.mean(x), major, np.mean(y) - major * np.mean(x)])


def main(table_s1, supplement, prefix):
    birds = pd.read_table(table_s1)
    out = open(prefix + ".txt", "w")

    def say(*text):
        print(*text)
        print(*text, file=out)

    # ---- 1. spread among the birds of a species and period
    g = birds.groupby(["species", "period"])["h_paper"]
    spread = pd.DataFrame({"n": g.size(), "mean": g.mean(), "sd": g.std(), "min": g.min(), "max": g.max()})
    spread["cv"] = spread["sd"] / spread["mean"]
    spread["max_over_min"] = spread["max"] / spread["min"]
    species = spread.unstack("period")
    species.columns = [f"{a}_{b}" for a, b in species.columns]
    species = species.reset_index()
    n = len(species)
    say(f"1. SPREAD OF h AMONG THE BIRDS OF A SPECIES ({n} species, {len(birds)} birds)")
    for what in ["sd", "cv", "max_over_min"]:
        h, m = species[f"{what}_historical"], species[f"{what}_modern"]
        k = int((h > m).sum())
        say(f"   {what:13s} median museum {h.median():.4g}, modern {m.median():.4g}; "
            f"museum larger in {k}/{n} species (sign test p = {sign_test(k, n):.2g})")
    for limit in [1.25, 1.5, 2]:
        say(f"   species whose highest bird is more than {limit}x its lowest: museum "
            f"{int((species['max_over_min_historical'] > limit).sum())}, modern {int((species['max_over_min_modern'] > limit).sum())}")
    species["overlap"] = species["min_historical"] <= species["max_modern"]
    say(f"   species in which a modern bird reaches the lowest museum bird: {int(species['overlap'].sum())}/{n}")

    # ---- 2. h against technical covariates within species
    say("\n2. h AGAINST TECHNICAL COVARIATES, AMONG BIRDS OF THE SAME SPECIES AND PERIOD")
    rows = []
    for period in ["historical", "modern"]:
        for covariate in COVARIATES:
            rows.append({"period": period, **within_species(birds[birds["period"] == period], covariate)})
    covariates = pd.DataFrame(rows)
    say(covariates.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    # the museum covariates together (species-centred, standardised): which one carries the association
    d = birds[birds["period"] == "historical"]
    gs = d.groupby("species")
    X = np.column_stack([(d[c] - gs[c].transform("mean")) / (d[c] - gs[c].transform("mean")).std() for c in COVARIATES])
    y = (d["h_paper"] / gs["h_paper"].transform("mean") - 1).to_numpy()
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    fitted = X @ beta
    say("   museum birds, the four together (percent of the species mean per standard deviation of the covariate): "
        + ", ".join(f"{c} {100 * b:+.2f}" for c, b in zip(COVARIATES, beta))
        + f"; share of the within-species variance of h explained: {1 - ((y - fitted) ** 2).sum() / (y ** 2).sum():.3f}")

    # ---- 3. museum mean against modern mean across species
    means = birds.groupby(["species", "period"])[["h_paper"] + COVARIATES].mean().unstack("period")
    means.columns = [f"{a}_{b}" for a, b in means.columns]
    means = means.reset_index()
    x, y = means["h_paper_modern"].to_numpy(), means["h_paper_historical"].to_numpy()
    fit = line(x, y)
    low, high = bootstrap(lambda i: line(x[i], y[i]), n)
    say(f"\n3. MUSEUM MEAN AGAINST MODERN MEAN OF h, ACROSS {n} SPECIES")
    say(f"   correlation {np.corrcoef(x, y)[0, 1]:.3f}")
    for k, name in enumerate(["least squares slope", "least squares intercept", "major axis slope", "major axis intercept"]):
        say(f"   {name:24s} {fit[k]:.4g}  (95% of bootstraps over species: {low[k]:.4g} to {high[k]:.4g})")
    difference = y - x
    say(f"   museum minus modern: mean {difference.mean():.4g}, sd {difference.std(ddof=1):.4g}, "
        f"range {difference.min():.4g} to {difference.max():.4g}; cv {difference.std(ddof=1) / difference.mean():.3f} "
        f"(cv of modern h across species {x.std(ddof=1) / x.mean():.3f})")
    say(f"   museum over modern:  mean {np.mean(y / x):.3f}, range {np.min(y / x):.3f} to {np.max(y / x):.3f}")
    say(f"   rank correlation of the difference with modern h: {spearman(difference, x):+.3f}; "
        f"of the percent decline with modern h: {spearman(100 * (x - y) / y, x):+.3f}")
    a = (y * x).sum() / (x * x).sum()                      # line through the origin
    say(f"   residual sd of museum h: line through the origin (slope {a:.3f}) {np.sqrt(((y - a * x) ** 2).sum() / (n - 1)):.4g}; "
        f"slope 1 plus a constant ({difference.mean():.4g}) {difference.std(ddof=1):.4g}")

    # ---- 4. Tajima's D (Table S3) and what goes with the size of the decline
    s3 = table_s3(supplement)
    means = means.merge(s3, on="species", how="left")
    say(f"\n4. TABLE S3: {len(s3)} species read, {int(means['d_D'].notna().sum())} matched to Table S1")
    means["difference_h"] = means["h_paper_historical"] - means["h_paper_modern"]
    means["percent_decline_h"] = 100 * means["difference_h"] / means["h_paper_historical"]
    # generations between the periods, from their own per-generation change of h; then the whole change of D
    means["generations"] = means["difference_h"] / (-means["d_h"] * 1e-4)
    means["change_D"] = means["d_D"] * means["generations"]
    ok = means.dropna(subset=["d_D"])
    say(f"   species whose Tajima's D rose from museum to modern: {int((ok['d_D'] > 0).sum())}/{len(ok)}")
    say(f"   generations between periods implied by their table: median {ok['generations'].median():.1f} "
        f"({ok['generations'].min():.1f} to {ok['generations'].max():.1f}); whole rise of D: median {ok['change_D'].median():.2f} "
        f"({ok['change_D'].min():.2f} to {ok['change_D'].max():.2f})")
    say("   rank correlations across species:")
    pairs = [("change_D", "percent_decline_h"), ("change_D", "difference_h"), ("d_D", "d_h"), ("d_D", "d_theta"),
             ("percent_decline_h", "insert_size_historical"), ("difference_h", "insert_size_historical"),
             ("change_D", "insert_size_historical"), ("percent_decline_h", "coverage_historical"),
             ("percent_decline_h", "mapping_quality_historical"), ("percent_decline_h", "year_historical"),
             ("percent_decline_h", "h_paper_modern")]
    for a, b in pairs:
        r = spearman(ok[a], ok[b])
        lo, hi = bootstrap(lambda i: spearman(ok[a].to_numpy()[i], ok[b].to_numpy()[i]), len(ok), 2000)
        say(f"      {a:20s} with {b:28s} {r:+.3f}  ({lo:+.3f} to {hi:+.3f})")

    # ---- 5. fragment length among modern birds
    m = birds[birds["period"] == "modern"].copy()
    gm = m.groupby("species")
    m["percent_above_others"] = 100 * (m["h_paper"] * (gm["h_paper"].transform("size") - 1)
                                       / (gm["h_paper"].transform("sum") - m["h_paper"]) - 1)
    m["insert_minus_species_mean"] = m["insert_size"] - gm["insert_size"].transform("mean")
    say("\n5. MODERN BIRDS: h OF A BIRD AGAINST THE OTHER MODERN BIRDS OF ITS SPECIES, BY FRAGMENT LENGTH")
    bins = pd.cut(m["insert_minus_species_mean"], [-250, -60, -20, -5, 5, 20, 100])
    say(m.groupby(bins, observed=True)["percent_above_others"].agg(["mean", "median", "count"]).round(2).to_string())
    short = m[m["insert_size"] < 230]
    k = int((short["percent_above_others"] > 0).sum())
    say(f"   modern birds with fragments under 230 bp: {len(short)}; above the other modern birds of their species: {k} "
        f"(sign test p = {sign_test(k, len(short)):.2g}); mean {short['percent_above_others'].mean():+.1f}%")
    both = gm["data_source"].transform("nunique") > 1
    say(f"   species whose modern birds come from both data sources: {int(m[both]['species'].nunique())}; "
        + "; ".join(f"within-species correlation of h with fragment length among the birds of '{src}': "
                    f"{within_species(d[d.groupby('species')['h_paper'].transform('size') > 1], 'insert_size')['r_within_species']:+.3f}"
                    for src, d in m.groupby("data_source")))

    # ---- 6. effective population size needed for the reported loss
    means["Ne_needed"] = 1 / (2 * (1 - (means["h_paper_modern"] / means["h_paper_historical"]) ** (1 / means["generations"])))
    ne = means["Ne_needed"]
    say(f"\n6. EFFECTIVE POPULATION SIZE NEEDED FOR THE REPORTED LOSS OF h BY DRIFT")
    say(f"   median {ne.median():.1f}, range {ne.min():.1f} to {ne.max():.1f}; species needing fewer than 25: {int((ne < 25).sum())}/{n}")
    say("   " + means.sort_values("Ne_needed").head(5)[["species", "percent_decline_h", "generations", "Ne_needed"]].round(1).to_string(index=False).replace("\n", "\n   "))

    species.merge(means, on="species").to_csv(prefix + "_species.tsv", sep="\t", index=False, float_format="%.6g")
    covariates.to_csv(prefix + "_covariates.tsv", sep="\t", index=False, float_format="%.6g")
    out.close()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
