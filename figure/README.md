# Figure 1

![Fig. 1](Fig1.png)

**Fig. 1. The reported loss of genomic diversity arises from DNA damage and bioinformatic processing artifacts.**
(**A** to **C**) Reanalysis of six species from the data of Liu et al. 2026
([doi 10.1126/science.aef3063](https://doi.org/10.1126/science.aef3063)) in three cumulative steps: (i) the
reproduced published pipeline; (ii) the same pipeline with overlapping read pairs clipped; and (iii) with overlaps
clipped and sequencing errors and post-mortem damage modeled using ATLAS in place of mapDamage rescaling.
(**A**) Heterozygosity of each individual (thin dashed lines) and the mean of each time period (thick lines) for
historical (gold) and modern (navy blue) samples of the six species. The percentages are the difference from
historical to modern at the first and last steps. (**B**) Tajima's *D* of the historical and modern samples of each
species. (**C**) Temporal F<sub>ST</sub> between the historical and modern samples with ANGSD's default estimator
(filled symbols; estimator reported by Liu et al.) and with Hudson's estimator (open symbols); the y axis is broken,
and both parts are drawn to the same scale. Dashed lines mark the F<sub>ST</sub> that the default estimator returns
between two sampled populations with no differentiation: ~0.067 for species with four historical and four modern
individuals, and ~0.053 for species with five and five. (**D** and **E**) The 62 species analyzed by Liu et al.,
from the original table S1. (**D**) Historical against modern mean heterozygosity of each species as reported in
Liu et al., with the line of no change (solid) and the line that best fits the 62 species (dashed). Arrows lead
from the published values of the reanalyzed species to their values with errors and damage modeled.
(**E**) Heterozygosity of each bird is normalized by subtracting the mean of the birds of its species and time
period, for the 294 historical and the 294 modern birds.

Files: [Fig1.png](Fig1.png) and [Fig1.pdf](Fig1.pdf), drawn by
[`analysis/response/R_scripts/fig1_reanalysis_and_published_tables.R`](../analysis/response/R_scripts/fig1_reanalysis_and_published_tables.R)
from the tables in [`analysis/`](../analysis).
