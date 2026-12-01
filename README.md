# historical-modern-heterozygosity-snakeflow

Snakemake workflow and scripts of our reanalysis of Liu et al. 2026 (Science 394:525,
[doi 10.1126/science.aef3063](https://doi.org/10.1126/science.aef3063)): genomic diversity of historical
and modern samples of songbirds of the Gaoligong Mountains.

For one species, the workflow goes from the public reads to the heterozygosity of every bird and to
Watterson's theta, Tajima's *D* and F<sub>ST</sub> of the two periods, in three steps that build on each other:

1. **published pipeline** (`snakemake replication`): the original commands, options and program versions
2. **+ overlaps clipped** (`snakemake ladder`): overlapping read pairs clipped with bamUtil
3. **+ errors & damage modeled** (`snakemake ladder`): sequencing errors and post-mortem damage of each bird
   estimated with ATLAS on ultraconserved elements, in place of the mapDamage rescaling

## Running a species (SLURM cluster with conda; written for CURC Alpine)

    conda env create -f setup/environment.yaml        # Snakemake 8.24
    cp setup/settings.example.sh setup/settings.sh    # then edit it: allocation and folders
    bash setup/start_species.sh CHHY ENSC             # species codes: setup/lookup/assemblies.tsv

`start_species.sh` downloads the genome and the reads of each species, writes its config and runs the three
steps. Results, in the folder of the species: `results/replication/replication.txt` and
`results/ladder/ladder.txt`, `periods.txt` and `fst.txt`, with the tables next to them.
Settings are in `config/config.yaml` and the rules in `workflow/rules/`.

## Figure

The figure and its legend are in [`figure/`](figure/).
`analysis/` holds the tables of the six species we ran and the scripts of the figure. Table S1 of Liu et al.
is not kept here; make it from the supplement of the paper, then draw the figure:

    python analysis/00_parse_tableS1.py science.aef3063_sm.pdf analysis/Liu2026_tableS1.tsv
    Rscript analysis/response/R_scripts/fig1_reanalysis_and_published_tables.R

Licence: MIT.
