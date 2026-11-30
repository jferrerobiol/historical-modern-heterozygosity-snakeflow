#!/bin/bash
# Joint spectrum of two birds (3 x 3, in blocks of 20 million sites) from the per-bird site allele frequency
# likelihoods of the step with errors and damage modelled. One task a pair (pairwise/pairs.txt).
#
# Run in the workflow folder of the species once its ladder is finished, with this file and pairs.txt in a
# folder pairwise/ there:  mkdir -p pairwise/logs pairwise/sfs; sbatch --account=<allocation> pairwise/pairs.sbatch
# The per-bird likelihoods are temporary files of the workflow; they are made again by asking Snakemake for
# results/ladder/full/as_published/error_model/<bird>.saf.idx of every bird.
# REALSFS is realSFS 0.940, the one of the environment workflow/envs/ladder_angsd.yaml (the name of its folder
# is the one Snakemake gave it on our cluster; set it to yours).
#SBATCH --job-name=TRSU_pairs
#SBATCH -p acpu
#SBATCH --qos=cpu-normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=14G
#SBATCH -t 06:00:00
#SBATCH --array=1-45
#SBATCH --output=pairwise/logs/pair.%A_%a.out
#SBATCH --error=pairwise/logs/pair.%A_%a.err
set -euo pipefail
REALSFS="/projects/$USER/soft/snakemake-conda-envs/c084802478b9faa4afb41612cdea2535_/bin/realSFS"
D=results/ladder/full/as_published/error_model
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" pairwise/pairs.txt); a=${line% *}; b=${line#* }
"$REALSFS" "$D/$a.saf.idx" "$D/$b.saf.idx" -P 4 -nSites 20000000 -tole 1e-6 -maxIter 100 \
  > "pairwise/sfs/${a}__${b}.blocks.sfs.tmp" 2> "pairwise/logs/${a}__${b}.log"
mv "pairwise/sfs/${a}__${b}.blocks.sfs.tmp" "pairwise/sfs/${a}__${b}.blocks.sfs"
