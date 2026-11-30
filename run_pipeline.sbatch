#!/bin/bash
# Controlling job: it only submits and follows the other jobs.
#SBATCH --job-name=snakemake
#SBATCH --output=snake.%j.out
#SBATCH --error=snake.%j.err
#SBATCH -t 7-00:00:00
#SBATCH -p acpu
#SBATCH --qos=cpu-long
#SBATCH --nodes=1
#SBATCH --ntasks-per-node 1
#SBATCH --mem=3G

# Submit with the allocation to charge:  sbatch --account=<allocation> run_pipeline.sbatch <targets>
# (or after `source setup/settings.sh`, which sets SBATCH_ACCOUNT). The jobs of the run use the same one.
set -x
source ~/.bashrc
[ -f setup/settings.sh ] && source setup/settings.sh
conda activate ${HMH_CONDA_ENV:-snakemake}
export SBATCH_ACCOUNT=$SLURM_JOB_ACCOUNT
# environments of the rules: built once, shared by every species (not on scratch, which is purged)
CONDA_ENVS=${HMH_CONDA_ENVS:-/projects/$USER/soft/snakemake-conda-envs}

# the config of the species written by the setup script, or else the example config
CONFIG=$(ls config/*.config.yaml 2>/dev/null | head -n 1)
CONFIG=${CONFIG:-config/config.yaml}

# targets and extra options first: anything after --configfile would be read as a config file
snakemake "$@" --profile workflow/profiles/alpine --conda-prefix "$CONDA_ENVS" --configfile "$CONFIG"
