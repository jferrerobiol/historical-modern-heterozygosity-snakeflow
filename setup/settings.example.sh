# Copy to setup/settings.sh (not kept in git) and edit. Read by the scripts of setup/ and by run_pipeline.sbatch.

# allocation the jobs are charged to
export SBATCH_ACCOUNT=your_allocation
# folder of the analysis: reads/, genomes/, setup/ (lists and logs) and one folder a species
export HMH_ROOT=/scratch/alpine/$USER/Gaoligong_reanalysis
# conda environment with Snakemake (setup/environment.yaml)
export HMH_CONDA_ENV=hmh
# where the workflow builds the environments of its rules: once, shared by every species (not on scratch,
# which is purged)
export HMH_CONDA_ENVS=/projects/$USER/soft/snakemake-conda-envs
# time limit of the controlling job of a species. A job does not start if a maintenance of the cluster falls
# within its limit, so keep it under the days left before the next one (a species takes about two days)
export HMH_CONTROLLER_TIME=4-00:00:00
