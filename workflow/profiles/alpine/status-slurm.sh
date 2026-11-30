#!/usr/bin/env bash
# Status of one Slurm job for Snakemake: prints success, running or failed.
#
# The scheduler itself is asked first (scontrol): it answers at once and knows the jobs that are waiting,
# running or ended in the last minutes. The accounting database (sacct) can be slow or behind when the
# cluster is busy, so it is asked only for a job the scheduler has already forgotten. When neither knows
# the job, "running" is printed, so that Snakemake asks again later instead of stopping the whole run.

jobid="${1%%;*}"      # sbatch --parsable prints "ID;cluster" on some systems

if [[ ! "$jobid" =~ ^[0-9]+$ ]]
then
  echo "status-slurm.sh: '$jobid' is not a job ID (sbatch needs --parsable)" >&2
  exit 1
fi

state=$(scontrol show job "$jobid" 2>/dev/null | sed -n 's/.*JobState=\([A-Z_]*\).*/\1/p' | head -n 1)

if [[ -z $state ]]
then
  for i in {1..10}
  do
    state=$(sacct -j "$jobid" -X --format State --noheader 2>/dev/null | head -n 1 | awk '{print $1}')
    [[ -n $state ]] && break
    sleep 3
  done
fi

if [[ -z $state ]]
then
  echo "status-slurm.sh: neither scontrol nor sacct knows job $jobid yet; asking again later" >&2
  echo running
elif [[ $state =~ ^COMPLETED ]]
then
  echo success
elif [[ $state =~ ^(RUNNING|PENDING|COMPLETING|CONFIGURING|SUSPENDED|REQUEUED|RESIZING|STAGE_OUT|SIGNALING) ]]
then
  echo running
else
  echo failed
fi
