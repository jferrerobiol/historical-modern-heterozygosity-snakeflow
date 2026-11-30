#!/bin/bash
# Everything for one or more species of Liu et al. 2026, from nothing to the tables: the genome, the reads, the
# setup and the workflow (targets replication and ladder). Run on a login node; it only writes a list and
# submits three kinds of jobs (genomes, read downloads, and a launcher that starts each species when its
# files are there).
#
# Use:  bash setup/start_species.sh FIST EUTH        codes: first column of setup/lookup/assemblies.tsv
set -euo pipefail
[ $# -gt 0 ] || { echo "give one or more species codes (setup/lookup/assemblies.tsv)"; exit 1; }
HERE=$(cd $(dirname $0) && pwd)
[ -f $HERE/settings.sh ] || { echo "copy setup/settings.example.sh to setup/settings.sh and edit it first"; exit 1; }
source $HERE/settings.sh
export HMH_SETUP=$HERE HMH_CODES="$*"
RUNS=$HERE/lookup/gaoligong_runs.tsv
for code in $HMH_CODES; do
    grep -q "^$code	" $HERE/lookup/assemblies.tsv || { echo "$code: not a code of setup/lookup/assemblies.tsv"; exit 1; }
    grep -q "^$code	" $RUNS || { echo "$code: its reference genome is not in the public deposit, it cannot be run"; exit 1; }
done
mkdir -p $HMH_ROOT/reads $HMH_ROOT/genomes $HMH_ROOT/setup/logs
export HMH_READ_LIST=$HMH_ROOT/setup/read_files_$(echo $HMH_CODES | tr ' ' '_').tsv
for code in $HMH_CODES; do
    awk -F'\t' -v OFS='\t' -v c=$code 'NR > 1 && $1 == c {print $6, $5 "_r1.fq.gz"; print $6, $5 "_r2.fq.gz"}' $RUNS
done > $HMH_READ_LIST
echo "$(wc -l < $HMH_READ_LIST) read files to get, about $(($(wc -l < $HMH_READ_LIST) / 2 * 17)) GB"
LOGS=$HMH_ROOT/setup/logs
echo "genomes:   job $(sbatch --parsable --output=$LOGS/get_genomes.%j.out $HERE/get_genomes.sbatch)"
echo "reads:     jobs $(sbatch --parsable --array=0-1 --output=$LOGS/download_reads.%A_%a.out $HERE/download_reads.sbatch)"
echo "launcher:  job $(sbatch --parsable --output=$LOGS/launcher.%j.out $HERE/launcher.sbatch)"
echo "follow with:  squeue -u \$USER   and   tail $LOGS/launcher.*.out"
