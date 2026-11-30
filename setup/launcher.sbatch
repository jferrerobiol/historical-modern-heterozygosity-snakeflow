#!/bin/bash
# Starts the workflow of each species of $HMH_CODES as soon as its genome and all its read files are there and
# checked, and submits the downloads again when they have stopped with files left (time limit, files the
# archive refused). It only looks, links and submits; it ends when those species have been started.
# Submitted by start_species.sh.
#SBATCH --job-name=hmh-launch
#SBATCH --partition=acpu
#SBATCH --qos=cpu-long
#SBATCH --time=3-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
source ~/.bashrc
ROOT=$HMH_ROOT
RUNS=$HMH_SETUP/lookup/gaoligong_runs.tsv
FLOW_NAME=$(basename $(dirname $HMH_SETUP))
cd $ROOT/setup || exit 1
resubmitted=0
while true; do
    left=0
    for code in $HMH_CODES; do
        [ -e $ROOT/setup/launched_$code ] && continue
        left=$((left + 1))
        [ -s $ROOT/genomes/$code/genome.fasta.fai ] || continue
        missing=$(awk -F'\t' -v c=$code 'NR > 1 && $1 == c {print $5}' $RUNS | while read run; do
                      for m in r1 r2; do [ -s $ROOT/reads/${run}_$m.fq.gz.md5ok ] || echo $run; done; done | wc -l)
        [ "$missing" -eq 0 ] || continue
        echo "$(date): $code has its genome and all its reads; setting it up"
        if bash $HMH_SETUP/setup_species.sh $code > logs/setup_$code.log 2>&1; then
            job=$(cd $ROOT/$code/$FLOW_NAME && sbatch --parsable --job-name=snakemake_$code --time=${HMH_CONTROLLER_TIME:-4-00:00:00} run_pipeline.sbatch replication ladder)
            echo "$(date): $code workflow submitted, controlling job $job"; echo $job > $ROOT/setup/launched_$code
        else
            echo "$(date): setup of $code FAILED, see logs/setup_$code.log"; echo failed > $ROOT/setup/launched_$code
        fi
    done
    [ $left -eq 0 ] && break
    # downloads stopped with files left: submit them again (at most 8 times)
    wanted=$(while read folder file; do [ -s $ROOT/reads/$file.md5ok ] || echo $file; done < $HMH_READ_LIST | wc -l)
    if [ "$wanted" -gt 0 ] && [ -z "$(squeue -h -u $USER -n hmh-reads)" ] && [ $resubmitted -lt 8 ]; then
        resubmitted=$((resubmitted + 1))
        echo "$(date): $wanted files still to get; downloads submitted again ($resubmitted): $(sbatch --parsable --array=0-1 --output=$ROOT/setup/logs/download_reads.%A_%a.out $HMH_SETUP/download_reads.sbatch)"
    fi
    sleep 600
done
echo "$(date): every species of this launcher started ($HMH_CODES)"
