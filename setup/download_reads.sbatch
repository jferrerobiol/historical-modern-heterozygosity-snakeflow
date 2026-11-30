#!/bin/bash
# Raw reads of the birds listed in $HMH_READ_LIST (folder in the archive, file name), from the Genome Sequence
# Archive (FTP), into reads/. The jobs of the array share the files; each downloads two files at a time, each
# file in four pieces. A file is kept only when its md5 is the one of the archive's md5sum.txt; a file that is
# already there and checked is skipped, a partial one is continued. Submitted by start_species.sh, and again
# by the launcher when a job runs out of time with files left.
#SBATCH --job-name=hmh-reads
#SBATCH --partition=acompile
#SBATCH --qos=compile
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
source ~/.bashrc; conda activate $HMH_CONDA_ENV
ROOT=$HMH_ROOT
FTP=ftp://download.big.ac.cn
mkdir -p $ROOT/reads $ROOT/setup/logs; cd $ROOT/reads || exit 1
# md5 of every file of the two projects, as the archive gives them
for project in gsa5/CRA032748 gsa6/CRA020079; do
    list=$ROOT/setup/md5_$(basename $project).txt
    [ -s $list ] || { curl -s "$FTP/$project/md5sum.txt" -o $list.$SLURM_ARRAY_TASK_ID && mv $list.$SLURM_ARRAY_TASK_ID $list; }
done

get_one() {
    folder=$1; file=$2                       # gsa5/CRA032748/16/CRR2269091  CRR2269091_r1.fq.gz
    cra=$(echo $folder | cut -d/ -f2)
    want=$(grep -i "/${file}\$" $ROOT/setup/md5_${cra}.txt | cut -f1 | tr 'A-Z' 'a-z')
    [ -n "$want" ] || { echo "$file: no md5 in the archive list"; return 1; }
    if [ -s $file ] && [ -s $file.md5ok ]; then echo "$file: already here"; return 0; fi
    for try in 1 2 3 4 5; do
        lftp -c "set net:timeout 30; set net:max-retries 10; set net:reconnect-interval-base 10; pget -c -n 4 $FTP/$folder/$file -o $file.part" > /dev/null 2>> $ROOT/setup/logs/lftp_$file.err
        if [ -s $file.part ] && [ ! -e $file.part.lftp-pget-status ]; then
            have=$(md5sum $file.part | cut -d' ' -f1)
            if [ "$have" = "$want" ]; then mv $file.part $file; echo $have > $file.md5ok; echo "$file: done, md5 checked"; return 0; fi
            echo "$file: md5 differs ($have, expected $want), downloading again"; rm -f $file.part
        fi
        sleep 30
    done
    echo "$file: FAILED"; return 1
}
export -f get_one; export ROOT FTP

# the files of this job of the array (every n-th of the list), two at a time
awk -v k=$SLURM_ARRAY_TASK_ID -v n=$SLURM_ARRAY_TASK_COUNT 'NR % n == k' $HMH_READ_LIST | xargs -P 2 -n 2 bash -c 'get_one "$0" "$1"'
echo "job $SLURM_ARRAY_TASK_ID finished: $(date)"
