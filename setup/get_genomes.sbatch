#!/bin/bash
# The authors' assembly of each species of $HMH_CODES (Science Data Bank, doi 10.57760/sciencedb.17191):
# downloaded, md5 checked, unzipped, its unplaced contigs packed (pack_genome.py) and indexed, as
# genomes/<code>/genome.fasta. The assembly as downloaded is kept as assembly.fasta. Submitted by start_species.sh.
#SBATCH --job-name=hmh-genomes
#SBATCH --partition=acompile
#SBATCH --qos=compile
#SBATCH --time=06:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=7G
source ~/.bashrc; conda activate $HMH_CONDA_ENV
RUNS=$HMH_SETUP/lookup/gaoligong_runs.tsv
mkdir -p $HMH_ROOT/genomes
for code in $HMH_CODES; do
    cd $HMH_ROOT/genomes || exit 1
    read bird id md5 < <(awk -F'\t' -v c=$code 'NR > 1 && $1 == c {print $17, $18, $19; exit}' $RUNS)
    [ -n "$id" ] || { echo "$code: no assembly in the deposit"; continue; }
    mkdir -p $code; cd $code
    if [ ! -s genome.fasta.fai ]; then
        if [ ! -s assembly.fasta ]; then
            for try in 1 2 3; do
                curl -s -L --retry 5 -C - -o $bird.zip "https://download.scidb.cn/download?fileId=$id"
                [ "$(md5sum $bird.zip | cut -d' ' -f1)" = "$md5" ] && break
                echo "$code: md5 of $bird.zip differs, downloading again"; rm -f $bird.zip
            done
            [ -s $bird.zip ] || { echo "$code: download FAILED"; continue; }
            unzip -o -q $bird.zip -d unzipped
            fa=$(find unzipped -type f \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' -o -name '*.fa.gz' -o -name '*.fasta.gz' \) | head -n 1)
            [ -n "$fa" ] || { echo "$code: no fasta in the zip"; continue; }
            case $fa in *.gz) gunzip -c "$fa" > assembly.fasta;; *) mv "$fa" assembly.fasta;; esac
            rm -rf unzipped
        fi
        python $HMH_SETUP/pack_genome.py assembly.fasta genome.fasta.tmp unplaced_contigs.tsv && mv genome.fasta.tmp genome.fasta && samtools faidx genome.fasta
    fi
    [ -s genome.fasta.fai ] || { echo "$code: genome FAILED"; continue; }
    echo "$code: $(wc -l < genome.fasta.fai) sequences, $(awk '{s += $2} END {print s}' genome.fasta.fai) bp; autosomes: $(grep -cE '^Pseudochr[0-9]+A?	' genome.fasta.fai); Z/W: $(grep -E '^Pseudochr[ZW]	' genome.fasta.fai | cut -f1 | tr '\n' ' ')"
done
