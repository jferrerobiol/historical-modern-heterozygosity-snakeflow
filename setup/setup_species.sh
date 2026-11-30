#!/bin/bash
# One species made ready for the workflow: its own clone of this repository, the genome, the units file, the
# samples table and the config. Light work only (links, the first read name of each fastq, small tables).
# Called by the launcher when the reads and the genome of the species are there.
#
# Use:  bash setup_species.sh CHHY
set -euo pipefail
CODE=$1
HERE=$(cd $(dirname $0) && pwd); source $HERE/settings.sh
SRC=$(dirname $HERE)                                         # this repository
RUNS=$HERE/lookup/gaoligong_runs.tsv
READS=$HMH_ROOT/reads
FLOW=$HMH_ROOT/$CODE/$(basename $SRC)

grep -q "^$CODE	" $RUNS || { echo "no species $CODE in $RUNS"; exit 1; }
GENOME=$HMH_ROOT/genomes/$CODE/genome.fasta
[ -s $GENOME.fai ] || { echo "the genome of $CODE is not there yet ($GENOME)"; exit 1; }

# 1. the workflow: a clone of this repository, updated when it has moved on
mkdir -p $HMH_ROOT/$CODE
if [ -d $FLOW/.git ]; then git -C $FLOW pull -q --ff-only; else git clone -q $SRC $FLOW; fi
cp $HERE/settings.sh $FLOW/setup/settings.sh
echo "workflow at commit $(git -C $FLOW log --oneline -1)"

# 2. the genome (links: the bwa-mem2 index is written next to them, in resources/ of the clone)
ln -sf $GENOME $FLOW/resources/genome.fasta
ln -sf $GENOME.fai $FLOW/resources/genome.fasta.fai

# 3. units file and samples table
UNITS=$FLOW/config/$CODE.units.tsv; SAMPLES=$FLOW/config/$CODE.samples.tsv
printf 'sample\tunit\tlibrary\tflowcell\tplatform\tlane\tsample_id\tbarcode\tfq1\tfq2\tkb1\tkb2\n' > $UNITS
printf 'sample\tpopulation\tlatitude\tlongitude\tperiod\tyear\th_paper\tcoverage_paper\tinsert_size_paper\tdownsampled_in_paper\n' > $SAMPLES
awk -F'\t' -v c=$CODE 'NR > 1 && $1 == c {print $3, $4, $5, $7, $8, $9, $11, $12, $13, $16}' $RUNS | \
while read period voucher run year lat lon cov ins h down; do
    f1=$READS/${run}_r1.fq.gz; f2=$READS/${run}_r2.fq.gz
    for f in $f1 $f2; do [ -s $f ] || { echo "missing: $f"; exit 1; }; done
    [ -s $f1.md5ok ] && [ -s $f2.md5ok ] || { echo "not checked yet: $run"; exit 1; }
    # DNBSEQ read names: @<flowcell, 10 characters>L<lane>C<column>R<row><number>/1
    name=$(zcat $f1 2>/dev/null | head -n 1 || true)
    flowcell=$(echo "$name" | sed -E 's/^@([A-Z]+[0-9]+)L[0-9]+C[0-9]+R[0-9]+.*$/\1/')
    lane=$(echo "$name" | sed -E 's/^@[A-Z]+[0-9]+L([0-9]+)C[0-9]+R[0-9]+.*$/\1/')
    case "$flowcell$lane" in *@*|"") echo "$run: read name not understood: $name"; exit 1;; esac
    kb1=$(du -k --apparent-size $f1 | cut -f1); kb2=$(du -k --apparent-size $f2 | cut -f1)
    printf '%s\t1\t%s\t%s\tDNBSEQ\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $voucher $voucher $flowcell $lane $voucher $run $f1 $f2 $kb1 $kb2 >> $UNITS
    printf '%s\t%s_%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $voucher $CODE $period $lat $lon $period $year $h $cov $ins $down >> $SAMPLES
done
[ $(wc -l < $UNITS) -eq $(awk -F'\t' -v c=$CODE 'NR > 1 && $1 == c' $RUNS | wc -l | awk '{print $1 + 1}') ] || { echo "units file incomplete"; exit 1; }

# 4. the config: the example config of the repository with the names of this species, and the sex chromosomes
#    its assembly has (the assembled bird of some species is a male: no W)
SEX=$(grep -E '^Pseudochr[ZW]	' $GENOME.fai | cut -f1 | sed 's/.*/"&"/' | paste -sd, - | sed 's/,/, /g')
sed -e "s/^species: .*/species: $CODE/" -e "s|^units: .*|units: config/$CODE.units.tsv|" -e "s|^samples: .*|samples: config/$CODE.samples.tsv|" \
    -e "s/^  sex_chromosomes: .*/  sex_chromosomes: [$SEX]/" \
    -e "s/^# This example is the config of .*/# Config of $CODE, written by setup_species.sh from config\/config.yaml./" \
    $FLOW/config/config.yaml > $FLOW/config/$CODE.config.yaml

echo "units:"; cut -f1,4,6,8,11,12 $UNITS | column -t
echo "ready: $FLOW"
