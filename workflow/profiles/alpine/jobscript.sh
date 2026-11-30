#!/bin/sh
# properties = {properties}
#
# What every job runs. Each job is itself a Snakemake process, and by default it keeps in the run folder
# (.snakemake/incomplete and .snakemake/metadata) the same bookkeeping as the controlling job: a marker for
# every output that is being written, and a record of how every file was made. With hundreds of jobs on
# many nodes creating and removing files in that one directory, the shared disk (GPFS) serves them one at a
# time: in another project (300 jobs at once) jobs that had finished their work in ten minutes waited up to three hours
# to remove their markers.
#
# So the word "persistence" is taken out of the job's --shared-fs-usage list: the job then keeps its
# bookkeeping in a temporary folder of its node, and only the controlling job, from a single node, touches
# the shared one. Nothing is lost: the controlling job writes the markers when it submits a job, and removes
# them and writes the records when the job has ended.
eval "$(sed -E 's/(--shared-fs-usage ([a-z][a-z-]* )*)persistence ?/\1/' <<'SNAKEMAKE_JOB_COMMAND'
{exec_job}
SNAKEMAKE_JOB_COMMAND
)"
