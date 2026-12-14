
workflow="arbitrary_grid"
samplesheet="./assets/samplesheet_4_BB.csv"
# samplesheet="../samplesheet_5_BB_post_celldive.csv"
# samplesheet="../samplesheet_32_post_celldive.csv"
workdir="/flashscratch/domans/work-histology"
outdir="../STQ-results-4-BB"
binddir="/projects/"

#----------------------------------------------------------------------------------------------------

# ./check.sh

SLURM_SUBMIT_DIR=`pwd`

sbatch \
submit.sb $workflow "$samplesheet" "$workdir" "$outdir" "$binddir"
