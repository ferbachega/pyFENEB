#!/bin/bash
# Job array template for make_campaign.py --slurm. One task = one FENEB run (one line of the commands file).
# Edit partition, account, time and the environment below; cpus = number of images of the largest run.
#SBATCH --job-name=feneb_conv2026
#SBATCH --array=0-__N__
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=29
#SBATCH --time=48:00:00
#SBATCH --output=logs/%A_%a.log
##SBATCH --partition=...
##SBATCH --account=...
set -euo pipefail
# pDynamo3 with pyFENEB installed (or pip-installed pyFENEB); see README.md
# source /path/to/pDynamo3/installation/shellScripts/environment_bash.com
export OMP_NUM_THREADS=1
line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" __COMMANDS__)
echo "$line"
bash -c "$line --processes ${SLURM_CPUS_PER_TASK}"
