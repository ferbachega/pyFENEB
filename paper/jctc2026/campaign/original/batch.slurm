#!/bin/bash -l
#SBATCH --job-name=eh_FENEB_campaign
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=__CORES__
#SBATCH --output=__LOG__
#SBATCH --partition=__PARTITION__
#SBATCH --account=__ACCOUNT__
#SBATCH --time=__HOURS__:00:00
#SBATCH --mem=__MEM__G
set -o pipefail
module load python/3.10.13/gcc.8.5.0
source ~/programs/pDynamo3/installation/shellScripts/environment_bash.com
module load openmpi/4.1.8/gcc.8.5.0/noncuda
export PDYNAMO3_ORCACOMMAND=${PROGRAMS}/orca/orca
export PDYNAMO3_XTBCOMMAND=${PROGRAMS}/xtb-6.7.1/bin/xtb
export PDYNAMO3_HOME=${WORK}/pdynamo3
export PDYNAMO3_PARAMETERS=$PDYNAMO3_HOME/parameters
export PDYNAMO3_STYLE=$PDYNAMO3_PARAMETERS/ccsStyleSheets/defaultStyle.css
export PYTHONPATH=$PDYNAMO3_HOME${PYTHONPATH:+:$PYTHONPATH}
export PYTHONPATH=${WORK}/easyhybrid/src:${WORK}/easyhybrid/src/dyffdock${PYTHONPATH:+:$PYTHONPATH}
export PYTHONPATH=${WORK}/eh_src_xtbfix:${WORK}/feneb_keepspacing:$PYTHONPATH
export OMP_NUM_THREADS=1
cd ${WORK}/campaign
python3 -u scheduler.py __CORES__ __PHASES__
