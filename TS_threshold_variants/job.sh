#!/bin/bash
#SBATCH --job-name=krico_variants
#SBATCH --qos=nf
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=logs/variants_%j.out

# ============================================================================
# Threshold variants, aggregation: batch job for the ECMWF HPC
# ============================================================================
#
# Runs aggregate.py with one process per core of the job. Submit from this
# folder, with KRICO_POST set to the clone of krico-post-production:
#
#   mkdir -p logs
#   sbatch job.sh
#
# The cohort files are read from $KRICO_POST/recruitment/data_v3.0_glorys12.
# To read them from another folder, name it after the script:
#
#   sbatch job.sh /path/to/data_v3.0_glorys12
#
# The folder is given as a plain word because the sbatch of ECMWF refuses
# script arguments that start with a dash. The #SBATCH lines above are
# those of the Atos HPCF of ECMWF. The log is logs/variants_<job>.out: read
# it with  grep -v ECMWF-INFO.
# ============================================================================

set -euo pipefail

module load python3

if [[ -z "${KRICO_POST:-}" || ! -d "${KRICO_POST}/recruitment/krico_recruitment" ]]; then
    echo "ERROR: KRICO_POST is not set to a clone of krico-post-production." >&2
    exit 1
fi

cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
export PYTHONUNBUFFERED=1

if [[ $# -gt 0 ]]; then
    python3 aggregate.py --jobs "${SLURM_CPUS_PER_TASK:-1}" --data "$1"
else
    python3 aggregate.py --jobs "${SLURM_CPUS_PER_TASK:-1}"
fi
