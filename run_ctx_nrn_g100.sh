#!/bin/bash -l
#SBATCH --job-name=audcc_ctx_g100
#SBATCH --output=slurmout_ctx_%j.txt
#SBATCH --error=slurmerr_ctx_%j.txt
#SBATCH --nodes=3
#SBATCH --ntasks=100
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=01:00:00
#SBATCH --partition=g100_usr_prod
#SBATCH --account=EIRI_E_LSNMIF
#
# CINECA Galileo100 (G100) wrapper for run_ctx_nrn.sh (the NEURON
# corticothalamic model). It loads the modules listed in g100_env.sh, sets the MPI launcher and then runs run_ctx_nrn.sh, so all the
# model variables (SCALE, TSTOP, SPINDLE, HET_SEED, EXTRA_ARGS, TAG, ...) work
# exactly as on MN5 (see MN5_NEURON.md).
#
# 100 ranks as on MN5 (G100 nodes have 48 cores, so 3 nodes), so that results
# can be compared with the MN5 runs of the same seed. --mem is per node.
# Override any #SBATCH line on the sbatch command line (-A, -p, --time, ...).
#
# One-time setup first:  bash g100_setup.sh  (login node; venv from wheels_g100/)
# NEST is NOT used here; run.sh is the old NEST thalamus-only path.

set -euo pipefail
WORKDIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$WORKDIR"

# modules (and an optional venv) from g100_env.sh -- edit that file once on G100
set +u                          # module functions may use unset variables
# shellcheck disable=SC1091
source ./g100_env.sh
g100_modules
if [ -n "$G100_VENV" ]; then
    # shellcheck disable=SC1091
    source "$G100_VENV/bin/activate"
fi
set -u

export PY="$(command -v python3)"
# Intel MPI's mpirun is Slurm-aware (it takes the hosts and ranks from the
# allocation). LAUNCH="srun" also works if the MPI module supports it; the
# rank check in run_ctx_nrn.sh aborts if NEURON does not see all ranks.
export LAUNCH="${LAUNCH:-mpirun -n ${SLURM_NTASKS}}"

echo "host   : $(hostname)  nodes=${SLURM_JOB_NUM_NODES:-?}  ntasks=${SLURM_NTASKS:-?}"
echo "modules:"; module list 2>&1 || true
exec bash ./run_ctx_nrn.sh
