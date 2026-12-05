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
# corticothalamic model). It loads the modules, activates the venv made by
# g100_setup.sh, sets the MPI launcher and then runs run_ctx_nrn.sh, so all the
# model variables (SCALE, TSTOP, SPINDLE, HET_SEED, EXTRA_ARGS, TAG, ...) work
# exactly as on MN5 (see MN5_NEURON.md).
#
# 100 ranks as on MN5 (G100 nodes have 48 cores, so 3 nodes), so that results
# can be compared with the MN5 runs of the same seed. --mem is per node.
# Override any #SBATCH line on the sbatch command line (-A, -p, --time, ...).
#
# One-time setup first:  bash g100_setup.sh   (on a login node)
# NEST is NOT used here; run.sh is the old NEST thalamus-only path.

set -euo pipefail
WORKDIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$WORKDIR"

PY_MODULE="${PY_MODULE:-python}"
MPI_MODULE="${MPI_MODULE:-intel-oneapi-mpi}"
VENV="${VENV:-${WORK:-$HOME}/audcc-nrn}"

set +u                          # module functions may use unset variables
module load "$PY_MODULE"
module load "$MPI_MODULE"
set -u
[ -x "$VENV/bin/python" ] || { echo "ERROR: no venv at $VENV -- run 'bash g100_setup.sh' on a login node first"; exit 1; }
# shellcheck disable=SC1091
set +u
source "$VENV/bin/activate"
set -u

export PY="$VENV/bin/python"
# Intel MPI's mpirun is Slurm-aware (it takes the hosts and ranks from the
# allocation). LAUNCH="srun" also works if the MPI module supports it; the
# rank check in run_ctx_nrn.sh aborts if NEURON does not see all ranks.
export LAUNCH="${LAUNCH:-mpirun -n ${SLURM_NTASKS}}"

echo "host   : $(hostname)  nodes=${SLURM_JOB_NUM_NODES:-?}  ntasks=${SLURM_NTASKS:-?}"
echo "modules: $PY_MODULE $MPI_MODULE   venv: $VENV"
exec bash ./run_ctx_nrn.sh
