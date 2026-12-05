#!/bin/bash -l
# One-time setup of the NEURON model on CINECA Galileo100 (G100). Run it on a
# LOGIN node from the repo root:   bash g100_setup.sh
#
# What it does: loads a Python and an MPI module, makes a venv with NEURON
# (pip wheel) + numpy/scipy/matplotlib in $WORK, compiles the NMODL mechanisms
# into neuron/x86_64 and checks that NEURON can see several MPI ranks.
#
# The module names are not verified on G100 (the CINECA docs give the commands,
# not the versions). Check them first and pass them in if the defaults fail:
#     modmap -m python            (Python versions; NEURON 9 needs 3.9-3.13)
#     modmap -m intel-oneapi-mpi  (or: modmap -m openmpi)
#     PY_MODULE=python/3.11.6 MPI_MODULE=intel-oneapi-mpi/2021.10.0 bash g100_setup.sh
# NEST is NOT needed: the current model is the NEURON one (run_ctx_nrn.sh).
set -euo pipefail

PY_MODULE="${PY_MODULE:-python}"
MPI_MODULE="${MPI_MODULE:-intel-oneapi-mpi}"
VENV="${VENV:-${WORK:-$HOME}/audcc-nrn}"

[ -f neuron/ctx_thalamus_mpi.py ] || { echo "ERROR: run from the repo root"; exit 1; }

set +u                          # module functions may use unset variables
module load "$PY_MODULE"
module load "$MPI_MODULE"
set -u
echo "python: $(command -v python3) ($(python3 --version))"
echo "mpi   : $(command -v mpirun || echo none)"

if [ ! -x "$VENV/bin/python" ]; then
    python3 -m venv "$VENV"
fi
# shellcheck disable=SC1091
set +u
source "$VENV/bin/activate"
set -u
pip install --upgrade pip
pip install "neuron>=9" "numpy>=2" scipy matplotlib pyyaml

python -c "import neuron, numpy; print('neuron', neuron.__version__, 'numpy', numpy.__version__)"

cd neuron
rm -rf x86_64
nrnivmodl mod
ls mod/*.mod | sort > x86_64/.mod_manifest
cd ..

echo "== MPI check (2 ranks, must print 2) =="
mpirun -n 2 python -c "from neuron import h; h.nrnmpi_init(); pc=h.ParallelContext(); print(int(pc.nhost())) if pc.id()==0 else None" \
    || echo "WARNING: mpirun test failed on the login node; the job's own check will tell (run_ctx_nrn.sh aborts if the ranks are not seen)"

cat <<EOF

Setup done. Submit with run_ctx_nrn_g100.sh; it uses
  PY_MODULE=$PY_MODULE MPI_MODULE=$MPI_MODULE VENV=$VENV
(pass the same values with --export if you changed them).
EOF
