#!/bin/bash -l
# One-time setup of the NEURON model on CINECA Galileo100. Run on a LOGIN node
# from the directory that holds the files (rsync'd from the Mac):
#     bash g100_setup.sh
# Needs no internet: it only loads modules (edit g100_env.sh first), checks that
# python3 has numpy and NEURON, compiles the NMODL mechanisms into
# neuron/x86_64 and checks that NEURON sees 2 MPI ranks.
# NEST is NOT needed: the current model is the NEURON one.
set -eo pipefail

[ -f neuron/ctx_thalamus_mpi.py ] || { echo "ERROR: run from the audCC directory"; exit 1; }
# shellcheck disable=SC1091
source ./g100_env.sh
g100_modules
if [ -n "$G100_VENV" ]; then
    # shellcheck disable=SC1091
    source "$G100_VENV/bin/activate"
fi
module list 2>&1 | tail -n +1

echo "python : $(command -v python3) ($(python3 --version 2>&1))"
python3 -c "import numpy; print('numpy  :', numpy.__version__)" \
    || { echo "ERROR: no numpy -- fix the cineca-hpyc line in g100_env.sh"; exit 1; }
python3 -c "import neuron; print('neuron :', neuron.__version__)" \
    || { echo "ERROR: python3 cannot import neuron -- fix the NEURON line in g100_env.sh (modmap -m neuron), or see plan B/C in G100_NEURON.md"; exit 1; }
command -v nrnivmodl >/dev/null || { echo "ERROR: nrnivmodl not on PATH"; exit 1; }

cd neuron
rm -rf x86_64
nrnivmodl mod
ls mod/*.mod | sort > x86_64/.mod_manifest
cd ..
echo "mechanisms compiled: neuron/x86_64/"

echo "== MPI check (2 ranks, must print 2) =="
mpirun -n 2 python3 -c "from neuron import h; h.nrnmpi_init(); pc=h.ParallelContext(); print(int(pc.nhost())) if pc.id()==0 else None" \
    || echo "WARNING: mpirun not allowed or failed on the login node; the smoke-test job checks it (run_ctx_nrn.sh aborts if the ranks are not seen)"
echo "setup done"
