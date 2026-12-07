#!/bin/bash -l
# One-time setup of the NEURON model on CINECA Galileo100. Run on a LOGIN node
# from the directory that holds the files (rsync'd from the Mac):
#     bash g100_setup.sh
# Needs no internet: it loads the modules in g100_env.sh, creates the venv with
# NEURON from the offline wheels in wheels_g100/ (first run only), checks numpy and NEURON, compiles the NMODL mechanisms into
# neuron/x86_64 and checks that NEURON sees 2 MPI ranks.
# NEST is NOT needed: the current model is the NEURON one.
set -eo pipefail

[ -f neuron/ctx_thalamus_mpi.py ] || { echo "ERROR: run from the audCC directory"; exit 1; }
# shellcheck disable=SC1091
source ./g100_env.sh
g100_modules
if [ -n "$G100_VENV" ]; then
    if [ ! -x "$G100_VENV/bin/python3" ]; then
        # offline install: NEURON wheels rsync'd from the Mac into wheels_g100/
        [ -d wheels_g100 ] || { echo "ERROR: wheels_g100/ missing -- rsync it from the Mac (G100_NEURON.md step 1)"; exit 1; }
        echo "creating venv $G100_VENV (python $(python3 --version 2>&1))"
        python3 -m venv "$G100_VENV"
        "$G100_VENV/bin/python3" -m pip install --no-index --find-links wheels_g100 neuron \
            || { echo "ERROR: no NEURON wheel for this Python in wheels_g100/ (see G100_NEURON.md)"; rm -rf "$G100_VENV"; exit 1; }
    fi
    # shellcheck disable=SC1091
    source "$G100_VENV/bin/activate"
fi
echo "mpirun : $(command -v mpirun || echo none)"
module list 2>&1 | tail -n +1

echo "python : $(command -v python3) ($(python3 --version 2>&1))"
python3 -c "import numpy; print('numpy  :', numpy.__version__)" \
    || { echo "ERROR: no numpy -- fix the cineca-hpyc line in g100_env.sh"; exit 1; }
python3 -c "import neuron; print('neuron :', neuron.__version__)" \
    || { echo "ERROR: python3 cannot import neuron -- see G100_NEURON.md (wheels_g100/, plan C)"; exit 1; }
command -v nrnivmodl >/dev/null || { echo "ERROR: nrnivmodl not on PATH"; exit 1; }
echo "c++    : $(command -v g++ || echo none) ($(g++ -dumpversion 2>/dev/null))"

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
