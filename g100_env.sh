# Galileo100 environment for the NEURON model, sourced by g100_setup.sh and
# run_ctx_nrn_g100.sh. Module names checked with modmap on 2026-12-06/07
# (all in profile base):
#   python/3.11.7--gcc--10.2.0     NEURON 9 needs Python >= 3.9; cineca-hpyc/2023.10
#                                  is Python 3.8, so it is NOT used
#   intel-oneapi-mpi/2021.10.0     MPI (NEURON loads libmpi at run time)
#   neuron                         NOT available on G100 -> NEURON and numpy come from
#                                  the offline wheels in wheels_g100/, installed into
#                                  the venv below by g100_setup.sh (no internet).

g100_modules() {
    module load autoload python/3.11.7--gcc--10.2.0
    module load autoload intel-oneapi-mpi/2021.10.0
}

# venv with NEURON + numpy from wheels_g100/; created by g100_setup.sh if missing.
G100_VENV="$HOME/audcc-nrn"
