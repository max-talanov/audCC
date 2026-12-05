# Galileo100 environment for the NEURON model, sourced by g100_setup.sh and
# run_ctx_nrn_g100.sh. EDIT THIS FILE ONCE on G100 with the module names that
# exist there (nothing below is verified). Find them on a login node with:
#     modmap -m neuron
#     modmap -m cineca-hpyc        (Python with numpy, scipy, matplotlib, mpi4py)
#     modmap -m intel-oneapi-mpi   (or: modmap -m openmpi)
# Some modules live in a profile: modmap prints it; load it first, e.g.
#     module load profile/lifesc
# On G100, cineca-hpyc must be loaded with "autoload" (CINECA docs).

g100_modules() {
    module load autoload cineca-hpyc          # <- add /<version> as modmap shows
    # module load profile/<profile-of-neuron> # <- if modmap lists NEURON under a profile
    module load autoload neuron               # <- NEURON module name/version
    # module load intel-oneapi-mpi            # <- only if the NEURON module does not load an MPI itself
}

# Optional: a venv on top of the modules (plan B in G100_NEURON.md, offline wheels).
# Leave empty to use the modules only.
G100_VENV=""
