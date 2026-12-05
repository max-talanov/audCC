# Galileo100 (CINECA) — NEURON MPI run

The current model is the NEURON one (`run_ctx_nrn.sh` → `neuron/ctx_thalamus_mpi.py`), the same as on MN5
(`MN5_NEURON.md`). **NEST is not used**: `run.sh` / `tc_run.py` is the old NEST thalamus-only path.

On G100 only the `base` profile is loaded at login, so the plain `python3` has no numpy and no NEURON: everything
comes from modules. There is no internet from G100 (no git, no pip from PyPI), so files go by rsync from the Mac,
and NEURON should come from a CINECA module. `g100_env.sh` holds the module lines (edit once on G100),
`g100_setup.sh` checks them and compiles the mechanisms, `run_ctx_nrn_g100.sh` is the job script.

Prepared 2026-12-05, **not yet run on G100**; the module names in `g100_env.sh` are guesses until step 2.
Login `mtalanov@login.g100.cineca.it` (2FA as usual). Below the files go to `~/audCC`; change that path everywhere
if your copy is elsewhere.

## 1. Upload (on the Mac, from the repo root)

```bash
rsync -av --relative run_ctx_nrn.sh run_ctx_nrn_g100.sh g100_setup.sh g100_env.sh G100_NEURON.md neuron/ctx_thalamus_mpi.py neuron/tc_neuron.py neuron/cortex_neuron.py neuron/brain_state.py neuron/auditory_input.py neuron/closed_loop.py neuron/mod neuron/stim mtalanov@login.g100.cineca.it:~/audCC/
```

`g100_env.sh` is overwritten by this; after you have edited it on G100 (step 2), leave it out of later uploads.

## 2. Find the modules and set up (login node, once)

```bash
ssh mtalanov@login.g100.cineca.it
```

```bash
cd ~/audCC
modmap -m neuron
modmap -m cineca-hpyc
modmap -m intel-oneapi-mpi
```

Put the names and versions that exist into the function `g100_modules` in `g100_env.sh` (for example
`module load autoload cineca-hpyc/<version>` and `module load autoload neuron/<version>`; if modmap shows NEURON in a
profile, load `profile/<name>` before it). Then:

```bash
bash g100_setup.sh
```

It must print the numpy and NEURON versions, compile `neuron/x86_64/` and end with `setup done`; the MPI check should
print `2` (if mpirun is not allowed on the login node it only warns, and the smoke test checks MPI instead).

**If there is no NEURON module (`modmap -m neuron` finds nothing):**

- Plan B, offline wheels (no internet needed on G100). On the Mac, download Linux wheels for the Python version of
  the G100 module (example for 3.11; use the version `g100_setup.sh` printed):

  ```bash
  python3 -m pip download --dest wheels_g100 --platform manylinux2014_x86_64 --python-version 3.11 --only-binary=:all: neuron
  ```

  ```bash
  rsync -av wheels_g100 mtalanov@login.g100.cineca.it:~/audCC/
  ```

  On G100 (with the cineca-hpyc module loaded, so numpy comes from it):

  ```bash
  python3 -m venv --system-site-packages $HOME/audcc-nrn
  $HOME/audcc-nrn/bin/pip install --no-index --find-links ~/audCC/wheels_g100 neuron
  ```

  then set `G100_VENV="$HOME/audcc-nrn"` in `g100_env.sh`, comment out the NEURON module line and rerun
  `bash g100_setup.sh`. If pip in a venv is not allowed either, use plan C.
- Plan C, ask CINECA (superc@cineca.it) to install it, for example: *"Could you please make the NEURON simulator
  (version 9.x, https://nrn.readthedocs.io) available on Galileo100 as a module, built with MPI and Python 3 support
  (so that `from neuron import h` works with numpy and parallel runs use ParallelContext over MPI), including
  `nrnivmodl` for compiling NMODL mechanisms? Project EIRI_E_LSNMIF."*

## 3. Smoke test (debug partition, about 2 minutes)

```bash
sbatch -p g100_usr_dbg --nodes=1 --ntasks=8 --mem=30G --time=00:10:00 --export=ALL,SCALE=0.1,TSTOP=2000,TAG=g100_smoke run_ctx_nrn_g100.sh
```

In `slurmout_ctx_<job>.txt`: `mpi    : NEURON sees 8 ranks`, then `ranks 8 | total cells 305`. If it says
`ERROR: NEURON sees 1 MPI ranks`, MPI does not work with this launcher: resubmit with `LAUNCH=srun` added to
`--export`, or load the MPI module the NEURON module was built with.

## 4. V120: 120 s with membrane-potential recording, 8 seeds

Same network, settings and rank count (100) as B120 on MN5:

```bash
cd ~/audCC
C=SCALE=1.65,TSTOP=120000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2 3 4 5 6 7; do
  sbatch --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --vm-record 10",TAG=v120_s$s run_ctx_nrn_g100.sh
done
```

Account `EIRI_E_LSNMIF`, partition `g100_usr_prod`, 3 nodes, 100 tasks, 1 h are set in the script (override with
`-A`, `-p`, `--time`). Each log must show `NEURON sees 100 ranks`, `tstop 120000 ms`, `total cells 5031`.

## 5. Copy back (on the Mac, from the repo root)

```bash
mkdir -p res/<date>/v120
rsync -av 'mtalanov@login.g100.cineca.it:~/audCC/out/v120_s*.npz' 'mtalanov@login.g100.cineca.it:~/audCC/slurm*_ctx_*.txt' res/<date>/v120/
```

Checks and analysis as in `MN5_NEURON.md`, "V120" steps 6 and 7. G100 is a different machine and MPI, so spike times
equal to B120 on MN5 are likely but not guaranteed; equal totals and UP rates per seed are the minimum.
