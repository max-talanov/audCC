# Galileo100 (CINECA) — NEURON MPI run

The current model is the NEURON one (`run_ctx_nrn.sh` → `neuron/ctx_thalamus_mpi.py`), the same as on MN5
(`MN5_NEURON.md`). **NEST is not used**: `run.sh` / `tc_run.py` is the old NEST thalamus-only path.

On G100 only the `base` profile is loaded at login, so the plain `python3` has no numpy and no NEURON. There is no
internet from G100 (no git, no pip from PyPI), so files go by rsync from the Mac. **There is no NEURON module on G100**
(`modmap -m neuron` finds nothing, checked 2026-12-06), so NEURON comes from Linux wheels downloaded on the Mac
(`wheels_g100/`, about 140 MB, not in git) and installed offline (with numpy, also from `wheels_g100/`) into a venv on top of the
`python/3.11.7--gcc--10.2.0` module, with `intel-oneapi-mpi/2021.10.0` for MPI (`cineca-hpyc/2023.10` is Python 3.8,
too old for NEURON 9, so it is not used). `g100_env.sh` holds the module lines, `g100_setup.sh`
creates the venv and compiles the mechanisms, `run_ctx_nrn_g100.sh` is the job script.

Prepared 2026-12-06, **not yet run on G100**. Login `mtalanov@login.g100.cineca.it` (2FA as usual). Below the files
go to `~/audCC` and the venv to `~/audcc-nrn`.

## 1. Wheels and upload (on the Mac, from the repo root)

Download the NEURON Linux wheels once (all Python versions the module might have; 3.9 only has NEURON 9.0.1):

```bash
for v in 3.10 3.11 3.12; do python3 -m pip download -q --dest wheels_g100 --platform manylinux2014_x86_64 --platform manylinux_2_28_x86_64 --python-version $v --only-binary=:all: neuron==9.0.2; done
```

```bash
python3 -m pip download -q --dest wheels_g100 --platform manylinux2014_x86_64 --platform manylinux_2_28_x86_64 --python-version 3.9 --only-binary=:all: neuron==9.0.1
```

Upload:

```bash
rsync -av --relative run_ctx_nrn.sh run_ctx_nrn_g100.sh g100_setup.sh g100_env.sh G100_NEURON.md wheels_g100 neuron/ctx_thalamus_mpi.py neuron/tc_neuron.py neuron/cortex_neuron.py neuron/brain_state.py neuron/auditory_input.py neuron/closed_loop.py neuron/mod neuron/stim mtalanov@login.g100.cineca.it:~/audCC/
```

## 2. Setup (G100 login node, once)

```bash
ssh mtalanov@login.g100.cineca.it
```

```bash
cd ~/audCC && bash g100_setup.sh
```

It loads the modules, creates `~/audcc-nrn` (pip installs **only from the local `wheels_g100/`**, `--no-index`,
nothing is downloaded), prints the Python, numpy, NEURON, mpirun and g++ versions, compiles `neuron/x86_64/` and ends
with `setup done`. The MPI check should print `2` (if mpirun is not allowed on the login node it only warns; the smoke
test checks MPI instead).

If it fails:

- `no NEURON wheel for this Python`: the Python is not 3.9–3.12 (e.g. the Python 3.8 of `cineca-hpyc`); check the
  python module in `g100_env.sh` (`modmap -m python`).
- `nrnivmodl` compile errors: the system g++ is too old for NEURON 9 (C++17); `modmap -m gcc`, add
  `module load gcc/<version>` to `g100_modules` in `g100_env.sh`, rerun.
- the wheels do not load (glibc too old, they need glibc 2.28): use plan C.
- Plan C, ask CINECA (superc@cineca.it) to install it, for example: *"Could you please make the NEURON simulator
  (version 9.x, https://nrn.readthedocs.io) available on Galileo100 as a module, built with MPI and Python 3 support
  (so that `from neuron import h` works with numpy and parallel runs use ParallelContext over MPI), including
  `nrnivmodl` for compiling NMODL mechanisms? Project EIRI_E_LSNMIF."*

To redo the venv: `rm -rf ~/audcc-nrn` and rerun `bash g100_setup.sh`.

## 3. Smoke test (debug partition, about 2 minutes)

```bash
sbatch -p g100_usr_dbg --nodes=1 --ntasks=8 --mem=30G --time=00:10:00 --export=ALL,SCALE=0.1,TSTOP=2000,TAG=g100_smoke run_ctx_nrn_g100.sh
```

In `slurmout_ctx_<job>.txt`: `mpi    : NEURON sees 8 ranks`, then `ranks 8 | total cells 305`. If it says
`ERROR: NEURON sees 1 MPI ranks`, NEURON did not find the MPI library: resubmit with `LAUNCH=srun` added to
`--export`; if that also fails, send me the slurmout/slurmerr files.

## 4. V120: 120 s with membrane-potential recording, 8 seeds

Same network, settings and rank count (100) as B120 on MN5:

```bash
cd ~/audCC
C=SCALE=1.65,TSTOP=120000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2 3 4 5 6 7; do
  sbatch --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --vm-record 10",TAG=v120_s$s run_ctx_nrn_g100.sh
done
```

Account `EIRI_E_LSNMIF`, partition `g100_usr_prod`, 3 nodes, 100 tasks, 2 h are set in the script (override with
`-A`, `-p`, `--time`). Each log must show `NEURON sees 100 ranks`, `tstop 120000 ms`, `total cells 5031`.

First G100 run (2026-12-07): seeds 3, 5, 7 took about 600 s; seeds 0, 1, 2, 4, 6 were killed at the old 1 h limit
with no error (cause unknown: very slow or stuck), hence the 2 h limit now.

Recording (since 2026-12-09): `--vm-record 10` keeps 10 **randomly chosen** cells per population (the same gids in
every seed; before, the first 10 gids, which in L5 were near-identical cells) sampled every 1 ms (`--vm-dt`), plus
the mean of every population; about 48 MB per 120 s run. Spike times of all cells are always stored exactly
(`times`, `gids`). Use `TAG=v120r_s$s` for the reruns so the first V120 files are not overwritten.

## 5. Copy back (on the Mac, from the repo root)

```bash
mkdir -p res/<date>/v120
rsync -av 'mtalanov@login.g100.cineca.it:~/audCC/out/v120_s*.npz' 'mtalanov@login.g100.cineca.it:~/audCC/slurm*_ctx_*.txt' res/<date>/v120/
```

Checks and analysis as in `MN5_NEURON.md`, "V120" steps 6 and 7. G100 is a different machine and MPI, so spike times
equal to B120 on MN5 are likely but not guaranteed; equal totals and UP rates per seed are the minimum.
