# Galileo100 (CINECA) — NEURON MPI run

The current model is the NEURON one (`run_ctx_nrn.sh` → `neuron/ctx_thalamus_mpi.py`), the same as on MN5
(`MN5_NEURON.md`). **NEST is not used**: `run.sh` / `tc_run.py` is the old NEST thalamus-only path and is not needed.

On G100 nothing is loaded at login except the `base` profile, so the plain `python3` has no numpy and no NEURON.
`g100_setup.sh` makes a venv with them once; `run_ctx_nrn_g100.sh` loads it and runs `run_ctx_nrn.sh`.

Prepared 2026-12-05, **not yet run on G100**. The module names are defaults that I could not check on G100
(`python`, `intel-oneapi-mpi`); step 1 checks them.

## 1. One-time setup (login node)

Log in (2FA as usual) and update the repo (it is public on GitHub):

```bash
ssh USER@login.g100.cineca.it
cd <your audCC directory on G100>
git pull
```

(If there is no copy yet: `cd $WORK && git clone https://github.com/max-talanov/audCC.git && cd audCC`.)

Check the module names, then build the venv and the mechanisms:

```bash
modmap -m python
modmap -m intel-oneapi-mpi
bash g100_setup.sh
```

If a default module name fails, pass the exact ones (and use the same values when submitting):

```bash
PY_MODULE=python/<version> MPI_MODULE=intel-oneapi-mpi/<version> bash g100_setup.sh
```

The script ends with an MPI check that must print `2`. It installs into `$WORK/audcc-nrn`.

## 2. Smoke test (debug partition, about 2 minutes)

```bash
sbatch -p g100_usr_dbg --nodes=1 --ntasks=8 --mem=30G --time=00:10:00 --export=ALL,SCALE=0.1,TSTOP=2000,TAG=g100_smoke run_ctx_nrn_g100.sh
```

In `slurmout_ctx_<job>.txt` look for `mpi    : NEURON sees 8 ranks`, then `ranks 8 | total cells 305`. If it says
`ERROR: NEURON sees 1 MPI ranks`, MPI is not working: try `--export=ALL,...,LAUNCH=srun` or the OpenMPI module
(`MPI_MODULE=openmpi/<version>`, rerun `g100_setup.sh`).

## 3. V120: 120 s with membrane-potential recording, 8 seeds

Same network, settings and rank count (100) as B120 on MN5, so spikes can be compared seed by seed:

```bash
C=SCALE=1.65,TSTOP=120000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2 3 4 5 6 7; do
  sbatch --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --vm-record 10",TAG=v120_s$s run_ctx_nrn_g100.sh
done
```

Account `EIRI_E_LSNMIF`, partition `g100_usr_prod`, 3 nodes, 100 tasks, 1 h are set in the script; override with
`-A`, `-p`, `--time` if needed. Each log must show `NEURON sees 100 ranks`, `tstop 120000 ms`, `total cells 5031`.

## 4. Copy back (on your Mac, from the repo root)

```bash
mkdir -p res/<date>/v120
rsync -av 'USER@login.g100.cineca.it:<your audCC directory on G100>/out/v120_s*.npz' 'USER@login.g100.cineca.it:<your audCC directory on G100>/slurm*_ctx_*.txt' res/<date>/v120/
```

Then the checks and the analysis are the same as in `MN5_NEURON.md`, "V120" steps 6 and 7 (spikes must equal
B120 for the same seed; `neuron/vm_report.py`). G100 uses a different machine and MPI, so equal spike times are
likely but not guaranteed; equal totals and UP rates are the minimum.
