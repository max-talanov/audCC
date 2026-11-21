# MN5 — NEURON MPI run

The NEURON path (HH + SK2 + Ca-dependent I_h). This supersedes the NEST
manifest in [`MN5_UPLOAD.md`](MN5_UPLOAD.md) for scale-out: NEST's point
neurons have no Ca²⁺ pool and no Ca²⁺-dependent SK2, so they cannot express the
mechanism under test. Keep the NEST files only if you also want the reference
results.

## Files to upload

Only 11 files — `tc_mpi.py` imports `tc_neuron` and nothing else from the repo.

| path | why |
|------|-----|
| `run_nrn.sh` | SLURM script (100 tasks) |
| `neuron/tc_mpi.py` | the MPI network + benchmark |
| `neuron/tc_neuron.py` | `TCCell` / `RECell` — the cell definitions |
| `neuron/mod/IT.mod` | published Destexhe T-current, relay isoform Ca_v3.1 (the TC burst generator) |
| `neuron/mod/IT2.mod` | published Destexhe T-current, reticular isoform Ca_v3.3 (the RE burst generator) |
| `neuron/mod/hh2.mod` | Traub–Miles Na⁺/K⁺ spikes |
| `neuron/mod/cad.mod` | submembrane Ca²⁺ pool |
| `neuron/mod/sk2.mod` | SK2 Ca²⁺-activated K⁺ |
| `neuron/mod/ihca.mod` | Ca²⁺-dependent I_h |
| `neuron/mod/gapmpi.mod` | **cross-rank** gap junction (RANGE `vgap`) |
| `neuron/mod/gap.mod` | serial gap junction (`nrnivmodl` compiles the whole dir) |

`requirements.txt` is optional — the run needs only `neuron` + `numpy`, plus
`scipy` for the Welch spectral estimator (it falls back to a Hann-windowed FFT
if scipy is absent).

**Not needed:** any `tc_network*.py`, `config/*.yaml`, `tc_validate.py`,
`tc_run.py`, or the NEST scripts. `tc_mpi.py` takes its parameters as CLI flags.

## scp

```bash
ssh USER@glogin1.bsc.es 'mkdir -p ~/audCC/neuron/mod'
scp run_nrn.sh USER@glogin1.bsc.es:~/audCC/
scp neuron/tc_mpi.py neuron/tc_neuron.py USER@glogin1.bsc.es:~/audCC/neuron/
scp neuron/mod/*.mod USER@glogin1.bsc.es:~/audCC/neuron/mod/
```

## On MN5

**Do not pip install anything** — MN5 does not permit it, and NEURON is already
provided as a site module. `run_nrn.sh` loads modules rather than building a
venv.

Module order matters (Lmod): `python/3.12.1` has a hard dependency on `intel`,
so `module load python` on its own fails with *"Cannot load module
python/3.12.1 without these module(s) loaded: intel"*. The script loads `intel`
first.

Find the NEURON module name once:

```bash
module spider neuron
```

If it is not called `neuron`, pass the real name on the sbatch line
(`NEURON_MODULE=...`); `INTEL_MODULE` and `PYTHON_MODULE` override the other two
the same way.

Compile the mechanisms once on the login node (keeps a serial build out of your
100-CPU allocation and surfaces compiler errors immediately):

```bash
module load intel python neuron
cd ~/audCC/neuron && nrnivmodl mod
```

`scipy` is **optional** — the spectral estimator falls back to a Hann-windowed
FFT, verified to agree with the scipy path to **0.01 Hz**. Only `neuron` and
`numpy` are required.

Edit `run_nrn.sh` to set `--account` / `--qos` for your project (both are
commented out at the top), then:

### 1. Benchmark first

```bash
sbatch --export=ALL,BENCH=1 run_nrn.sh
```

Times 100 / 500 / 2000 / 5000 cells at 1 s each. This replaces the laptop
`N^1.67` extrapolation — which was measured thread-parallel on one machine and
is **not** a measurement of NEURON-MPI — and tells you whether 5k HH cells is
affordable, and whether 100 ranks is the right request, before you spend a
production run finding out.

### 2. Production, once the benchmark justifies the size

```bash
sbatch --export=ALL,NTC=2500,NRE=2500,TSTOP=200000 run_nrn.sh
```

`TSTOP=200000` (200 s) is what the spindle density / ISI statistics need.
Other knobs: `GH` (default `4e-4`), `GSK` (`5e-5`), `TAG`.

Results land in `out/<TAG>.npz` (spike times + gids + metadata):

```bash
scp USER@glogin1.bsc.es:'~/audCC/out/*.npz' out/
```

## Before trusting a production number

Two open items, both recorded in [`neuron/README.md`](neuron/README.md):

- **`GH=4e-4` is ~20× Destexhe's published `ghbar = 2×10⁻⁵`.** The 13 Hz spindle
  rhythm depends on it, and that departure needs justification before it counts
  as a result.
- **The `gh_tc` response is non-monotonic** — `2e-4` gives a broken, irregular
  3 Hz regime between the 9 Hz and 13 Hz points. Unexplained.

The mechanism and topology themselves are verified: the network is
**rank-count independent** (13.69 Hz, IQR 35 ms, n=114, bit-identical at 1, 2
and 4 ranks) and consistent with the serial model (13.41 Hz, IQR 31 ms).

## Corticothalamic scale-out (Aug 2026): `ctx_thalamus_mpi.py`

The thalamus-only path above tests the RE↔TC loop in isolation. Once cortex
is real (`neuron/cortex_neuron.py`, `neuron/ctx_thalamus_network.py` — L5
intrinsic-bursting cells generating the column's own slow oscillation, closed
onto TC/RE via L6), the loop needs to run at a bio-plausible cortical column
size, not the 10+10 (thalamus) + ~40-cell (cortex) laptop demo. That is what
`neuron/ctx_thalamus_mpi.py` is for: the same `ParallelContext` / fixed-
convergence pattern as `tc_mpi.py`, extended with the full L4/L2-3/L5/L6
column.

### Files to upload (adds 6 to the thalamus-only list, 17 total)

| path | why |
|------|-----|
| `run_ctx_nrn.sh` | SLURM script (companion to `run_nrn.sh`) |
| `neuron/ctx_thalamus_mpi.py` | the MPI corticothalamic network + benchmark |
| `neuron/cortex_neuron.py` | `PYCell` / `PYCellIB` / `FSCell` — cortical cell definitions |
| `neuron/mod/ical.mod` | HVA Ca²⁺ (cortical SK2 Ca²⁺ source) |
| `neuron/mod/inap.mod` | persistent Na⁺ (L5 `PYCellIB` intrinsic bursting) |
| `neuron/mod/nmda.mod` | Mg²⁺-block NMDA (L5E↔L5E recurrent excitation, `--l5-rec-mech nmda`) — the slow-wave-generation fix; see `res/2026-09-02/` and `out/compare_regularity_vs_literature_score.png` |
| `neuron/mod/kleak.mod` | K⁺ leak, the sleep/wake knob (`--state`, `PLAN-auditory-input.md`) |
| `neuron/brain_state.py` | `nrem` / `wake` presets: splits each leak into pas + K⁺ leak |
| `neuron/auditory_input.py` | IC → TC auditory driver input (`--stim`) |
| `neuron/stim/*.json` | stimulus specs for `--stim` |

Everything else (`tc_neuron.py`, `it`/`it2`/`hh2`/`cad`/`sk2`/`ihca`/`gap`/
`gapmpi` mod files) is already on the thalamus-only list above — `nrnivmodl
mod` compiles the whole `mod/` directory in one pass regardless.

### Population sizes

Default sizes sum to **3050** cells, the DECLARED size in
`config/network_auditory_mn5_5k.yaml` (the NEST reference model reaches
~5010 after its own RS/FRB/TuftRS-TuftIB/Basket-LTS-Axoaxonic subtype
splits, which this NEURON port does not reproduce 1:1):

```
thalamus  TC 210 / RE 55
L4        E 640 / I 160
L2/3      E 640 / I 160
L5        E 530 / I 130   (half PYCellIB, half PYCell)
L6        E 420 / I 105
```

`--scale 1.65` multiplies every population by 1.65×, landing at ~5030 cells
— closer to the NEST model's actual (post-split) size, if you want the
literal "5k" figure rather than the declared 3050.

### 1. Benchmark first

```bash
sbatch --export=ALL,BENCH=1 run_ctx_nrn.sh
```

Times 0.1×/0.5×/1×/1.65× the default sizes (≈300/1500/3050/5030 cells), 1 s
each — same reasoning as `run_nrn.sh --bench`: measure before committing a
200 s production run.

### 2. Production

```bash
sbatch --export=ALL,SCALE=1.0,TSTOP=200000 run_ctx_nrn.sh
```

`SCALE=1.0` → the declared 3050-cell reference size; `SCALE=1.65` → ~5030.
Other knobs: `CONV` (fixed convergence, default 100 — see `tc_mpi.py`'s note
on why fixed convergence and not the serial model's `frac`-based fan-in),
`TAG`.

### ⚠️ Status: locally validated at 1 rank only — NOT yet run on MN5, and
### multi-rank correctness is UNTESTED here

> **Update 2026-09-30:** multi-rank identity has since been checked locally
> (1 vs 4 ranks, bit-identical); see "Spindle Stage 3" at the end of this
> file. This section is kept for history.

This machine has no MPI runtime NEURON can link against (`libmpi.dylib` not
found — `mpirun -n 4 nrniv -python -mpi ...` fails at `nrnmpi_init`), so only
`nhost=1` could be exercised locally. What IS verified at `nhost=1`:

- The network builds without error at the reference gid layout and produces
  sensible dynamics — L5's `PYCellIB` population self-generates its slow
  oscillation and the signal correctly propagates L5→L6→(TC, RE): a
  61-cell smoke run (`--scale 0.02 --tstop 3000`) shows TC/RE/L6 all spiking,
  not just L5.
- `--bench` runs and reports a sane `s per 1k cells` figure at small scale.

What is **NOT** verified, because it needs ≥2 real MPI ranks:

- Cross-rank `gid_connect` (every inter-population projection).
- Cross-rank gap junctions (`pc.setup_transfer` / `GapMPI`) between RE cells.
- Rank-count independence of the result (the thalamus-only path's own
  bit-identical-across-ranks claim, above, took a real multi-rank run to
  establish — this module inherits the same code pattern but has not had the
  same check).

Treat this as ready to **attempt** on MN5, not as validated. Run the
benchmark at a small `--bench-scales` (e.g. `0.02,0.05`) with `--ntasks 2` and
`--ntasks 4` FIRST and diff the spike output before trusting a 200 s / 100-rank
production run — the same rank-count-independence check the thalamus-only
path already passed.

### The `gh_tc = 4e-4` caveat above does NOT apply to this network

`ctx_thalamus_mpi.py`'s `tc`/`re` cells hard-code `gh=0.0` and
`g_tc_re=0.011` (matching `ctx_thalamus_network.py`'s current defaults, see
`neuron/README.md` "corticothalamic loop" section), not the thalamus-only
model's `gh_tc=4e-4` / `g_tc_re=0.004`. That thalamus-only setting was found
to make an isolated `TCCell` fire spontaneously at ~103 Hz with zero synaptic
input; it is not carried over here. The combined model's own open item is
different: RE↔TC produces 1–5 oscillatory cycles at ~7 Hz per SO event, not
yet a consistent 10–15 Hz spindle train — see `neuron/README.md` for the full
account. **Whether a bio-plausible cell count changes this is the open
question an MN5 run is meant to answer** — small-N quantization (only 10 TC +
10 RE cells drawing from a handful of possible wiring motifs) is one
candidate explanation, tested at small scale in
`neuron/ctx_thalamus_network.py`'s new `het=`/`delay_jitter=` heterogeneity
parameters before committing to this larger run (see `neuron/README.md`
"Heterogeneity" section for that result).

## Spindle Stage 3 (Sep 2026): full-scale run with the Stage 2 settings

`PLAN-spindels.md` Stage 3: one 200 s run at `SCALE=1.65` (5031 cells) with
the thalamus and slow-oscillation settings validated locally in Stage 2
(`res/2026-09-30/stage2/`). `run_ctx_nrn.sh` has a preset for them,
`SPINDLE=stage2`, plus `HET_SEED` (repeat runs) and `EXTRA_ARGS` (any further
flags, appended last so they override the preset).

**Multi-rank correctness is now checked locally** (2026-09-30, Open MPI via
`mpiexec`): with every Stage 2 option on (plus `--cx-noise-rate` and
`--l6-delay-spread`), a 2.5 s run gives bit-identical sorted spike trains at 1
and 4 ranks. That covers cross-rank `gid_connect`, the RE and L5 IB gap
junctions (`GapMPI`), and the new per-connection RNG streams.

### Files to upload

The run needs only these files. `tc_neuron.py` and `ctx_thalamus_mpi.py` changed
during the spindle work, so re-upload them even if an older copy is on MN5:

```bash
ssh USER@glogin1.bsc.es 'mkdir -p ~/audCC/neuron/mod ~/audCC/neuron/stim ~/audCC/out'
scp run_ctx_nrn.sh USER@glogin1.bsc.es:~/audCC/
scp neuron/ctx_thalamus_mpi.py neuron/tc_neuron.py neuron/cortex_neuron.py \
    neuron/brain_state.py neuron/auditory_input.py USER@glogin1.bsc.es:~/audCC/neuron/
scp neuron/stim/*.json USER@glogin1.bsc.es:~/audCC/neuron/stim/
scp neuron/mod/*.mod USER@glogin1.bsc.es:~/audCC/neuron/mod/
```

Or in one step with rsync, from the repo root. `-R` keeps the `neuron/...`
layout, and later runs only send changed files:

```bash
rsync -avR run_ctx_nrn.sh neuron/ctx_thalamus_mpi.py neuron/tc_neuron.py neuron/cortex_neuron.py neuron/brain_state.py neuron/auditory_input.py neuron/stim/tones_random.json neuron/mod/*.mod USER@glogin1.bsc.es:~/audCC/
```

Do not copy `neuron/arm64/` (the local Mac build), `.venv*`, `out/` or `res/`.
`run_ctx_nrn.sh` recompiles the mechanisms itself when the `mod/` file list
has changed (`kleak.mod` was added for the auditory plan).

### Submit

Set `--account` / `--qos` at the top of `run_ctx_nrn.sh`, load the NEURON
module, then from `~/audCC`:

```bash
sbatch --export=ALL,SCALE=1.65,TSTOP=200000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2,TAG=spindle_stage3 run_ctx_nrn.sh
```

The job prints the full argument list (`args :` line) before `srun`; check
it once.

**Local full-scale preview (12 s, 5031 cells, 8 ranks, 18 min wall;
`res/2026-09-30/stage3_preview/`, `figures/stage3_preview_full_scale_lfp.png`):**
- **The thalamus carries over.** Every spindle has 8 cycles at 13.2–13.8 Hz
  and lasts 0.51–0.53 s; 75% wax and wane; TC participation is 56% per
  cycle; all start in UP states.
- **The cortex does not.** At full size the SO slows to **0.40 Hz** and
  becomes clockwork: UP states every 2.9 s (CV 0), each carrying a spindle.
  The larger L5 IB population, coupled by gap junctions, runs slower and
  more regular than at scale 0.1.
- The spindle shows up only weakly in the cortical LFP after the first
  UP state.

Only 4 UP states in 12 s, so this is not yet a result. It is the reason to
submit two faster-pacemaker variants alongside the preset (each ~10 min on
100 ranks):

```bash
COMMON=SCALE=1.65,TSTOP=200000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
sbatch --export=ALL,$COMMON,TAG=spindle_stage3 run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=spindle_stage3_ib1500,EXTRA_ARGS="--taur-l5-ib 1500" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=spindle_stage3_ib1000,EXTRA_ARGS="--taur-l5-ib 1000" run_ctx_nrn.sh
```

At scale 0.1, IB 1000 gave 1.3 Hz and IB 2000 gave 0.9 Hz. At full size
the same settings run ~2× slower, so 1000–1500 ms should land at
0.5–1 Hz. Expected cost: 5000 cells ran at ~2× realtime on 100 ranks (job
44671355), so 200 s is ~7–10 min plus setup, well within the 2 h limit.
Optional seeds: add `HET_SEED=1`, `HET_SEED=2`, … with different `TAG`s.

### Analyse locally

```bash
rsync -av 'USER@glogin1.bsc.es:~/audCC/out/spindle_stage3*.npz' 'USER@glogin1.bsc.es:~/audCC/slurmout_ctx_*.txt' out/
python3 neuron/stage2_report.py "stage3=out/spindle_stage3.npz"
python3 neuron/volley_stats.py "stage3=out/spindle_stage3.npz" --recon out/stage3_lfp.png --lfp cortex --raster --window-start 20000 --window-len 10000
python3 neuron/volley_stats.py "stage3=out/spindle_stage3.npz" --windows "20-40,60-80,100-120,160-180"
```

`stage2_report.py` gives the Stage 3 "done when" numbers: SO rate, spindle
nesting, and the Stage 1 criteria with refractoriness. The `--windows`
table checks for drift over the 200 s.

### Stage 3 round 2: irregular slow oscillation (2026-10-01)

First results (`res/2026-10-01/s3/`, `PLAN-spindels.md` "Stage 3 results"):
- every spindle meets the criteria, with no drift over 200 s;
- but the full-scale SO is clockwork (CV 0.01) and every UP state carries
  an identical spindle.

Next batch: background input and weaker IB gap junctions (the new
`--g-l5-gap` flag), all with the preset. Re-upload `neuron/ctx_thalamus_mpi.py`
first (it has the new flag):

```bash
rsync -avR neuron/ctx_thalamus_mpi.py USER@glogin1.bsc.es:~/audCC/
```

```bash
COMMON=SCALE=1.65,TSTOP=200000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
sbatch --export=ALL,$COMMON,TAG=s3_n100,EXTRA_ARGS="--cx-noise-rate 100" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_n200,EXTRA_ARGS="--cx-noise-rate 200" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_ib1500_n100,EXTRA_ARGS="--taur-l5-ib 1500 --cx-noise-rate 100" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_gap005,EXTRA_ARGS="--g-l5-gap 0.005" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_gap005_n100,EXTRA_ARGS="--g-l5-gap 0.005 --cx-noise-rate 100" run_ctx_nrn.sh
```

The quotes keep each `EXTRA_ARGS` value with its spaces as one variable, and
the script splits it into flags. Bring back `out/s3_*.npz`.

### Stage 3 round 3: confirm background input 200 Hz (2026-10-02)

Round 2 result (`res/2026-10-02/s3b/`, `PLAN-spindels.md` "Stage 3 round
2"): only `--cx-noise-rate 200` breaks the clockwork. It gives SO 0.77 Hz
with CV 0.38, spindles on 63% of UP states, and visible refractoriness.
`--g-l5-gap 0.005` and noise 100 change nothing. No code changes are
needed for this batch:

```bash
COMMON=SCALE=1.65,TSTOP=200000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
sbatch --export=ALL,$COMMON,TAG=s3_n200_s1,HET_SEED=1,EXTRA_ARGS="--cx-noise-rate 200" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_n200_s2,HET_SEED=2,EXTRA_ARGS="--cx-noise-rate 200" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_n150,EXTRA_ARGS="--cx-noise-rate 150" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_n250,EXTRA_ARGS="--cx-noise-rate 250" run_ctx_nrn.sh
sbatch --export=ALL,$COMMON,TAG=s3_n200_l6re012,EXTRA_ARGS="--cx-noise-rate 200 --g-l6-re 0.012" run_ctx_nrn.sh
```

## Auditory Stages C1 / C2: tones during NREM (prepared 2026-10-02)

`PLAN-auditory-input.md` C1 (tone effect vs slow-oscillation phase) and C2
(vs spindle state), on the current full-scale sleep model:
`SPINDLE=stage2` plus `--cx-noise-rate 200` (SO 0.77 Hz, CV 0.38, spindles
on 63% of UP states; `PLAN-spindels.md` "Stage 3 round 2").

Each seed is a **tone run plus a sham run**: the same flags and `HET_SEED`
(so the same background-input trains), with and without `STIM`. The
analysis applies the tone times to the sham run as fake tones. The tones
(`neuron/stim/tones_c1c2.json`) are 50 ms at 30 / 45 / 60 dB, randomly
mixed, every 2–5 s, so they fall at all SO phases. 400 s is ~115 tones per
run, so 3 seeds give ~350 tones and ~6 jobs of ~20 min each.

Upload (new or changed since the Stage 3 runs):

```bash
rsync -avR neuron/ctx_thalamus_mpi.py neuron/stim/tones_c1c2.json USER@glogin1.bsc.es:~/audCC/
```

Submit from `~/audCC`:

```bash
C=SCALE=1.65,TSTOP=400000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2; do
  sbatch --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200",STIM=neuron/stim/tones_c1c2.json,TAG=c12_tone_s$s run_ctx_nrn.sh
  sbatch --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200",TAG=c12_sham_s$s run_ctx_nrn.sh
done
```

Bring back `out/c12_*.npz` and `slurmout_ctx_*.txt`, then locally:

```bash
python3 neuron/aud_phase.py --pair out/c12_tone_s0.npz=out/c12_sham_s0.npz --pair out/c12_tone_s1.npz=out/c12_sham_s1.npz --pair out/c12_tone_s2.npz=out/c12_sham_s2.npz --out-txt res/c12_table.txt --plot out/c12_phase.png
```

## C2 with TRN-side refractoriness: K_Na in RE (prepared 2026-10-08)

The same tone + sham design as "Auditory Stages C1 / C2", with the new
Na⁺-activated K⁺ current in RE (`neuron/mod/kna.mod`; `PLAN-spindels.md`
"TRN-side refractoriness"). Locally, in the isolated thalamus, it makes a
second tone 1.5 s later evoke a 40% weaker spindle, recovering over 4–8 s.
Upload the new mechanism and the changed network file. `run_ctx_nrn.sh`
recompiles because the `mod/` file list changed:

```bash
rsync -avR neuron/mod/kna.mod neuron/ctx_thalamus_mpi.py USER@glogin1.bsc.es:/gpfs/projects/uab100/audCC/
```

Then from `/gpfs/projects/uab100/audCC`:

```bash
C=SCALE=1.65,TSTOP=400000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2; do sbatch -A uab100 -q acc_resc --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --gkna-re 3e-4 --alpha-kna-re 0.6 --taur-kna-re 8000",STIM=neuron/stim/tones_c1c2.json,TAG=c12k_tone_s$s run_ctx_nrn.sh; sbatch -A uab100 -q acc_resc --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --gkna-re 3e-4 --alpha-kna-re 0.6 --taur-kna-re 8000",TAG=c12k_sham_s$s run_ctx_nrn.sh; done
```

Bring back `out/c12k_*.npz` and the `slurmout_ctx_*.txt` files.


## C3 closed loop: stimulate at a delay after the detected UP (prepared 2026-10-13)

`PLAN-auditory-input.md` D5/C3. The network runs `psolve` in 5 ms chunks,
detects the slow-oscillation UP volley from the allreduced L5E + L6E count
(`neuron/closed_loop.py`: 50 ms window, 6 Hz/cell; offline on the C1/C2 sham
runs it finds 92% of UP onsets, 0% false positives, ~3 ms after the volley
peak), and queues a tone at a delay `d` after it. `d` is drawn per detection
from {0, 200, 400, 600, 800, 1000} ms, so one run samples all phases after the
UP; every second detection is stimulated (tone spacing near the open-loop
2-5 s). The sham arm runs the same detector and draws the same `d`, and plays
nothing.

Design: the C1/C2 configuration unchanged (Option 2 cortex, `SPINDLE=stage2`,
`--cx-noise-rate 200`, **no K_Na**) so the results stay comparable with
`res/2026-10-09/c1c2/`. 3 seeds x (stim, sham) = 6 jobs of ~20 min, 400 s
each. The tone level is a single 45 dB (middle of the C1/C2 levels; TC
response 1.7 spikes/cell). A level list would need a `,`, which `sbatch
--export` truncates, so use `:` if you change `--cl-delays` or `--cl-level`
(for example `--cl-delays 0:300:600`).

Upload (new or changed since the C1/C2 runs; `mod/` is already current from
the K_Na and sham runs):

```bash
rsync -avR neuron/closed_loop.py neuron/auditory_input.py neuron/ctx_thalamus_mpi.py USER@glogin1.bsc.es:/gpfs/projects/uab100/audCC/
```

Submit from `/gpfs/projects/uab100/audCC`:

```bash
C=SCALE=1.65,TSTOP=400000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2; do
  sbatch -A uab100 -q acc_resc --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --closed-loop stim --cl-level 45",TAG=cl_stim_s$s run_ctx_nrn.sh
  sbatch -A uab100 -q acc_resc --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --closed-loop sham --cl-level 45",TAG=cl_sham_s$s run_ctx_nrn.sh
done
```

Bring back `out/cl_*.npz` and `slurmout_ctx_*.txt`.

Two checks before reading the table:

1. **Sham must equal the earlier sham, bit for bit.** `cl_sham_s$s` has the same
   flags and `HET_SEED` as `c12_sham_s$s`, and the detector and chunked
   `psolve` do not touch the dynamics (verified at scale 0.1 on one rank; this
   is the first multi-rank check):

   ```bash
   python3 -c "
   import numpy as np
   for s in (0,1,2):
       a=np.load(f'out/cl_sham_s{s}.npz',allow_pickle=True); b=np.load(f'res/2026-10-09/c1c2/c12_sham_s{s}.npz',allow_pickle=True)
       print(s, np.array_equal(a['times'],b['times']) and np.array_equal(a['gids'],b['gids']))"
   ```

   If any is `False`, stop and report it: the loop is perturbing the run.
2. **Wall time.** About 1170 s per job is expected (the C1/C2 runs). The loop
   adds ~80,000 small allreduces per 400 s; a large increase would mean that
   cost is not negligible.

Then locally:

```bash
python3 neuron/cl_analyze.py --pair out/cl_stim_s0.npz=out/cl_sham_s0.npz --pair out/cl_stim_s1.npz=out/cl_sham_s1.npz --pair out/cl_stim_s2.npz=out/cl_sham_s2.npz --out-txt res/cl_table.txt
```

The table gives, per delay `d`, P(UP onset in 300 ms), P(spindle in 300 ms) and
the TC response, stim vs sham, plus the whole-run SO rate, SO regularity and
spindles per UP for each seed.

## Stimulation experiments, WP3 and E0 calibration (prepared 2026-10-16)

`PLAN-stimulation-experiments.md`. New run mode `--open-loop {stim,sham}`
(`neuron/closed_loop.py`: `tone_schedule`, `run_open_loop`): a random tone
schedule with no detector. A tone starts 5-9 s after the end of the previous
one (the spindle refractory period is 4-8 s); per tone the number of stimuli
(`--ol-n 1:2`, second stimulus `--ol-isi` ms later, default 1075), the duration
(`--ol-dur`) and the level (`--ol-level`) are drawn from lists, so one run
covers every factor combination at random SO phase. The schedule is
deterministic in `--ol-seed`, so the stim run and its sham share it. All
stimuli are queued after `finitialize` and the run is one `psolve`, so **sham
is bit-identical to a plain run** (verified locally at scale 0.1, 60 s, one
rank: 228,911 spikes identical; stim differs and plays 12 stimuli for 7 tones).
Lists use `:` (a `,` is truncated by `sbatch --export`).

**E0 calibration** (WP1 gate): level dose-response with one stimulus, 50 ms:
`--ol-n 1 --ol-dur 50 --ol-level 25:35:45:55:65:75`, 4 seeds x (stim, sham) =
8 jobs of ~20 min, ~57 tones per run, ~38 per level over the 4 seeds. Same
network configuration as C1/C2/C3 (no K_Na), so the thalamic excitability is
the one being calibrated.

Upload (changed since the C3 runs: `closed_loop.py` and `ctx_thalamus_mpi.py`):

```bash
rsync -avR neuron/closed_loop.py neuron/ctx_thalamus_mpi.py USER@glogin1.bsc.es:/gpfs/projects/uab100/audCC/
```

Submit from `/gpfs/projects/uab100/audCC`:

```bash
C=SCALE=1.65,TSTOP=400000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
OL="--ol-n 1 --ol-dur 50 --ol-level 25:35:45:55:65:75"
for s in 0 1 2 3; do
  for m in stim sham; do
    sbatch -A uab100 -q acc_resc --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --open-loop $m --ol-seed $s $OL",TAG=ol_cal_${m}_s$s run_ctx_nrn.sh
  done
done
```

Bring back `out/ol_cal_*.npz` and `slurmout_ctx_*.txt`. Checks before reading
anything:

1. **Sham = plain.** `ol_cal_sham_s0..2` have the flags and `HET_SEED` of
   `c12_sham_s0..2` (seeds 0-2), so they must equal those runs bit for bit
   (same one-liner as in the C3 section with the file names changed). Seed 3 has
   no earlier run.
2. **Wall time** about 1,190 s as before (one `psolve`, no chunking, so it should
   be a little faster than the closed loop).
3. **Schedule** `ol_t`, `ol_level` identical between `ol_cal_stim_s$s` and
   `ol_cal_sham_s$s`.

The dose-response analysis (TC spikes/cell, P(evoked spindle), P(evoked UP) per
level, stim vs sham) needs `neuron/stim_phase.py` rows split by `level`; that
script already reads the schedule (`tones_of_run`).

## F1 frequency comparison (prepared 2026-10-23)

Trains of 50 ms stimuli at the stimulation rates of the sleep-stimulation
literature (`PLAN-stimulation-experiments.md`, section 9). `--open-loop` with a
list of inter-stimulus intervals (`--ol-isi`, rate = 1000/isi Hz, drawn per
train) and n = 1 or 10 stimuli per train. The schedule scalar behaviour is
unchanged (the E0 schedule is reproduced exactly), so earlier runs stay valid.

Level 35 dB, 50 ms; rates 0.5, 0.8, 1.0, 1.67 Hz; 8 seeds x (stim, sham) = 16
jobs (about 32 trains per rate; add seeds 8-15 for more). `HET_SEED` 0-7 so seeds
0-2 can still be checked against `c12_sham_s0..2` (bit identity); schedule seeds
`--ol-seed 10+s` differ from E0.

Upload (changed since E0: `closed_loop.py`, `ctx_thalamus_mpi.py`):

```bash
cd /Users/maxtalanov/Projects/memBrain/audCC/audCC
rsync -avR neuron/closed_loop.py neuron/ctx_thalamus_mpi.py uom971204@glogin1.bsc.es:/gpfs/projects/uab100/audCC/
```

Check on MN5 that both files landed (the E0 batch failed once because they did
not): `grep -c "lst(a.ol_isi)" neuron/ctx_thalamus_mpi.py` must print 1 and
`md5sum neuron/closed_loop.py neuron/ctx_thalamus_mpi.py` must give
`4d6db5547e73318f97d598037533b327` and `5715327ff9be5b625d0a1bb348f3f0c7`
(the files of commit `af842dc`; compare with your local `md5 -r` if they change).
Then submit seed 0 stim alone and wait until its `slurmout_ctx_*.txt` shows
`open loop (stim): N tones` before submitting the rest.

Submit from `/gpfs/projects/uab100/audCC`:

```bash
cd /gpfs/projects/uab100/audCC
C=SCALE=1.65,TSTOP=400000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
OL="--ol-n 1:10 --ol-isi 2000:1250:1000:600 --ol-dur 50 --ol-level 35"
for s in 0 1 2 3 4 5 6 7; do
  for m in stim sham; do
    sbatch -A uab100 -q acc_resc --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --open-loop $m --ol-seed $((10+s)) $OL",TAG=f1_${m}_s$s run_ctx_nrn.sh
  done
done
```

Bring back `out/f1_*.npz` and `slurmout_ctx_*.txt` to a new folder under `res/`.
Checks: sham seeds 0-2 equal `c12_sham_s0..2` bit for bit, wall time about
1,190 s, schedules identical between stim and sham. Then:

```bash
python3 neuron/stim_train.py $(for s in 0 1 2 3 4 5 6 7; do echo --pair out/f1_stim_s$s.npz=out/f1_sham_s$s.npz; done) --cache res/f1_rows.pkl --out-prefix figures/f1 --out-txt res/f1_table.txt
```

## F2: longer frequency comparison (prepared 2026-10-28)

F1 repeated with 1,200 s per run (F1: 400 s) so each rate gets about 100 trains
instead of 23-33, which cuts the bootstrap intervals roughly in half. Changes
against F1, all on the schedule side (no code change, the files of F1 still apply):

- only trains of n = 10 (the analysis does not use n = 1);
- 8-12 s between the end of a train and the next (F1: 5-9 s), so the 1-6 s
  after-train window no longer reaches the next train;
- `TSTOP=1200000`, 8 seeds x (stim, sham) = 16 jobs, about 3,600 s wall each
  (F1: 1,190 s for 400 s; the job limit is 2 h, so there is a margin of 2x);
- schedule seeds `--ol-seed 20+s`, `HET_SEED` 0-7 as in F1.

Expected per run: about 56 trains (a train of 10 at the mean interval takes
about 11 s, plus about 10 s gap), so about 14 per rate and about 110 per rate
over 8 seeds.

This runs on the current network (thalamus over-excitable, the response does
not fade along the train). If the thalamic excitability is changed first, rerun
E0 and use the new parameters in `$C` below.

No new upload is needed if F1 ran. To be sure the files on MN5 are current,
run on MN5 `cd /gpfs/projects/uab100/audCC; grep -c "lst(a.ol_isi)" neuron/ctx_thalamus_mpi.py`
(must print 1) and `md5sum neuron/closed_loop.py neuron/ctx_thalamus_mpi.py`
(must give `4d6db5547e73318f97d598037533b327` and `5715327ff9be5b625d0a1bb348f3f0c7`).
Otherwise upload them:

```bash
cd /Users/maxtalanov/Projects/memBrain/audCC/audCC
rsync -avR neuron/closed_loop.py neuron/ctx_thalamus_mpi.py uom971204@glogin1.bsc.es:/gpfs/projects/uab100/audCC/
```

Submit from `/gpfs/projects/uab100/audCC` (16 jobs; the job time limit is 2 h
from `run_ctx_nrn.sh`):

```bash
cd /gpfs/projects/uab100/audCC
C=SCALE=1.65,TSTOP=1200000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
OL="--ol-gap 8000:12000 --ol-n 10 --ol-isi 2000:1250:1000:600 --ol-dur 50 --ol-level 35"
for s in 0 1 2 3 4 5 6 7; do
  for m in stim sham; do
    sbatch -A uab100 -q acc_resc --time=02:00:00 --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --open-loop $m --ol-seed $((20+s)) $OL",TAG=f2_${m}_s$s run_ctx_nrn.sh
  done
done
```

Check the first job that starts: its `slurmout_ctx_*.txt` must show
`open loop (stim): N tones` with N about 54-62 (seeds 20-22 give 62, 56, 54 locally).

Bring back `out/f2_*.npz` and `slurmout_ctx_*.txt` to a new folder under `res/`.
Checks: all 16 files present; schedules identical between stim and sham; wall
time about 3,600 s; the first 400 s of `f2_sham_s0..2` have the same spikes as
`c12_sham_s0..2` (the runs are longer, so compare the spikes with t < 400,000 ms).
Analyse (the run takes about three times longer than for F1, so use the cache):

```bash
python3 neuron/stim_train.py $(for s in 0 1 2 3 4 5 6 7; do echo --pair res/<folder>/f2_stim_s$s.npz=res/<folder>/f2_sham_s$s.npz; done) --cache res/<folder>/f2_rows.pkl --out-prefix figures/f2 --out-txt res/<folder>/f2_table.txt
```

## B120: 120 s without auditory stimulation (prepared 2026-11-11)

The model alone: no `--stim`, no `--open-loop`, no `--closed-loop`, so no sound
input is built. Same parameters, noise and `HET_SEED` as `c12_sham_s0..2` and
the F1/F2 shams, so a run is the undisturbed network of that seed.

- `TSTOP=120000` (120 s), about 3x real time, so about 360 s wall per job
  (the slowest jobs of F2 took 1.2x the median); `--time=00:40:00` is enough
  and queues faster than the 2 h default;
- 8 seeds (`HET_SEED` 0-7), 8 jobs. The first 120 s of `f2_sham_s0..7` are the
  same network and must match spike for spike (the F2 shams were run with a
  sound-free schedule), and seeds 0-2 also match the first 120 s of
  `c12_sham_s0..2`. Use that as the check.

Files on MN5 need no change if F1 or F2 ran (`closed_loop.py`,
`ctx_thalamus_mpi.py` current; no upload). Submit from `/gpfs/projects/uab100/audCC`:

```bash
cd /gpfs/projects/uab100/audCC
C=SCALE=1.65,TSTOP=120000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2 3 4 5 6 7; do
  sbatch -A uab100 -q acc_resc --time=00:40:00 --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200",TAG=b120_s$s run_ctx_nrn.sh
done
```

Each `slurmout_ctx_*.txt` must show `tstop 120000 ms`, `total cells 5031`, wall
about 360 s, and no `open loop` or `closed loop` line. Bring back
`out/b120_s*.npz` and the logs to a new folder under `res/`.

Check against the existing runs (locally, after copying):

```bash
python3 - <<'PY'
import numpy as np
for s in range(8):
    a = np.load(f'res/<folder>/b120_s{s}.npz', allow_pickle=True)
    b = np.load(f'res/2026-11-10/f2_stim/f2_sham_s{s}.npz', allow_pickle=True)
    ta, tb = np.sort(a['times']), np.sort(b['times'][b['times'] < float(a['tstop'])])
    n = min(len(ta), len(tb))
    print(s, len(ta), len(tb), bool((ta[:n] == tb[:n]).all()))
PY
```
Counts may differ by 1-2 spikes at the run-end boundary; everything before must be equal.

## V120: 120 s with membrane-potential recording (prepared 2026-11-20, finalised 2026-11-21)

Purpose: membrane potential of the model cells (do the cortical pyramidal cells have UP and DOWN states?), 8 seeds for
error bars. New flags `--vm-record N` (N sampled cells per population, 0 = off) and `--vm-dt` (ms) in
`neuron/ctx_thalamus_mpi.py`. Off by default; it only reads `v`, so the spikes must equal B120 for the same seed.
Tested locally on 1, 4 and 8 ranks (not on 100); a local 40 s run gave 1.06 million spikes against 1.08 million per
40 s in B120 seed 0.

**1. Upload the changed file** (md5 now `751d742dc919da132842c621235dd30d`, before `5715327ff9be5b625d0a1bb348f3f0c7`;
`closed_loop.py` unchanged). From the repo root, same destination as the earlier uploads:

```bash
rsync -av neuron/ctx_thalamus_mpi.py USER@glogin1.bsc.es:/gpfs/projects/uab100/audCC/neuron/
```

On MN5 check it arrived:

```bash
md5sum /gpfs/projects/uab100/audCC/neuron/ctx_thalamus_mpi.py
```

**2. Optional 10 s test** (one job, about 5 minutes; skip it if the queue is slow, the code is tested):

```bash
cd /gpfs/projects/uab100/audCC
C=SCALE=1.65,TSTOP=120000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
sbatch -A uab100 -q acc_resc --time=00:15:00 --export=ALL,${C/TSTOP=120000/TSTOP=10000},HET_SEED=0,EXTRA_ARGS="--cx-noise-rate 200 --vm-record 10",TAG=v10_test run_ctx_nrn.sh
```

**3. The production runs**, same network and settings as B120 (the only difference is `--vm-record 10`). Every
cell records its soma potential at 1 kHz (about 5 GB over all ranks for 120 s, about 50 MB per rank); the npz holds
the mean over each population and the traces of the first 10 cells of each (about 50 MB per run).

```bash
cd /gpfs/projects/uab100/audCC
C=SCALE=1.65,TSTOP=120000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2
for s in 0 1 2 3 4 5 6 7; do
  sbatch -A uab100 -q acc_resc --time=01:00:00 --export=ALL,$C,HET_SEED=$s,EXTRA_ARGS="--cx-noise-rate 200 --vm-record 10",TAG=v120_s$s run_ctx_nrn.sh
done
```

**4. Check each `slurmout_ctx_*.txt`**: `tstop 120000 ms`, `total cells 5031`, no `open loop` or `closed loop` line, wall
about 6-10 minutes (B120 was about 360 s; the recording adds some memory traffic). The log must not contain
`Traceback`.

**5. Bring back** `out/v120_s*.npz` and the logs to a new folder under `res/` (the npz are large, about 50 MB each):

```bash
mkdir -p res/<date>/v120
rsync -av 'USER@glogin1.bsc.es:/gpfs/projects/uab100/audCC/out/v120_s*.npz' 'USER@glogin1.bsc.es:/gpfs/projects/uab100/audCC/slurmout_ctx_*.txt' 'USER@glogin1.bsc.es:/gpfs/projects/uab100/audCC/slurmerr_ctx_*.txt' res/<date>/v120/
```

**6. Check against B120** (locally, same seed and rank count, so spikes should be identical):

```bash
python3 - <<'PY'
import numpy as np
for s in range(8):
    a = np.load(f'res/<date>/v120/v120_s{s}.npz', allow_pickle=True)
    b = np.load(f'res/2026-11-16/ctx/b120_s{s}.npz', allow_pickle=True)
    ta, tb = np.sort(a['times']), np.sort(b['times'])
    n = min(len(ta), len(tb))
    print(s, len(ta), len(tb), bool((ta[:n] == tb[:n]).all()), 'vm_mean_l23e' in a.files)
PY
```

If the spike times differ, the recording changed the dynamics: stop and report; do not analyse the Vm.

**7. Analyse** (one seed at a time; the figures and table go to the report):

```bash
python3 neuron/vm_report.py --run res/<date>/v120/v120_s0.npz --out-prefix figures/v120_s0 --out-txt res/<date>/v120/v120_s0_table.txt
```
