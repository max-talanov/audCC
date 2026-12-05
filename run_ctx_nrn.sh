#!/bin/bash
#SBATCH --job-name=audcc_ctx_nrn
#SBATCH --output=slurmout_ctx_%j.txt
#SBATCH --error=slurmerr_ctx_%j.txt
#SBATCH --ntasks=100
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
##SBATCH --account=YOUR_ACCOUNT
##SBATCH --qos=gp_debug
#
# MareNostrum 5 -- MPI-parallel NEURON CORTICOTHALAMIC network (thalamic
# TC<->RE loop + a full L4/L2-3/L5/L6 cortical column: hh2 + it/it2 + SK2 +
# Ca-dependent I_h in thalamus, hh2 + ical + inap + SK2/Ca2+ adaptation in
# cortex). Companion to run_nrn.sh (thalamus only) -- use this one once the
# thalamus-only benchmark/production runs are validated and you want the
# closed cortex->thalamus->cortex loop at the reference model's bio-plausible
# size (config/network_auditory_mn5_5k.yaml: 3050 declared cells).
#
#   sbatch --export=ALL,BENCH=1 run_ctx_nrn.sh
#       -> scaling benchmark: 0.1x/0.5x/1x/1.65x the default 3050-cell sizes
#          (1.65x ~= 5010, matching the NEST reference model's actual size
#          after its internal subtype splits)
#
#   sbatch --export=ALL,SCALE=1.0,TSTOP=200000 run_ctx_nrn.sh
#       -> production at the reference size (SCALE=1.0 -> 3050 cells;
#          SCALE=1.65 -> ~5010)
#
#   sbatch --export=ALL,SCALE=1.65,TSTOP=200000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda run_ctx_nrn.sh
#       -> production with L5E->L5E recurrent excitation (the slow-wave
#          fix) at Option 2, the literature-score-optimized working point
#          (see out/compare_regularity_vs_literature_score.png and
#          res/2026-09-02/l5_rec_grid_literature_score.txt). Verified
#          stable over 60s locally before scaling up -- see
#          res/2026-09-02/robustness_60s_litbest_option2.txt.
#
#   sbatch --export=ALL,SCALE=1.65,TSTOP=200000,G_I_E_L5=0.02,G_L5_REC=0.013,TAU2_L5_REC=200,TAUR_L5E_RS=120,L5_REC_MECH=nmda,SPINDLE=stage2,TAG=spindle_stage3 run_ctx_nrn.sh
#       -> PLAN-spindels.md Stage 3: Option 2 cortex + the Stage 2 spindle
#          settings (SPINDLE=stage2, see below) at full scale.
#
# RUN THE BENCHMARK FIRST -- same reasoning as run_nrn.sh: this tells you
# whether the requested scale is affordable in the time/rank budget before a
# 200 s production run finds out the hard way. Also run run_nrn.sh's own
# --bench once if you have not already: the thalamus-only benchmark isolates
# whether any slowdown comes from the cortex or from the thalamic loop.

set -euo pipefail

WORKDIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$WORKDIR"
[ -f neuron/ctx_thalamus_mpi.py ] || { echo "ERROR: run sbatch from the repo root (no neuron/ctx_thalamus_mpi.py in $WORKDIR)"; exit 1; }

# --- environment -------------------------------------------------------
# Same convention as run_nrn.sh: this script loads NO modules. Load
# `module load miniforge` (or whatever provides python + NEURON on your
# MN5 project) BEFORE sbatch, and leave this script alone -- see run_nrn.sh's
# comments for the module-order pitfalls that were hit and fixed there.

PY="${PY:-}"
if [ -z "$PY" ]; then
    if [ -x ./.venv-neuron/bin/python ]; then PY=./.venv-neuron/bin/python
    else PY="$(command -v python3 || command -v python)"; fi
fi
[ -n "$PY" ] && [ -x "$PY" ] || { echo "ERROR: no python found (set PY=... )"; exit 1; }
echo "python : $PY"

"$PY" -c "import neuron" 2>/dev/null || {
    echo "ERROR: '$PY' cannot import neuron."
    echo "       MN5: NEURON comes from a module (module spider neuron)."
    echo "       G100: activate the venv made by g100_setup.sh (run_ctx_nrn_g100.sh does it)."
    exit 1
}
"$PY" -c "import numpy" 2>/dev/null || { echo "ERROR: numpy unavailable"; exit 1; }

# --- compile the NMODL mechanisms (whole mod/ dir: it, it2, hh2, cad, sk2,
#     ihca, ical, inap, gap, gapmpi, nmda) -------------------------------
# Recompile whenever mod/*.mod's file list has changed since the last build
# (tracked via a manifest, not just "does libnrnmech.so exist") -- a stale
# compiled library from before nmda.mod was added would otherwise be reused
# silently, and any run with --l5-rec-mech nmda would fail to find NMDA at
# all. Don't reintroduce a plain existence check here.
cd neuron
NEED_RECOMPILE=1
if [ -f x86_64/libnrnmech.so ] && [ -f x86_64/.mod_manifest ] \
   && diff -q x86_64/.mod_manifest <(ls mod/*.mod | sort) >/dev/null 2>&1; then
    NEED_RECOMPILE=0
fi
if [ "$NEED_RECOMPILE" = "1" ]; then
    echo "== compiling NMODL mechanisms (mod/*.mod changed or no prior build) =="
    command -v nrnivmodl >/dev/null || { echo "ERROR: nrnivmodl not on PATH -- is the NEURON module loaded?"; exit 1; }
    rm -rf x86_64
    nrnivmodl mod
    ls mod/*.mod | sort > x86_64/.mod_manifest
fi
cd "$WORKDIR"

# --- MPI launcher -------------------------------------------------------
# LAUNCH (optional): the MPI launcher. Default "srun --mpi=pmix" (MN5).
# run_ctx_nrn_g100.sh sets it for Galileo100. Before the run, check that
# NEURON really sees all ranks: if MPI is not initialised, every task would
# run the whole network alone (N identical serial runs) -- abort instead.
read -r -a LAUNCH_CMD <<< "${LAUNCH:-srun --mpi=pmix}"
echo "launch : ${LAUNCH_CMD[*]}"
NHOST=$("${LAUNCH_CMD[@]}" "$PY" -c "from neuron import h; h.nrnmpi_init(); pc=h.ParallelContext(); print(int(pc.nhost())) if pc.id()==0 else None" 2>/dev/null | grep -E '^[0-9]+$' | head -1 || true)
if [ -n "${SLURM_NTASKS:-}" ] && [ "${NHOST:-0}" != "$SLURM_NTASKS" ]; then
    echo "ERROR: NEURON sees ${NHOST:-no} MPI ranks, Slurm gave $SLURM_NTASKS. MPI is not working with this launcher/module."
    exit 1
fi
echo "mpi    : NEURON sees ${NHOST:-?} ranks"

SCALE="${SCALE:-1.0}"
TSTOP="${TSTOP:-200000}"
CONV="${CONV:-100}"
TAG="${TAG:-ctx_nrn_${SLURM_JOB_ID:-local}}"
mkdir -p out

echo "== NEURON MPI (corticothalamic): ${SLURM_NTASKS:-1} ranks, scale=${SCALE} =="

if [ -n "${SWEEP_G_RE_RE:-}" ]; then
    # SWEEP_G_RE_RE: comma-separated g_re_re values, e.g. "0.005,0.01,0.02,0.05,0.1"
    # -- runs each at full production --scale (SCALE, default 1.0) in one job,
    # reporting RE burst SHAPE (frac_burst, mean_burst_size, event_hz), not
    # just spike counts. SWEEP_TSTOP (optional, default 20000 ms) keeps each
    # point cheap; this is NOT the 200s production run.
    SWEEP_ARGS=()
    [ -n "${SWEEP_TSTOP:-}" ] && SWEEP_ARGS+=(--sweep-tstop "$SWEEP_TSTOP")
    "${LAUNCH_CMD[@]}" "$PY" neuron/ctx_thalamus_mpi.py \
        --sweep-g-re-re "$SWEEP_G_RE_RE" --scale "$SCALE" --conv "$CONV" \
        "${SWEEP_ARGS[@]}"
elif [ "${BENCH:-0}" = "1" ]; then
    # BENCH_SCALES (optional): comma-separated --scale values, e.g. "0.02,0.05"
    # for a fast small-rank correctness check. Unset -> ctx_thalamus_mpi.py's
    # own default (0.1,0.5,1.0,1.65).
    BENCH_ARGS=()
    [ -n "${BENCH_SCALES:-}" ] && BENCH_ARGS+=(--bench-scales "$BENCH_SCALES")
    [ -n "${BENCH_MS:-}" ] && BENCH_ARGS+=(--bench-ms "$BENCH_MS")
    "${LAUNCH_CMD[@]}" "$PY" neuron/ctx_thalamus_mpi.py --bench --conv "$CONV" "${BENCH_ARGS[@]}"
else
    # G_RE_RE/G_RE_RE_SD (optional): mean/SD of the distributed RE<->RE
    # lateral-inhibition weight. Unset -> ctx_thalamus_mpi.py's own defaults
    # (0.006/0.002, from the sweep in job 45081779).
    PROD_ARGS=()
    [ -n "${G_RE_RE:-}" ] && PROD_ARGS+=(--g-re-re "$G_RE_RE")
    [ -n "${G_RE_RE_SD:-}" ] && PROD_ARGS+=(--g-re-re-sd "$G_RE_RE_SD")
    # G_I_E_L5 (optional): L5's own I->E feedback weight, separate from
    # every other layer's --g-i-e (default 0.08). Unset -> 0.0 (the L5
    # plateau fix: shared g_i_e recruits L5I repeatedly off the near-
    # synchronous IB population and kills the I_NaP plateau before it can
    # develop -- see neuron/ctx_thalamus_mpi.py's _wire_layer_inh note).
    [ -n "${G_I_E_L5:-}" ] && PROD_ARGS+=(--g-i-e-l5 "$G_I_E_L5")
    # G_L5_REC/TAU2_L5_REC/TAUR_L5E_RS/L5_REC_MECH/MG_L5_REC (all optional):
    # L5E->L5E recurrent excitation -- the fix for "no slow-wave content
    # anywhere" (no layer had within-population E->E synapses at all).
    # Unset G_L5_REC (default 0.0) leaves this fully OFF, matching prior
    # production behaviour. The branch's two candidate working points
    # (both verified stable over 60s locally, see res/2026-09-02/):
    #   Option 1 (regularity-optimized):        G_L5_REC=0.013 TAU2_L5_REC=115 TAUR_L5E_RS=100
    #   Option 2 (literature-score-optimized):   G_L5_REC=0.013 TAU2_L5_REC=200 TAUR_L5E_RS=120
    # Option 2 is the one that actually resembles the published multi-
    # species spindle traces on direct comparison (irregular, clustered
    # spindle timing and larger slow-oscillation amplitude) -- see
    # out/compare_regularity_vs_literature_score.png. L5_REC_MECH must be
    # "nmda" for either point (the default "exp2syn" has no stable middle
    # ground between "no effect" and "runaway" -- see commit history).
    [ -n "${G_L5_REC:-}" ] && PROD_ARGS+=(--g-l5-rec "$G_L5_REC")
    [ -n "${TAU2_L5_REC:-}" ] && PROD_ARGS+=(--tau2-l5-rec "$TAU2_L5_REC")
    [ -n "${TAUR_L5E_RS:-}" ] && PROD_ARGS+=(--taur-l5e-rs "$TAUR_L5E_RS")
    [ -n "${L5_REC_MECH:-}" ] && PROD_ARGS+=(--l5-rec-mech "$L5_REC_MECH")
    [ -n "${MG_L5_REC:-}" ] && PROD_ARGS+=(--mg-l5-rec "$MG_L5_REC")
    # STATE / STIM (optional, PLAN-auditory-input.md): STATE=nrem|wake splits
    # every leak into pas + K+ leak (nrem = unchanged dynamics); STIM is an
    # auditory stimulus spec, e.g. STIM=neuron/stim/tones_random.json. Unset
    # -> legacy leak, no auditory input.
    [ -n "${STATE:-}" ] && PROD_ARGS+=(--state "$STATE")
    [ -n "${STIM:-}" ] && PROD_ARGS+=(--stim "$STIM")
    # SPINDLE=stage2 (optional, PLAN-spindels.md Stage 3): the Stage 2
    # thalamus + slow-SO settings, validated locally at --scale 0.1 with the
    # MN5 thalamus (5 seeds x 20 s: SO 0.93 Hz, spindles nested in UP states,
    # 10-15 Hz, median 0.55 s, waxing/waning, refractory; see
    # res/2026-09-30/stage2/). Use with the Option 2 cortex flags above.
    # HET_SEED (optional): per-cell jitter set, the seed for repeat runs.
    # EXTRA_ARGS (optional): any further ctx_thalamus_mpi.py flags, appended
    # last (so they override the preset), e.g. EXTRA_ARGS="--g-l6-re 0.012".
    if [ "${SPINDLE:-}" = "stage2" ]; then
        PROD_ARGS+=(--taur-l5-ib 2000
                    --g-gap 0.001 --thal-footprint 10 --ek-re -95 --taur-re 5
                    --g-tc-re 0.06 --gh-tc 5e-6 --kl-scale-tc 1.422 --depth-tc 1
                    --taur-tc 5 --ginc-tc 4 --g-l6-tc 0.003 --g-l6-re 0.01)
    elif [ -n "${SPINDLE:-}" ]; then
        echo "ERROR: unknown SPINDLE=${SPINDLE} (only 'stage2')"; exit 1
    fi
    [ -n "${HET_SEED:-}" ] && PROD_ARGS+=(--het-seed "$HET_SEED")
    # shellcheck disable=SC2206
    [ -n "${EXTRA_ARGS:-}" ] && PROD_ARGS+=(${EXTRA_ARGS})
    echo "args   : --scale $SCALE --tstop $TSTOP --conv $CONV ${PROD_ARGS[*]}"
    "${LAUNCH_CMD[@]}" "$PY" neuron/ctx_thalamus_mpi.py \
        --scale "$SCALE" --tstop "$TSTOP" --conv "$CONV" \
        --out "out/${TAG}.npz" "${PROD_ARGS[@]}"
fi

echo "== done; results in out/ =="
