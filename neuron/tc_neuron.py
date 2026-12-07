"""
NEURON scaffold for the auditory thalamo-cortical spindle model (migration WIP).

Motivation (see docs/spindle_review_mapping.md sect. 5.8 and the NEST model's
limits): sleep-spindle bursting is a **dendritic** phenomenon -- TRN via Ca_v3.3
in distal dendrites, TC via Ca_v3.1 in primary dendrites (Fernandez & Luthi
2020, sect. V). Point neurons (NEST's ht_neuron / AdEx) cannot represent this,
which is why in-network burst synchrony stalled. NEURON represents multi-
compartment cells and the T-current natively.

This module now provides the two thalamic cell types as single-compartment
Destexhe-style models -- **TCCell** (relay: I_T + hh2) and **RECell** (reticular:
I_T + SK2 + hh2) -- plus **gap_junction()** for electrical coupling between RE
cells. Each produces a genuine conductance-based rebound burst, and gap
junctions synchronise RE cells -- the mechanisms NEST's point models could not
express. The full network port is the next step.

Build the mechanism once, then run:

    .venv-neuron/bin/nrnivmodl mod          # compile neuron/mod/*.mod
    .venv-neuron/bin/python tc_neuron.py     # single-cell rebound-burst demo

Emits results in the tc_validate result contract (spikes/traces/meta) so the
same simulator-agnostic validator can eventually score a NEURON network.
"""

import os
import platform
import numpy as np
from neuron import h

h.load_file("stdrun.hoc")
# load the compiled T-current (arm64/x86_64 dir next to this file)
_here = os.path.dirname(os.path.abspath(__file__))
if not hasattr(h, "it"):
    # .so on Linux (MN5, G100), .dylib on macOS. Try this machine's
    # architecture first and check that the library really loaded: a Mac
    # arm64/ build copied to a Linux cluster used to be "found" first, failed
    # to load silently, and surfaced as "ValueError: argument not a density
    # mechanism name" on insert("hh2").
    _arch = platform.machine()
    for arch in [_arch] + [a for a in ("x86_64", "arm64", "aarch64", ".") if a != _arch]:
        for lib in ("libnrnmech.so", ".libs/libnrnmech.so", "libnrnmech.dylib"):
            dll = os.path.join(_here, arch, lib)
            if os.path.exists(dll) and h.nrn_load_dll(dll):
                break
        if hasattr(h, "hh2"):
            break
    if not hasattr(h, "hh2"):
        raise RuntimeError(
            "NMODL mechanisms not loaded from %s/%s (machine %s).\nCompile them first:\n"
            "    cd %s && rm -rf %s && nrnivmodl mod" % (_here, _arch, _arch, _here, _arch))

class TCCell:
    """Single-compartment thalamocortical relay cell (Destexhe et al. 1996).

    Traub-Miles fast Na+/K+ (hh2) for spikes + the Destexhe low-threshold
    T-current (itd; GHK driving force, temperature-scaled kinetics) for the
    post-inhibitory rebound. A SINGLE compartment is used deliberately: the
    2-compartment version re-primed the T-current through somatic back-
    propagation and gave a ~250 ms plateau, whereas this produces a genuine,
    brief low-threshold Ca2+ spike carrying a physiological 2-6 spike burst.

    Default parameters are calibrated to a 6-spike rebound burst at ~160 Hz
    over ~31 ms (see neuron/README.md).
    """

    def __init__(self, gcabar=0.002, gk=0.011, gna=0.1, gsk=0.0,
                 gh=2e-5, depth=10.0, cac=3e-4):
        self.soma = h.Section(name="soma", cell=self)
        self.soma.L = self.soma.diam = 80
        self.soma.Ra, self.soma.cm = 100, 1
        self.soma.insert("hh2")
        self.soma.gnabar_hh2, self.soma.gkbar_hh2 = gna, gk
        # PUBLISHED Destexhe IT.mod (suffix `it`), not the local itd.mod port.
        # itd.mod implemented the two-branch tau_h that IT.mod explicitly
        # COMMENTS OUT, making tau_h 30-35% too slow at -80..-70 mV -- exactly
        # the range the network runs in. It also used GHK where the published
        # relay current is ohmic with m_inf^2*h (instantaneous activation).
        self.soma.insert("it")
        self.soma.gcabar_it = gcabar
        self.soma.insert("pas")
        self.soma.g_pas, self.soma.e_pas = 5e-5, -74
        h.ion_style("ca_ion", 1, 2, 0, 0, 0, sec=self.soma)
        self.soma.cai, self.soma.cao = 2.4e-4, 2.0
        # Optional SK2 burst terminator (needs its own Ca pool `cad`, private
        # `sk` ion). The Destexhe LTS is already brief (~31 ms), so SK2 is not
        # needed for the TC burst; it is retained for the RE cell and longer
        # plateaus. Enabling it re-styles Ca to let cad accumulate.
        # The submembrane Ca2+ pool (cad, private `sk` ion) feeds BOTH SK2 and
        # the Ca2+-dependent I_h, so insert it if either is enabled.
        if gsk > 0 or gh > 0:
            self.soma.insert("cad")
            self.soma.depth_cad = depth
        if gsk > 0:
            self.soma.insert("sk2")
            self.soma.gkbar_sk2 = gsk
        if gh > 0:
            # Ca2+-dependent I_h (Destexhe et al. 1996): Ca2+ entering on
            # successive rebound bursts locks I_h open, depolarising the cell
            # until I_T can no longer de-inactivate -> spindle TERMINATION, then
            # a slow (~2.5 s) unbinding -> the refractory period.
            self.soma.insert("ihca")
            self.soma.ghbar_ihca = gh
            self.soma.cac_ihca = cac

    def record(self):
        self.t = h.Vector().record(h._ref_t)
        self.vsoma = h.Vector().record(self.soma(0.5)._ref_v)
        self.ica = h.Vector().record(self.soma(0.5)._ref_ica)
        self.hT = h.Vector().record(self.soma(0.5)._ref_h_it)
        nc = h.NetCon(self.soma(0.5)._ref_v, None, sec=self.soma)
        nc.threshold = -10
        self.spikes = h.Vector()
        nc.record(self.spikes)
        self._nc = nc


class RECell:
    """Single-compartment reticular (TRN / nRT) cell.

    Traub-Miles spikes (hh2) + the low-threshold T-current (itd; the TRN Ca_v3.3
    isoform expresses at high density, so a larger pcabar -> more vigorous
    bursting than TC) + SK2 Ca2+-activated K+ (the burst after-hyperpolarisation
    that keeps TRN bursts short and repeatable; Fernandez & Luthi V.A.1). No I_h
    (TRN lacks it). Reticular bursts are 2 to >10 spikes.
    """

    def __init__(self, gcabar=0.001, gk=0.012, gna=0.1, gsk=1e-3,
                 kd=0.0005, depth=10.0):
        # REFITTED against the published it2 (Aug 2026). The old defaults
        # (gcabar=0.003 via pcabar=2.5e-4, gsk=5e-5) were fitted against the
        # local its/itd ports and do not transfer: the published current is
        # ohmic, not GHK, so the Ca2+ influx feeding SK2 differs and gsk needed
        # ~20x. gk/gna alone could not reach the target -- across 16 (gk, gna)
        # combinations the burst was either <100 Hz or 13-27 spikes. SK2 is
        # what terminates it: at gsk=1e-3 the cell fires 8 spikes @ 363 Hz over
        # 19 ms (review: TRN bursts 2 to >10 spikes at >100 Hz).
        self.soma = h.Section(name="re", cell=self)
        self.soma.L = self.soma.diam = 70
        self.soma.Ra, self.soma.cm = 100, 1
        self.soma.insert("hh2")
        self.soma.gnabar_hh2, self.soma.gkbar_hh2 = gna, gk
        # Ca_v3.3 (its) is the RETICULAR T-type isoform; itd is the relay's
        # Ca_v3.1. Using itd for both -- as this model did -- is biologically
        # wrong and forces both populations onto the same cycle period. TRN is
        # the spindle pacemaker (Fernandez & Luthi V), so its kinetics set the
        # loop rhythm. cav33=False restores the old shared-mechanism behaviour.
        # PUBLISHED Destexhe IT2.mod (suffix `it2`) -- the RETICULAR isoform.
        # Replaces the local its.mod port, which had all four voltage midpoints
        # 2 mV off (shift applied twice), q10 bases 5.0/3.0 instead of 2.5/2.5,
        # and a GHK driving force where the published current is ohmic.
        self.soma.insert("it2")
        self.soma.gcabar_it2 = gcabar
        self.soma.insert("pas")
        self.soma.g_pas, self.soma.e_pas = 5e-5, -75
        # Ca handling: itd reads cai/cao; cad accumulates the private `sk` pool
        # for SK2 from ica (no feedback onto the T-current reversal).
        h.ion_style("ca_ion", 1, 2, 0, 0, 0, sec=self.soma)
        self.soma.cai, self.soma.cao = 2.4e-4, 2.0
        if gsk > 0:
            self.soma.insert("cad")
            self.soma.depth_cad = depth
            self.soma.insert("sk2")
            self.soma.gkbar_sk2, self.soma.kd_sk2 = gsk, kd
        self._gaps = []

    def record(self):
        self.t = h.Vector().record(h._ref_t)
        self.vsoma = h.Vector().record(self.soma(0.5)._ref_v)
        nc = h.NetCon(self.soma(0.5)._ref_v, None, sec=self.soma)
        nc.threshold = -10
        self.spikes = h.Vector()
        nc.record(self.spikes)
        self._nc = nc


def gap_junction(cell_a, cell_b, g=2e-4):
    """Bidirectional electrical coupling between two cells (a Gap on each,
    pointing at the other's membrane potential). ``g`` in uS."""
    ga = h.Gap(cell_a.soma(0.5))
    gb = h.Gap(cell_b.soma(0.5))
    ga.g = gb.g = g
    h.setpointer(cell_b.soma(0.5)._ref_v, "vgap", ga)
    h.setpointer(cell_a.soma(0.5)._ref_v, "vgap", gb)
    cell_a._gaps.append(ga)
    cell_b._gaps.append(gb)
    return ga, gb


def rebound_demo(pcabar=1.7e-4, gk=0.011, hyper_amp=-0.2, hyper_dur=500.0):
    """Hyperpolarise the relay cell, release, and measure the rebound burst."""
    cell = TCCell(pcabar=pcabar, gk=gk)
    cell.record()
    ic = h.IClamp(cell.soma(0.5))
    ic.delay, ic.dur, ic.amp = 300.0, hyper_dur, hyper_amp
    h.celsius = 36
    h.finitialize(-74)
    h.continuerun(ic.delay + ic.dur + 400.0)
    t = np.asarray(cell.t)
    sp = np.asarray(cell.spikes)
    release = ic.delay + ic.dur
    burst = sp[(sp > release) & (sp < release + 250.0)]
    isi = float(np.mean(np.diff(burst))) if len(burst) > 1 else 0.0
    return {
        "n_rebound": int(len(burst)),
        "burst_hz": (1000.0 / isi) if isi > 0 else 0.0,
        "burst_ms": float(burst[-1] - burst[0]) if len(burst) > 1 else 0.0,
        "ica_peak": float(np.asarray(cell.ica)[
            (t > release - 5) & (t < release + 150)].min()),
    }


if __name__ == "__main__":
    print("NEURON single-compartment TC relay cell (Destexhe 1996): rebound "
          "BURST demo\n")
    print("Traub-Miles (hh2) spikes + the Destexhe low-threshold T-current (itd,")
    print("GHK + temperature-scaled kinetics). Release from hyperpolarisation")
    print("evokes a brief low-threshold Ca2+ spike carrying a fast spike burst.\n")
    print(f"{'pcabar':<12}{'I_Ca peak':<12}{'spikes':<10}{'freq (Hz)':<12}"
          f"{'burst (ms)':<12}")
    print("-" * 58)
    for pca in [0.0, 1.0e-4, 1.7e-4, 2.5e-4]:
        r = rebound_demo(pcabar=pca)
        print(f"{pca:<12.1e}{r['ica_peak']:<12.3f}{r['n_rebound']:<10}"
              f"{r['burst_hz']:<12.0f}{r['burst_ms']:<12.0f}")
    print("-" * 58)
    r = rebound_demo()   # locked defaults
    print(f"\nDefault relay cell: a {r['n_rebound']}-spike rebound burst at "
          f"{r['burst_hz']:.0f} Hz over {r['burst_ms']:.0f} ms -- a genuine")
    print("thalamic low-threshold Ca2+ spike, in the review's 2-6 spike range.")
    print("Conductance-based (Destexhe 1996 I_T, GHK) -- not a phenomenological")
    print("fit, and no depolarisation block. This is the mechanism the NEST")
    print("point models (ht_neuron, AdEx) could not express.")

    # ---- reticular (RE/TRN) cell rebound burst ----
    print("\n\nReticular (TRN) cell rebound burst (Ca_v3.3 T-current + SK2):")
    re = RECell()
    re.record()
    ic = h.IClamp(re.soma(0.5)); ic.delay, ic.dur, ic.amp = 300, 500, -0.2
    h.finitialize(-75); h.continuerun(1200)
    sp = np.asarray(re.spikes); b = sp[(sp > 800) & (sp < 1050)]
    hz = 1000.0 / np.mean(np.diff(b)) if len(b) > 1 else 0
    print(f"  {len(b)} spikes @ {hz:.0f} Hz  (review: TRN bursts 2 to >10 spikes)")

    # ---- gap-junction synchronisation (the mechanism NEST could not provide) --
    print("\nGap junctions between RE cells -- drive cell A only; does the")
    print("electrical coupling recruit and synchronise cell B?\n")
    print(f"{'g_gap (uS)':<12}{'A spikes':<10}{'B spikes':<10}{'coincidence'}")
    print("-" * 46)
    for g in [0.0, 0.002, 0.008, 0.02]:
        A, B = RECell(gsk=0.0), RECell(gsk=0.0)
        A.record(); B.record()
        if g > 0:
            gap_junction(A, B, g=g)
        h.finitialize(-64); h.continuerun(150)     # settle (T-current inactivated)
        stim = h.IClamp(A.soma(0.5)); stim.delay, stim.dur, stim.amp = 150, 200, 0.25
        h.continuerun(500)
        a = np.asarray(A.spikes); bb = np.asarray(B.spikes)
        a, bb = a[a > 150], bb[bb > 150]
        coinc = (np.mean([np.min(np.abs(bb - t)) < 4.0 for t in a]) * 100
                 if len(a) and len(bb) else 0.0)
        print(f"{g:<12}{len(a):<10}{len(bb):<10}{coinc:.0f}%")
    print("-" * 46)
    print("g=0: cell B stays silent. g>0: the gap junction depolarises B and")
    print("recruits it, spike-coincident with A -- electrical synchronisation of")
    print("TRN cells (Fernandez & Luthi V.C.1), which NEST's ht_neuron cannot do.")


class TCCell2C:
    """TWO-COMPARTMENT relay cell with SPATIAL SEPARATION of currents.

    Motivation (Fernandez & Luthi 2020 sect. V; and the single-compartment
    grid result in neuron/README.md): in a single compartment the conductances
    that keep I_T de-inactivated and those that set spindle-frequency cycling
    are mutually exclusive -- 16 gh_tc x GABA_B configurations gave no corner
    with both h >= 0.3 and 10-16 Hz. I_T and the spike generator share one
    membrane potential, so every somatic spike also re-primes/inactivates the
    T-current. Real relay cells put Ca_v3.1 in the DENDRITE, electrotonically
    separated from the somatic Na+/K+ spike generator.

    Layout:
        soma  -- hh2 (fast Na+/K+). NO I_T. Spikes are generated here.
        dend  -- itd (Ca_v3.1) + cad + optional sk2 / ihca. The low-threshold
                 Ca2+ spike is generated here and drives the soma.

    The earlier naive 2-compartment attempt gave a ~250 ms plateau because
    somatic spikes back-propagated and re-primed I_T. The fix is electrotonic
    SEPARATION: `Ra_link` (and the dendrite geometry) set the coupling. Weak
    enough that somatic spikes do not re-prime the dendritic T-current; strong
    enough that the dendritic LTS still drives somatic spiking. That window is
    what `coupling_demo()` below measures.
    """

    def __init__(self, gcabar=0.002, gk=0.011, gna=0.1, gsk=0.0, gh=0.0,
                 depth=10.0, cac=3e-4, Ra_link=150.0,
                 dend_L=200.0, dend_diam=2.0, e_pas=-74.0):
        self.soma = h.Section(name="soma", cell=self)
        self.soma.L = self.soma.diam = 25          # small: spike generator only
        self.soma.Ra, self.soma.cm = 100, 1
        self.soma.insert("hh2")
        self.soma.gnabar_hh2, self.soma.gkbar_hh2 = gna, gk
        self.soma.insert("pas")
        self.soma.g_pas, self.soma.e_pas = 5e-5, e_pas

        self.dend = h.Section(name="dend", cell=self)
        self.dend.L, self.dend.diam = dend_L, dend_diam
        self.dend.Ra, self.dend.cm = Ra_link, 1     # Ra_link sets the coupling
        self.dend.nseg = 5
        self.dend.insert("it")                      # I_T lives HERE, not in soma
        self.dend.gcabar_it = gcabar
        self.dend.insert("pas")
        self.dend.g_pas, self.dend.e_pas = 5e-5, e_pas
        h.ion_style("ca_ion", 1, 2, 0, 0, 0, sec=self.dend)
        self.dend.cai, self.dend.cao = 2.4e-4, 2.0
        if gsk > 0 or gh > 0:
            self.dend.insert("cad")
            self.dend.depth_cad = depth
        if gsk > 0:
            self.dend.insert("sk2")
            self.dend.gkbar_sk2 = gsk
        if gh > 0:
            self.dend.insert("ihca")
            self.dend.ghbar_ihca = gh
            self.dend.cac_ihca = cac
        self.dend.connect(self.soma(1))
        # Synapses target the DENDRITE: reticular GABA_A must hyperpolarise the
        # compartment that carries I_T, or the separation buys nothing.
        self.synsec = self.dend
        self._gaps = []

    def record(self):
        self.t = h.Vector().record(h._ref_t)
        self.vsoma = h.Vector().record(self.soma(0.5)._ref_v)
        self.vdend = h.Vector().record(self.dend(0.5)._ref_v)
        self.ica = h.Vector().record(self.dend(0.5)._ref_ica)
        self.hT = h.Vector().record(self.dend(0.5)._ref_h_it)
        nc = h.NetCon(self.soma(0.5)._ref_v, None, sec=self.soma)
        nc.threshold = -10
        self.spikes = h.Vector()
        nc.record(self.spikes)
        self._nc = nc
