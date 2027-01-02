---
title: "TRK-87: A MODRF that takes its phase from a shared PHASE_REFERENCE is phased against t = 0 instead of the shared fiducial"
hide:
  - toc
---

# TRK-87 — A MODRF that takes its phase from a shared PHASE_REFERENCE is phased against t = 0 instead of the shared fiducial

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`REF_PHASE_RETURNED` branch, src/mod_rfca.c:156–160](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L156-L160)<br>[`t0` computation, src/mod_rfca.c:190](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L190)<br>[`dt` and `dtLab`, src/mod_rfca.c:233–240](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L233-L240)<br>[carrier phase overwrite, src/mod_rfca.c:245–263](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L245-L263)<br>[producer branch, src/mod_rfca.c:161–185](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mod_rfca.c#L161-L185)<br>[`RFCA` consumer, src/simple_rfca.c:1024–1030](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1024-L1030)<br>[phase addition, src/simple_rfca.c:1103–1104](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1103-L1104)<br>[`MODRF` `PHASE_REFERENCE`, src/track_data.c:2358](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2358) |

A `MODRF` consuming a shared `PHASE_REFERENCE` set upstream discards the returned reference phase and evaluates its carrier phase and modulation clock from `t = 0`. For 10.00 GeV/c electrons crossing a 0.1230 m drift, a reference cavity, a 0.2000 m drift (`L₁₂`) and a 100.0 kV, 500.0 MHz crest cavity sharing `PHASE_REFERENCE = 7`, analytic phasing `V sin(90° + ω L₁₂ / βc)` (angular frequency `ω`, speed `βc`) gives `−50.13 keV`. A consuming `MODRF` gains `−97.06 keV` (`−46.93 keV` error, matching `t = 0`), and with 50.00% amplitude modulation at 100.0 MHz gains `−127.5 keV` against `−60.33 keV`. `RFCA` consumers, `MODRF` setting the reference and an unshared `MODRF` match the analytic gain.

Run `python TRK-87.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-87.py"

    [Download TRK-87.py](TRK-87.py)

    ```python
    """TRK-87: A MODRF that takes its phase from a shared PHASE_REFERENCE is phased against t = 0 instead of the shared fiducial

    A `MODRF` consuming a shared `PHASE_REFERENCE` set upstream discards the returned reference phase and evaluates its carrier phase and modulation clock from `t = 0`. For 10.00 GeV/c electrons crossing a 0.1230 m drift, a reference cavity, a 0.2000 m drift (`L₁₂`) and a 100.0 kV, 500.0 MHz crest cavity sharing `PHASE_REFERENCE = 7`, analytic phasing `V sin(90° + ω L₁₂ / βc)` (angular frequency `ω`, speed `βc`) gives `−50.13 keV`. A consuming `MODRF` gains `−97.06 keV` (`−46.93 keV` error, matching `t = 0`), and with 50.00% amplitude modulation at 100.0 MHz gains `−127.5 keV` against `−60.33 keV`. `RFCA` consumers, `MODRF` setting the reference and an unshared `MODRF` match the analytic gain.

    The script tracks six 10 GeV/c electrons through a 0.123 m drift, a zero-length reference cavity X1 setting PHASE_REFERENCE = 7, a 0.2 m drift and a 100 kV, 500 MHz cavity X2 at PHASE = 90°. It compares all four RFCA/MODRF combinations for (X1, X2) against the analytic phase-advance gain V sin(90° + ω L₁₂ / βc) and the faulty t = 0 gain V sin(90° + ω (L₀ + L₁₂) / βc). RFCA→RFCA, MODRF→RFCA and a MODRF with its own PHASE_REFERENCE serve as controls.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_MEV = 10000.0
    ME_MEV = 0.51099906
    P0 = P_MEV / ME_MEV
    C = 299792458.0
    FREQ = 500e6
    OMEGA = 2.0 * math.pi * FREQ
    L0 = 0.123
    L1 = 0.200
    V1 = 1e-3  # V, negligible reference cavity
    V2 = 1e5  # V, test cavity
    XP = np.array([0.0, 1e-6, -1e-6, 2e-6, -2e-6, 3e-6], dtype=float)
    PIDS = np.arange(1, len(XP) + 1, dtype=np.int32)


    def make_beam() -> dict[str, np.ndarray]:
        n = len(XP)
        return {
            "x": np.zeros(n),
            "xp": XP.copy(),
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": PIDS.copy(),
        }


    def cav_def(name: str, kind: str, volt: float, ref: int, *, extra: str = "") -> str:
        return f"{name}: {kind}, L=0, VOLT={volt:.17g}, FREQ={FREQ:.17g}, PHASE=90, PHASE_REFERENCE={ref}{extra}"


    def run_pair(mode: str, kind1: str, kind2: str, ref2: int, *, extra2: str = "") -> float:
        """Return total energy gain in keV for the on-axis particle."""
        lattice = (
            f"D0: DRIFT, L={L0}\n"
            f"{cav_def('X1', kind1, V1, 7)}\n"
            f"D1: DRIFT, L={L1}\n"
            f"{cav_def('X2', kind2, V2, ref2, extra=extra2)}\n"
            "BL: LINE=(D0, X1, D1, X2)\n"
        )
        deck = (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0:.17g}, "
            "output=out.sdds, random_number_seed=12345 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        res = run({"line.lte": lattice, "run.ele": deck}, mode=mode, beams={"beam.sdds": make_beam()})
        out = particles(res["out.sdds"])
        if not np.array_equal(out["particleID"], PIDS):
            raise RuntimeError("Unexpected output particleIDs")
        p_out = float(out["p"][0])
        return (math.sqrt(p_out**2 + 1.0) - math.sqrt(P0**2 + 1.0)) * ME_MEV * 1e3


    def main() -> None:
        defect = False
        beta = P0 / math.sqrt(P0**2 + 1.0)
        # Analytic gain (keV) when X2 uses the shared fiducial at X1 vs t = 0.
        exp_shared = (V1 + V2 * math.sin(math.pi / 2.0 + OMEGA * L1 / (beta * C))) * 1e-3
        exp_t0 = (V1 + V2 * math.sin(math.pi / 2.0 + OMEGA * (L0 + L1) / (beta * C))) * 1e-3
        exp_own = (V1 + V2) * 1e-3

        # Also check amplitude modulation clock: AMMAG=0.5, AMFREQ=1e8 Hz, AMPHASE=0, START_TIME=0.
        am_freq = 1e8
        am_mag = 0.5
        dt_shared = L1 / (beta * C)
        dt_t0 = (L0 + L1) / (beta * C)
        exp_am_shared = (
            V1
            + V2
            * (1.0 + am_mag * math.sin(2.0 * math.pi * am_freq * dt_shared))
            * math.sin(math.pi / 2.0 + OMEGA * dt_shared)
        ) * 1e-3
        exp_am_t0 = (
            V1
            + V2
            * (1.0 + am_mag * math.sin(2.0 * math.pi * am_freq * dt_t0))
            * math.sin(math.pi / 2.0 + OMEGA * dt_t0)
        ) * 1e-3

        tol = 1e-3  # keV

        for mode in modes():
            cases = (
                ("RFCA->RFCA shared ref=7 (control)", "RFCA", "RFCA", 7, "", exp_shared, None, True),
                ("MODRF->RFCA shared ref=7 (control)", "MODRF", "RFCA", 7, "", exp_shared, None, True),
                ("RFCA->MODRF own ref=8 (control)", "RFCA", "MODRF", 8, "", exp_own, None, True),
                ("RFCA->MODRF shared ref=7", "RFCA", "MODRF", 7, "", exp_shared, exp_t0, False),
                ("MODRF->MODRF shared ref=7", "MODRF", "MODRF", 7, "", exp_shared, exp_t0, False),
                (
                    "RFCA->MODRF shared ref=7 with AM",
                    "RFCA",
                    "MODRF",
                    7,
                    f", AMMAG={am_mag}, AMFREQ={am_freq:.17g}, AMPHASE=0, START_TIME=0",
                    exp_am_shared,
                    exp_am_t0,
                    False,
                ),
            )
            for label, k1, k2, ref2, extra2, expected, faulty, control in cases:
                obs = run_pair(mode, k1, k2, ref2, extra2=extra2)
                err = obs - expected
                extra_note = f", t0_model={faulty:.6f} keV" if faulty is not None else ""
                print(
                    f"{mode} {label}: observed={obs:.6f} keV expected={expected:.6f} keV "
                    f"err={err:+.6f} keV{extra_note} (analytic V*sin(phase + omega*dt))"
                )
                ok = abs(err) <= tol
                if control and not ok:
                    raise RuntimeError(f"Control failed: {mode} {label}")
                if not control:
                    if not ok and faulty is not None and abs(obs - faulty) > tol:
                        raise RuntimeError(f"Observed {obs} matches neither shared ({expected}) nor t=0 ({faulty})")
                    defect |= not ok

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

