---
title: "TRK-83: An RFCA/RFCW with Q that shares a PHASE_REFERENCE measures its fill time from t = 0 instead of the shared fiducial time"
hide:
  - toc
---

# TRK-83 — An RFCA/RFCW with Q that shares a PHASE_REFERENCE measures its fill time from t = 0 instead of the shared fiducial time

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [src/simple_rfca.c:1024–1030](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1024-L1030)<br>[src/simple_rfca.c:1098–1102](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1098-L1102)<br>[src/simple_rfca.c:1269](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1269)<br>[1412](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1412)<br>[1562](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1562)<br>[1596](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1596)<br>[src/simple_rfca.c:1918–1925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1918-L1925)<br>[src/track_data.c:603–604](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L603-L604)<br>[2726–2727](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2726-L2727) |

When an RFCA or RFCW retrieves a shared PHASE_REFERENCE from an upstream element, it adopts the shared phase but leaves phase_fiducial at zero, making its fill origin t₀ and rfc_reference_output time zero. With nonzero quality factor Q, it measures charging time from laboratory time t=0 instead of the shared fiducial. For two adjacent 0.60 m, 1 GHz, 1 MV cavities (Q=20 000, PHASE=90, N_KICKS=1, momentum p=2000 mₑc) entered at t=1 µs, separate references yield zero gain while sharing PHASE_REFERENCE=7 gives fractional gain 0.5199 (fill from t=0) versus 0.02507 from the shared fiducial, a factor of 20.74. Matrix tracking (N_KICKS=0) matches this error, and rfc_reference_output writes T_REFERENCE=0 for the second cavity.

Run `python TRK-83.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-83.py"

    [Download TRK-83.py](TRK-83.py)

    ```python
    """TRK-83: An RFCA/RFCW with Q that shares a PHASE_REFERENCE measures its fill time from t = 0 instead of the shared fiducial time

    When an RFCA or RFCW retrieves a shared PHASE_REFERENCE from an upstream element, it adopts the shared phase but leaves phase_fiducial at zero, making its fill origin t₀ and rfc_reference_output time zero. With nonzero quality factor Q, it measures charging time from laboratory time t=0 instead of the shared fiducial. For two adjacent 0.60 m, 1 GHz, 1 MV cavities (Q=20 000, PHASE=90, N_KICKS=1, momentum p=2000 mₑc) entered at t=1 µs, separate references yield zero gain while sharing PHASE_REFERENCE=7 gives fractional gain 0.5199 (fill from t=0) versus 0.02507 from the shared fiducial, a factor of 20.74. Matrix tracking (N_KICKS=0) matches this error, and rfc_reference_output writes T_REFERENCE=0 for the second cavity.

    The script sends four electrons at p = 2000 mₑc and entrance time t = 1 µs through two identical adjacent 0.60 m, 1 GHz, 1 MV cavities with Q = 20 000 (RFCA with N_KICKS = 1 and N_KICKS = 0, and RFCW with N_KICKS = 1) while saving rfc_reference_output. It compares separate phase references (PHASE_REFERENCE = 0, control) against a shared reference (PHASE_REFERENCE = 7), checking both the net fractional energy gain against fills started at the shared fiducial versus t = 0 and the saved T_REFERENCE of the second cavity.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906
    LENGTH, FREQ, VOLT, Q, P0 = 0.60, 1e9, 1e6, 2e4, 2000.0  # m, Hz, V, -, m_e c
    T_ENTER = 1e-6  # s
    OMEGA = 2.0 * math.pi * FREQ


    def run_pair(
        mode: str, elem: str, kicks: int, phase_ref: int
    ) -> tuple[float, float, float]:
        """Return (net fractional gain/V, saved T_REFERENCE of R1, saved T_REFERENCE of R2)."""
        extra = ",CELL_LENGTH=0.05,ZWAKE=0,TRWAKE=0" if elem == "RFCW" else ""
        lat = (
            f"R1: {elem},L={LENGTH!r},VOLT={VOLT!r},FREQ={FREQ!r},Q={Q!r},PHASE=90,"
            f"N_KICKS={kicks},PHASE_REFERENCE={phase_ref},END1_FOCUS=0,END2_FOCUS=0,CHANGE_P0=0{extra}\n"
            f"R2: {elem},L={LENGTH!r},VOLT={VOLT!r},FREQ={FREQ!r},Q={Q!r},PHASE=90,"
            f"N_KICKS={kicks},PHASE_REFERENCE={phase_ref},END1_FOCUS=0,END2_FOCUS=0,CHANGE_P0=0{extra}\n"
            "BL: LINE=(R1, R2)\n"
        )
        ele = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            "default_order=1,rfc_reference_output=ref.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"t": np.full(4, T_ENTER), "p": np.full(4, P0), "particleID": np.arange(1, 5)}
        res = run({"lat.lte": lat, "run.ele": ele}, mode, {"beam.sdds": beam}, outputs=("out.sdds", "ref.sdds"))
        out = particles(res["out.sdds"])
        if len(out["p"]) != 4:
            raise SystemExit(f"{mode} {elem}: particles lost")
        gain_frac = (float(np.hypot(out["p"][0], 1.0)) - math.hypot(P0, 1.0)) * ME_MEV * 1e6 / VOLT
        ref = res["ref.sdds"]
        names = list(np.asarray(ref[0, "ElementName"]))
        vals = np.asarray(ref[0, "ParameterValue"], dtype=float)
        by_name = dict(zip(names, vals, strict=True))
        return gain_frac, float(by_name["R1"]), float(by_name["R2"])


    def main() -> None:
        defect = False
        beta = P0 / math.hypot(P0, 1.0)
        dt_c1_c2 = LENGTH / (beta * C)  # center-to-center flight time between R1 and R2
        t_c1 = T_ENTER + 0.5 * dt_c1_c2
        t_c2 = T_ENTER + 1.5 * dt_c1_c2
        sin_c2 = math.sin(OMEGA * dt_c1_c2 + 0.5 * math.pi)
        exp_from_shared = sin_c2 * math.sqrt(1.0 - math.exp(-OMEGA * dt_c1_c2 / Q))

        for mode in modes():
            for elem, kicks in (("RFCA", 1), ("RFCA", 0), ("RFCW", 1)):
                # Control: separate references (PHASE_REFERENCE=0) give zero net gain and valid T_REFERENCEs.
                g0, r1_0, r2_0 = run_pair(mode, elem, kicks, phase_ref=0)
                print(
                    f"{mode} {elem} N_KICKS={kicks} control (PHASE_REFERENCE=0): "
                    f"gain/V={g0:.6f} (expected 0), T_REF=(R1={r1_0 * 1e6:.6f} us, R2={r2_0 * 1e6:.6f} us)"
                )
                if abs(g0) > 1e-6 or abs(r1_0 - t_c1) > 1e-11 or abs(r2_0 - t_c2) > 1e-11:
                    raise SystemExit(f"{mode} {elem} N_KICKS={kicks} control failed")

                # Shared reference (PHASE_REFERENCE=7).
                g7, r1_7, r2_7 = run_pair(mode, elem, kicks, phase_ref=7)
                lag = 0.5 * dt_c1_c2 if kicks == 0 else 0.0
                exp_from_t0 = sin_c2 * math.sqrt(1.0 - math.exp(-OMEGA * (t_c2 - lag) / Q))
                ratio = g7 / exp_from_shared
                print(
                    f"{mode} {elem} N_KICKS={kicks} shared (PHASE_REFERENCE=7): "
                    f"observed gain/V={g7:.6f} (ratio {ratio:.2f}x), "
                    f"expected(from shared fiducial)={exp_from_shared:.6f}, "
                    f"fill-from-t0={exp_from_t0:.6f}, T_REF=(R1={r1_7 * 1e6:.6f} us, R2={r2_7 * 1e6:.6f} us)"
                )
                if abs(g7) > 0.05 or r2_7 < 0.5 * T_ENTER:
                    defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

