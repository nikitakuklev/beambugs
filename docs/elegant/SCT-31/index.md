---
title: "SCT-31: IBSCATTER momentum changes shift arrival time in proportion to elapsed time"
hide:
  - toc
---

# SCT-31 — IBSCATTER momentum changes shift arrival time in proportion to elapsed time

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">extreme-regime</span> [?](../../methodology.md#tags) |
| Source | [`inflateEmittanceZ` update, ibs_tracking.c:786–793](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L786-L793)<br>[GPU longitudinal update, gpu_cuda_runtime.cu:21699–21704](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L21699-L21704)<br>[random-kick loop, ibs_tracking.c:539–546](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L539-L546)<br>[longitudinal coordinate definition, elegant.tex:550–557](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L550-L557) |

When IBSCATTER changes a particle's momentum p by Δp, it omits rescaling the longitudinal coordinate s = βct for the new speed βc, where t is arrival time and c is the speed of light. SMOOTH=1 adds only a half-segment path increment and SMOOTH=0 leaves s unchanged, shifting arrival time in proportion to elapsed time t instead of remaining time-translation invariant. For a 10 mₑc electron bunch (1.005 ps rms) given 2.000% momentum-spread growth over 3 m, a 100 µs delay increases the smooth rms shift from 9.955×10⁻¹⁶ s to 1.980×10⁻¹¹ s (2.069×10⁻¹⁰ s for SMOOTH=0). Scaling as Δp/(pγ²), with Lorentz factor γ, the error is small at high energy.

Run `python SCT-31.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-31.py"

    [Download SCT-31.py](SCT-31.py)

    ```python
    """SCT-31: IBSCATTER momentum changes shift arrival time in proportion to elapsed time

    When IBSCATTER changes a particle's momentum p by Δp, it omits rescaling the longitudinal
    coordinate s = βct for the new speed βc, where t is arrival time and c is the speed of light.
    SMOOTH=1 adds only a half-segment path increment and SMOOTH=0 leaves s unchanged, shifting arrival
    time in proportion to elapsed time t instead of remaining time-translation invariant. For a 10 mₑc
    electron bunch (1.005 ps rms) given 2.000% momentum-spread growth over 3 m, a 100 µs delay
    increases the smooth rms shift from 9.955×10⁻¹⁶ s to 1.980×10⁻¹¹ s (2.069×10⁻¹⁰ s for SMOOTH=0).
    Scaling as Δp/(pγ²), with Lorentz factor γ, the error is small at high energy.

    The script tracks a 256-particle electron bunch at momentum 10 mₑc through a 3 m drift line ending
    in an IBSCATTER element (serial and three-rank Pelegant with `--mpi`), with `FACTOR` set for a 2%
    longitudinal spread growth, for both `SMOOTH=1` and `SMOOTH=0`. It compares arrival-time shifts
    for initial beam time offsets of 0, 1 µs and 100 µs against time-translation invariance (the shift
    at offset 0) and against the exact unrescaled-s predictions `−(1 − β₀/β₁)(t₀ − D/2)` (smooth) and
    `−(1 − β₀/β₁)t₀` (random). `FACTOR=0` at the 100 µs offset serves as the control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    C = 299792458.0
    P0 = 10.0
    COUNT = 256
    OFFSETS = (0.0, 1e-6, 1e-4)  # s
    ATOL_SHIFT = 1e-17  # s


    def beta_of(p: np.ndarray) -> np.ndarray:
        return p / np.sqrt(1.0 + p * p)


    def make_beam(t_offset: float) -> dict[str, np.ndarray]:
        rng = np.random.default_rng(3101)
        s = rng.normal(size=(COUNT, 6))
        s -= s.mean(axis=0)
        s = np.linalg.qr(s)[0] * np.sqrt(COUNT)
        bx, by = 2.0, 2.0
        etax, etay = 0.5, 0.5
        ex, ey, sd, sz = 1e-7, 1e-7, 1e-3, 3e-4  # sz = 0.3 mm -> sigma_t ~ 1.005 ps
        d = sd * s[:, 5]
        return {
            "x": math.sqrt(ex * bx) * s[:, 0] + etax * d,
            "xp": math.sqrt(ex / bx) * s[:, 1],
            "y": math.sqrt(ey * by) * s[:, 2] + etay * d,
            "yp": math.sqrt(ey / by) * s[:, 3],
            "t": t_offset + sz / C * s[:, 4],
            "p": P0 * (1.0 + d),
        }


    def run_case(mode: str, t_offset: float, smooth: int, factor: float):
        lte = (
            "Q: CHARGE,TOTAL=1e-9\n"
            "D: DRIF,L=1.5\n"
            f"I: IBSCATTER,ISRING=0,BUNCHED_BEAM_MODE=0,SMOOTH={smooth},FORCE_MATCHED_TWISS=1,"
            f'FACTOR={factor!r},FILENAME="ibs.sdds"\n'
            "BL: LINE=(Q,D,D,I)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},"
            "output=out.sdds,random_number_seed=3101 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&twiss_output matched=0,beta_x=2,eta_x=0.5,beta_y=2,eta_y=0.5 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        outs = ("out.sdds",) if factor == 0 else ("out.sdds", "ibs.sdds")
        res = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": make_beam(t_offset)}, outputs=outs)
        out = particles(res["out.sdds"])
        if len(out["p"]) != COUNT:
            sys.exit(f"{mode}: particle loss")
        dt_seg = float(res["ibs.sdds"]["dt"].data[0]) if factor > 0 else 0.0
        gz = float(res["ibs.sdds"]["zGrowthRate"].data[0]) if factor > 0 else 0.0
        return out, dt_seg, gz


    def main() -> None:
        # Calibrate FACTOR for 2% longitudinal spread growth (dT * G_z = 0.02).
        _, dt_seg, gz_unit = run_case("serial", 0.0, 1, 1.0)
        factor = 0.02 / (dt_seg * gz_unit)
        defect = False

        for mode in modes():
            # Control: FACTOR=0 is time-translation invariant.
            ref0, _, _ = run_case(mode, 0.0, 1, 0.0)
            ref_big, _, _ = run_case(mode, OFFSETS[-1], 1, 0.0)
            ctrl_err = float(np.max(np.abs((ref_big["t"] - OFFSETS[-1]) - ref0["t"])))
            if ctrl_err > 1e-18 or not np.allclose(ref_big["p"], ref0["p"], rtol=0, atol=1e-15):
                sys.exit(f"{mode} FACTOR=0 control broke time translation: err={ctrl_err}")
            print(
                f"{mode} FACTOR=0 control (offset 1e-4 s vs 0): "
                f"max|dt_shift| observed={ctrl_err:.4g} s expected=0"
            )

            for smooth in (1, 0):
                label = "SMOOTH=1" if smooth else "SMOOTH=0"
                out0, dur, _ = run_case(mode, 0.0, smooth, factor)
                # Time shift caused by IBSCATTER at each offset: t_out(offset) - t_ref(offset).
                dt0 = out0["t"] - ref0["t"]
                b0 = beta_of(ref0["p"])
                b1_0 = beta_of(out0["p"])
                # Physical half-segment shift at t0 = dur is -(1 - b0/b1)*(dur/2).
                half_seg_rms = float(np.sqrt(np.mean(((1.0 - b0 / b1_0) * (dur / 2.0)) ** 2)))
                for offset in OFFSETS:
                    ref_o, _, _ = run_case(mode, offset, 1, 0.0)
                    out_o, _, _ = run_case(mode, offset, smooth, factor)
                    dt_o = out_o["t"] - ref_o["t"]
                    b0_o = beta_of(ref_o["p"])
                    b1_o = beta_of(out_o["p"])
                    t_pre = ref_o["t"]
                    # Unrescaled-s model:
                    # SMOOTH=1: s1 = s0 + (b1-b0)*c*dur/2 -> dt = -(1 - b0/b1)*(t_pre - dur/2)
                    # SMOOTH=0: s1 = s0                   -> dt = -(1 - b0/b1)*t_pre
                    pred = -(1.0 - b0_o / b1_o) * (t_pre - dur / 2.0 if smooth else t_pre)
                    rms_obs = float(np.sqrt(np.mean(dt_o**2)))
                    rms_diff_from_0 = float(np.sqrt(np.mean((dt_o - dt0) ** 2)))
                    fit_err = float(np.max(np.abs(dt_o - pred)))
                    expected_rms = half_seg_rms if smooth else 0.0
                    print(
                        f"{mode} {label} offset={offset:g} s: "
                        f"rms(dt) observed={rms_obs:.6g} s expected={expected_rms:.6g} s "
                        f"rms(dt - dt_0)={rms_diff_from_0:.6g} s (unrescaled-s fit max err={fit_err:.3g} s)"
                    )
                    if offset > 0:
                        shifted = rms_diff_from_0 > 1e-13
                        if shifted and fit_err > 1e-17:
                            sys.exit(
                                f"{mode} {label} offset={offset:g}: shift does not follow unrescaled-s formula "
                                f"(max err={fit_err})"
                            )
                        defect |= shifted

        print(
            "comparison: FACTOR=0 translation control atol=1e-18 s; "
            "defect if rms(dt(offset) - dt(0)) > 1e-13 s"
        )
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

