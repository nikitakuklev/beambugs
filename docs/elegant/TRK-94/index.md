---
title: "TRK-94: CCBEND with FRINGEMODEL=1 and LGBEND lose every linear fringe term when the I1 integral is zero or tiny"
hide:
  - toc
---

# TRK-94 — CCBEND with FRINGEMODEL=1 and LGBEND lose every linear fringe term when the I1 integral is zero or tiny

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`verticalRbendFringe`, src/ccbend.c:1599–1616](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1599-L1616)<br>[`lgbendFringe`, src/lgbend.c:1032–1049](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L1032-L1049)<br>[`FRINGEMODEL=1`, doc/ccbend.tex:58–63](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ccbend.tex#L58-L63)<br>[`ccbend_param`, src/track_data.c:3800–3819](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3800-L3819)<br>[`LGBEND` configuration, doc/lgbend.tex:8–13](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L8-L13) |

In `CCBEND` (`FRINGEMODEL=1`) and `LGBEND`, the linear fringe update clamps the quadrupole-integral argument from I₁ to 10⁻²⁰, where `exp` rounds to 1 and every (eᵗ − 1)/t factor evaluates to zero instead of 1. All linear and zeroth-order fringe terms vanish for |I₁| ≤ 10⁻¹⁶, including the pure-dipole default I₁ = 0, and lose accuracy at tiny values (0.5733% low at I₁ = 10⁻¹⁴). In a 0.6000 m, 0.2000 rad rectangular bend, a 2000 mₑc electron at y = 1.000 mm exits with vertical slope y′ = 0 instead of −66.22 µrad, and K₀ = 1.000×10⁻⁴ gives zero horizontal shift instead of −200.0 µm. Hard-edge theory, `CSBEND` and I₁ = 10⁻⁹ controls establish the expected kicks.

Run `python TRK-94.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-94.py"

    [Download TRK-94.py](TRK-94.py)

    ```python
    """TRK-94: CCBEND with FRINGEMODEL=1 and LGBEND lose every linear fringe term when the I1 integral is zero or tiny

    In `CCBEND` (`FRINGEMODEL=1`) and `LGBEND`, the linear fringe update clamps the quadrupole-integral argument from I₁ to 10⁻²⁰, where `exp` rounds to 1 and every (eᵗ − 1)/t factor evaluates to zero instead of 1. All linear and zeroth-order fringe terms vanish for |I₁| ≤ 10⁻¹⁶, including the pure-dipole default I₁ = 0, and lose accuracy at tiny values (0.5733% low at I₁ = 10⁻¹⁴). In a 0.6000 m, 0.2000 rad rectangular bend, a 2000 mₑc electron at y = 1.000 mm exits with vertical slope y′ = 0 instead of −66.22 µrad, and K₀ = 1.000×10⁻⁴ gives zero horizontal shift instead of −200.0 µm. Hard-edge theory, `CSBEND` and I₁ = 10⁻⁹ controls establish the expected kicks.

    The script tracks six electrons through a 0.6 m, ±0.2 rad rectangular dipole in `CCBEND` (`FRINGEMODEL=1`) and a single-segment `LGBEND`, comparing vertical edge focusing against the analytic thin-edge formula −k y (2 − k L) and a hard-edge `CSBEND` control. It sweeps I₁ from 0 through 10⁻¹⁶, 10⁻¹⁴, 10⁻¹² and 10⁻⁹, checks both bend signs and default `EDGE_ORDER=3` with fits enabled, and tests the horizontal shift from nonzero `FRINGE1K0` and `FRINGE2K0`.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0  # reference momentum, units of m_e c
    LENGTH = 0.6  # arc length, m
    ANGLE = 0.2  # bend angle, rad
    Y0 = 1.0e-3  # initial vertical offset, m
    K0_TEST = 1.0e-4  # entrance/exit K0 integral test value
    N_PART = 6
    CONTROL_TOL = 2e-8  # hard-edge analytic vs thin-edge + finite-slice tracking
    DEFECT_TOL = 1e-6  # missing linear fringe kick (~66 urad)


    def make_beam() -> dict[str, np.ndarray]:
        """Six electrons at reference momentum; ray 0 has y = +1 mm, ray 1 has y = -1 mm."""
        return {
            "x": np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            "xp": np.zeros(N_PART),
            "y": np.array([Y0, -Y0, 2.0 * Y0, -2.0 * Y0, 0.5 * Y0, 0.0]),
            "yp": np.zeros(N_PART),
            "t": np.zeros(N_PART),
            "p": np.full(N_PART, P0),
            "particleID": np.arange(1, N_PART + 1),
        }


    def analytic_hard_edge_yp(y0: float) -> float:
        """Thin-edge linear vertical slope for a rectangular pure dipole (E1 = E2 = ANGLE / 2).

        Each rectangular face has focal strength k = tan(theta/2) / rho with rho = L / theta.
        Through entrance kick -> arc drift L -> exit kick:
          y1' = -k * y0,  y2 = y0 * (1 - k * L),  y2' = y1' - k * y2 = -k * y0 * (2 - k * L).
        """
        rho = LENGTH / ANGLE
        k = math.tan(ANGLE / 2.0) / rho
        return -k * y0 * (2.0 - k * LENGTH)


    def run_ccbend(
        mode: str,
        beam: dict[str, np.ndarray],
        *,
        angle: float = ANGLE,
        i1: float = 0.0,
        k0: float = 0.0,
        edge_order: int = 1,
        optimize: int = 0,
    ) -> dict[str, np.ndarray]:
        lte = (
            f"B: CCBEND,L={LENGTH},ANGLE={angle},K1=0,N_SLICES=64,INTEGRATION_ORDER=6,"
            f"FRINGEMODEL=1,EDGE_ORDER={edge_order},"
            f"OPTIMIZE_FSE={optimize},OPTIMIZE_DX={optimize},REFERENCE_CORRECTION={optimize},"
            f"FRINGE1I1={i1:.17g},FRINGE2I1={i1:.17g},"
            f"FRINGE1K0={k0:.17g},FRINGE2K0={k0:.17g}\n"
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        return particles(run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"])


    def run_csbend_control(mode: str, beam: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        e = ANGLE / 2.0
        lte = (
            f"B: CSBEND,L={LENGTH},ANGLE={ANGLE},E1={e},E2={e},K1=0,"
            "N_SLICES=64,INTEGRATION_ORDER=6,EDGE1_EFFECTS=1,EDGE2_EFFECTS=1,HGAP=0\n"
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        return particles(run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"])


    def lgbend_config(i1: float = 0.0, k0: float = 0.0) -> str:
        """Single-segment rectangular uniform dipole LGBEND configuration."""
        rho = LENGTH / ANGLE
        half = ANGLE / 2.0
        chord = 2.0 * rho * math.sin(half)
        params = {
            "LONGIT_L": chord,
            "ANGLE": ANGLE,
            "ENTRY_X": 0.0,
            "ENTRY_ANGLE": half,
            "EXIT_X": 0.0,
            "EXIT_ANGLE": -half,
            "K1": 0.0,
            "K2": 0.0,
            "PREDRIFT": 0.0,
            "POSTDRIFT": 0.0,
            "ZEntry": 0.0,
            "XEntry": 0.0,
            "ZExit": chord,
            "XExit": 0.0,
            "ZVertex": chord / 2.0,
            "XVertex": chord / 2.0 * math.tan(half),
            "FRINGE1I1": i1,
            "FRINGE2I1": i1,
            "FRINGE1K0": k0,
            "FRINGE2K0": k0,
        }
        body = "".join(f"{k} {v:.17g}\n" for k, v in params.items())
        return (
            "SDDS1\n"
            "&column name=ParameterName, type=string &end\n"
            "&column name=ParameterValue, type=double &end\n"
            "&data mode=ascii &end\n"
            f"{len(params)}\n{body}"
        )


    def run_lgbend(
        mode: str, beam: dict[str, np.ndarray], *, i1: float = 0.0, k0: float = 0.0, edge_order: int = 1
    ) -> dict[str, np.ndarray]:
        lte = (
            'B: LGBEND,CONFIGURATION="bend.sdds",N_SLICES=64,INTEGRATION_ORDER=6,'
            f"OPTIMIZE_FSE=0,EDGE_ORDER={edge_order}\n"
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        files = {"lattice.lte": lte, "run.ele": ele, "bend.sdds": lgbend_config(i1=i1, k0=k0)}
        return particles(run(files, mode, {"beam.sdds": beam})["out.sdds"])


    def main() -> None:
        beam = make_beam()
        expected_yp = analytic_hard_edge_yp(Y0)
        # In the limit I1 -> 0, each edge shifts x in the magnet frame by dispX = -sec(alpha)*K0;
        # projected through the entrance/exit plane rotations (cos(alpha)) the two edges shift exit x
        # by roughly -2 * K0 (exact linear transport through the bend gives the I1=1e-9 reference).
        failures: list[bool] = []

        for mode in modes():
            # Independent CSBEND hard-edge control.
            cs = run_csbend_control(mode, beam)
            cs_yp = float(cs["yp"][0])
            if abs(cs_yp - expected_yp) > CONTROL_TOL:
                sys.exit(f"{mode}: CSBEND control yp={cs_yp:.10g} disagrees with analytic {expected_yp:.10g}")
            print(
                f"{mode} CSBEND hard-edge control (y=1mm): yp={cs_yp:.10g} "
                f"expected={expected_yp:.10g} (-k*y*(2-k*L))"
            )

            # CCBEND FRINGEMODEL=1 at I1=0: both bend signs, EDGE_ORDER 1 & 3, fits off & default.
            for label, angle_v, edge_ord, opt_v in (
                ("CCBEND +angle EDGE_ORDER=1 fits=0 I1=0", ANGLE, 1, 0),
                ("CCBEND -angle EDGE_ORDER=1 fits=0 I1=0", -ANGLE, 1, 0),
                ("CCBEND +angle EDGE_ORDER=3 fits=1 I1=0", ANGLE, 3, 1),
            ):
                out = run_ccbend(mode, beam, angle=angle_v, i1=0.0, edge_order=edge_ord, optimize=opt_v)
                yp_obs = float(out["yp"][0])
                err = abs(yp_obs - expected_yp)
                failures.append(err > DEFECT_TOL)
                print(
                    f"{mode} {label}: yp={yp_obs:.6g} expected={expected_yp:.10g} "
                    f"(|err|={err:.4g})"
                )

            # Small nonzero I1 sweep: exact loss at <= 1e-16, cancellation at 1e-14, recovery at 1e-9.
            sweep_vals = {}
            for i1 in (1e-16, 1e-14, 1e-12, 1e-9):
                yp_i1 = float(run_ccbend(mode, beam, i1=i1, edge_order=1, optimize=0)["yp"][0])
                sweep_vals[i1] = yp_i1
            if abs(sweep_vals[1e-9] - expected_yp) > CONTROL_TOL:
                sys.exit(f"{mode}: CCBEND I1=1e-9 control failed: {sweep_vals[1e-9]:.10g}")
            failures.append(abs(sweep_vals[1e-16] - expected_yp) > DEFECT_TOL)
            failures.append(abs(sweep_vals[1e-14] - expected_yp) > 1e-7)
            print(
                f"{mode} CCBEND I1 sweep (yp, expected {expected_yp:.10g}): "
                + ", ".join(f"I1={k:g}->{v:.8g}" for k, v in sweep_vals.items())
            )

            # Nonzero K0 displacement term also vanishes at I1=0.
            x_k0_zero = float(run_ccbend(mode, beam, i1=0.0, k0=K0_TEST)["x"][5])
            x_k0_ref = float(run_ccbend(mode, beam, i1=1e-9, k0=K0_TEST)["x"][5])
            x_k0_off = float(run_ccbend(mode, beam, i1=0.0, k0=0.0)["x"][5])
            k0_shift_zero = x_k0_zero - x_k0_off
            k0_shift_ref = x_k0_ref - x_k0_off
            failures.append(abs(k0_shift_zero - k0_shift_ref) > 1e-5)
            print(
                f"{mode} CCBEND FRINGE1K0=FRINGE2K0={K0_TEST:g} (on-axis delta_x): "
                f"at I1=0 delta_x={k0_shift_zero:.6g} m vs at I1=1e-9 delta_x={k0_shift_ref:.10g} m"
            )

            # LGBEND single-segment rectangular dipole: I1=0 vs I1=1e-9.
            lg_zero = float(run_lgbend(mode, beam, i1=0.0, edge_order=1)["yp"][0])
            lg_ref = float(run_lgbend(mode, beam, i1=1e-9, edge_order=1)["yp"][0])
            if abs(lg_ref - expected_yp) > CONTROL_TOL:
                sys.exit(f"{mode}: LGBEND I1=1e-9 control failed: {lg_ref:.10g}")
            failures.append(abs(lg_zero - expected_yp) > DEFECT_TOL)
            print(
                f"{mode} LGBEND EDGE_ORDER=1 (y=1mm): I1=0 yp={lg_zero:.6g}, "
                f"I1=1e-9 yp={lg_ref:.10g}, expected={expected_yp:.10g}"
            )

        verdict(any(failures))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

