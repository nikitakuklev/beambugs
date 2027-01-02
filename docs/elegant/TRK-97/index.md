---
title: "TRK-97: CCBEND backtracking doubles the HGAP*FINT edge correction instead of undoing it"
hide:
  - toc
---

# TRK-97 — CCBEND backtracking doubles the HGAP*FINT edge correction instead of undoing it

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [`modify_for_backtracking`, src/get_beamline.c:2171–2198](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2171-L2198)<br>[`rho0` sign flip, src/ccbend.c:522–534](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L522-L534)<br>[`gK` sign flip, src/ccbend.c:547–553](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L547-L553)<br>[model-0 fringe kick, src/ccbend.c:1526–1543](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L1526-L1543)<br>[`CCBEND` flags, src/track_data.c:4300](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4300)<br>[`back_tracking`, doc/elegant.tex:7565–7569](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7565-L7569)<br>[2020.1.1 release note, doc/elegant.tex:12977–12978](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L12977-L12978) |

During native backtracking (`back_tracking=1`), `CCBEND` negates the soft-edge parameter gK = 2 `FINT` `HGAP` for negative length, although the `FRINGEMODEL=0` vertical kick sin(α)/ρ₀ (edge angle α, bending radius ρ₀) already reverses sign through ρ₀. Forward-then-backward tracking cancels the hard-edge kick while doubling the soft-edge shift instead of inverting it. Through a 0.6000 m, ±0.2000 rad `CCBEND` with half-gap `HGAP` = 20.00 mm, `FINT1` = `FINT2` = 0.5000 and automatic fits disabled, a 2000 mₑc electron at vertical offset y = 1.000 mm returns with Δy = −2.630 µm and Δy′ = +8.757 µrad instead of zero. Inverse transport, `HGAP=0`, `FRINGEMODEL=1` and `CSBEND` controls establish the expected round trip.

Run `python TRK-97.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-97.py"

    [Download TRK-97.py](TRK-97.py)

    ```python
    """TRK-97: CCBEND backtracking doubles the HGAP*FINT edge correction instead of undoing it

    During native backtracking (`back_tracking=1`), `CCBEND` negates the soft-edge parameter gK = 2 `FINT` `HGAP` for negative length, although the `FRINGEMODEL=0` vertical kick sin(α)/ρ₀ (edge angle α, bending radius ρ₀) already reverses sign through ρ₀. Forward-then-backward tracking cancels the hard-edge kick while doubling the soft-edge shift instead of inverting it. Through a 0.6000 m, ±0.2000 rad `CCBEND` with half-gap `HGAP` = 20.00 mm, `FINT1` = `FINT2` = 0.5000 and automatic fits disabled, a 2000 mₑc electron at vertical offset y = 1.000 mm returns with Δy = −2.630 µm and Δy′ = +8.757 µrad instead of zero. Inverse transport, `HGAP=0`, `FRINGEMODEL=1` and `CSBEND` controls establish the expected round trip.

    The script tracks six electrons forward and then natively backward (`back_tracking=1`) through a 0.6 m, ±0.2 rad `CCBEND` with automatic fits off, `FRINGEMODEL=0`, `HGAP=0.02` m and equal or unequal `FINT1`/`FINT2`, comparing the round-trip vertical residuals against zero and against the exact plane-switched linear transfer matrix for doubled gK. It checks `HGAP=0`, `FRINGEMODEL=1` (with `I1=1e-9`) and a `CSBEND` with the same `HGAP` and `FINT` as inverse-transport controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0  # reference momentum, units of m_e c
    LENGTH = 0.6  # arc length, m
    ANGLE = 0.2  # bend angle magnitude, rad
    HGAP = 0.02  # half-gap, m
    FINT = 0.5  # edge fringe integral
    Y0 = 1.0e-3  # initial vertical offset, m
    N_PART = 6
    INVERSE_TOL = 1e-12
    DEFECT_TOL = 1e-7


    def make_beam() -> dict[str, np.ndarray]:
        """Six electrons; ray 0 has y = +1 mm, ray 1 has y = -1 mm, ray 5 is on-axis midplane."""
        return {
            "x": np.zeros(N_PART),
            "xp": np.zeros(N_PART),
            "y": np.array([Y0, -Y0, 2.0 * Y0, -2.0 * Y0, Y0, 0.0]),
            "yp": np.zeros(N_PART),
            "t": np.zeros(N_PART),
            "p": P0 * np.array([1.0, 1.0, 1.0, 1.0, 1.02, 1.0]),
            "particleID": np.arange(1, N_PART + 1),
        }


    def roundtrip_matrix_prediction(y0: float, fint1: float, fint2: float) -> tuple[float, float]:
        """Exact linear thin-edge + arc-drift round-trip prediction for negated gK during backtracking.

        Forward pass (rho0 > 0, gK > 0):
          psi_k = (2 * fint_k * hgap / rho) / cos(alpha) * (1 + sin(alpha)^2)
          c_fwd_k = sin(alpha - psi_k) / rho
        Backward pass (rho0_bt = -rho, gK_bt = -gK, reversed edge order):
          c_bt_k = -sin(alpha + psi_k) / rho
        Composing M_edge(c_bt_1) M_drift(-L) M_edge(c_bt_2) M_edge(c_fwd_2) M_drift(L) M_edge(c_fwd_1)
        on [y0, 0]^T gives the exact linear residual [y_rt - y0, yp_rt].
        """
        rho = LENGTH / ANGLE
        alpha = ANGLE / 2.0
        factor = (1.0 + math.sin(alpha) ** 2) / (rho * math.cos(alpha))
        psi1 = 2.0 * fint1 * HGAP * factor
        psi2 = 2.0 * fint2 * HGAP * factor

        def edge(c: float) -> np.ndarray:
            # switchRbendPlane scales y' by 1/cos(alpha) entering the magnet frame and by cos(alpha)
            # leaving it, so the laboratory-frame vertical kick is c * cos(alpha).
            return np.array([[1.0, 0.0], [-c * math.cos(alpha), 1.0]])

        def drift(dist: float) -> np.ndarray:
            return np.array([[1.0, dist], [0.0, 1.0]])

        m_fwd = edge(math.sin(alpha - psi2) / rho) @ drift(LENGTH) @ edge(math.sin(alpha - psi1) / rho)
        m_bt = (
            edge(-math.sin(alpha + psi1) / rho)
            @ drift(-LENGTH)
            @ edge(-math.sin(alpha + psi2) / rho)
        )
        vec = m_bt @ (m_fwd @ np.array([y0, 0.0]))
        return float(vec[0] - y0), float(vec[1])


    def track_once(mode: str, lte: str, beam: dict[str, np.ndarray], *, reverse: bool) -> dict[str, np.ndarray]:
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, "
            f"back_tracking={int(reverse)}, default_order=1, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        return particles(run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"])


    def roundtrip(mode: str, lte: str, beam: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        fwd = track_once(mode, lte, beam, reverse=False)
        fwd_in = {k: fwd[k] for k in ("x", "xp", "y", "yp", "t", "p", "particleID")}
        return track_once(mode, lte, fwd_in, reverse=True)


    def ccbend_lte(
        *,
        angle: float = ANGLE,
        hgap: float = HGAP,
        fint1: float = FINT,
        fint2: float = FINT,
        fringe_model: int = 0,
        edge_order: int = 3,
        i1: float = 0.0,
    ) -> str:
        return (
            f"B: CCBEND,L={LENGTH},ANGLE={angle},K1=0,N_SLICES=64,INTEGRATION_ORDER=6,"
            "OPTIMIZE_FSE=0,OPTIMIZE_DX=0,REFERENCE_CORRECTION=0,"
            f"FRINGEMODEL={fringe_model},EDGE_ORDER={edge_order},"
            f"HGAP={hgap:.17g},FINT1={fint1:.17g},FINT2={fint2:.17g},"
            f"FRINGE1I1={i1:.17g},FRINGE2I1={i1:.17g}\n"
            "BL: LINE=(B)\n"
        )


    def csbend_lte() -> str:
        e = ANGLE / 2.0
        return (
            f"B: CSBEND,L={LENGTH},ANGLE={ANGLE},E1={e},E2={e},K1=0,"
            f"N_SLICES=64,INTEGRATION_ORDER=6,EDGE1_EFFECTS=1,EDGE2_EFFECTS=1,"
            f"HGAP={HGAP:.17g},FINT={FINT:.17g}\n"
            "BL: LINE=(B)\n"
        )


    def main() -> None:
        beam = make_beam()
        dy_pred, dyp_pred = roundtrip_matrix_prediction(Y0, FINT, FINT)
        failures: list[bool] = []

        for mode in modes():
            # Controls: HGAP=0, FRINGEMODEL=1 (ignores HGAP*FINT), and CSBEND with same HGAP*FINT.
            for label, lte, tol in (
                ("CCBEND HGAP=0", ccbend_lte(hgap=0.0), INVERSE_TOL),
                ("CCBEND FRINGEMODEL=1 (I1=1e-9)", ccbend_lte(fringe_model=1, i1=1e-9), 1e-11),
                ("CSBEND HGAP=20mm FINT=0.5", csbend_lte(), INVERSE_TOL),
            ):
                rt = roundtrip(mode, lte, beam)
                err = float(
                    max(np.max(np.abs(rt["y"] - beam["y"])), np.max(np.abs(rt["yp"] - beam["yp"])))
                )
                if err > tol:
                    sys.exit(f"{mode}: control {label} failed inverse check: err={err:.4g}")
                print(f"{mode} control {label}: max vertical roundtrip err={err:.4g} (expected 0)")

            # Principal cases: CCBEND FRINGEMODEL=0 with HGAP=20 mm, FINT1=FINT2=0.5 (+ and - angle),
            # plus unequal FINT1=0.5, FINT2=0.3.
            for label, angle_v, fint1_v, fint2_v in (
                ("CCBEND +ANGLE HGAP=20mm FINT=0.5", +ANGLE, FINT, FINT),
                ("CCBEND -ANGLE HGAP=20mm FINT=0.5", -ANGLE, FINT, FINT),
                ("CCBEND +ANGLE HGAP=20mm FINT1=0.5 FINT2=0.3", +ANGLE, 0.5, 0.3),
            ):
                rt = roundtrip(mode, ccbend_lte(angle=angle_v, fint1=fint1_v, fint2=fint2_v), beam)
                dy = float(rt["y"][0] - beam["y"][0])
                dyp = float(rt["yp"][0] - beam["yp"][0])
                max_err = max(abs(dy), abs(dyp))
                failures.append(max_err > DEFECT_TOL)
                p_dy, p_dyp = roundtrip_matrix_prediction(Y0, fint1_v, fint2_v)
                print(
                    f"{mode} {label} (y0=1mm): "
                    f"dy={dy * 1e6:.6g} um, dyp={dyp * 1e6:.6g} urad "
                    f"(expected 0, 0; doubled-gK linear model dy={p_dy * 1e6:.6g} um, dyp={p_dyp * 1e6:.6g} urad)"
                )

        print(f"analytic linear doubled-gK prediction (FINT=0.5): dy={dy_pred * 1e6:.6g} um, dyp={dyp_pred * 1e6:.6g} urad")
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

