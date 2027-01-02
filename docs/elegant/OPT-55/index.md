---
title: "OPT-55: KQUSE third-order matrix terms proportional to K2² are wrong in the coupled x–y coefficients"
hide:
  - toc
---

# OPT-55 — KQUSE third-order matrix terms proportional to K2² are wrong in the coupled x–y coefficients

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">known-limitation</span> <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`K1 > 0`, src/quad_matrix.c:940–1007](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L940-L1007)<br>[`K1 < 0`, src/quad_matrix.c:1092–1159](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L1092-L1159)<br>[`U[1][2][2][0]` (`K1 > 0`), src/quad_matrix.c:962](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L962)<br>[`U[3][2][0][0]` (`K1 > 0`), src/quad_matrix.c:992](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L992)<br>[`U[1][2][2][0]` (`K1 < 0`), src/quad_matrix.c:1114](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L1114)<br>[`U[3][2][0][0]` (`K1 < 0`), src/quad_matrix.c:1144](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L1144)<br>[`T_KQUSE`, src/compute_matrices.c:1759–1765](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1759-L1765)<br>[`bend_matrix`, src/bend_matrix.c:63–66](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/bend_matrix.c#L63-L66)<br>[third-order matrices, doc/elegant.tex:8564–8577](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8564-L8577) |

In third-order `KQUSE` matrices and zero-angle bends with quadrupole strength K₁ and sextupole strength K₂, the coupled transverse coefficients proportional to K₂² disagree with exact Lorentz integration and `KQUSE` kick tracking. For L = 0.3000 m, K₁ = 2.000 m⁻² and K₂ = 100.0 m⁻³, exact integration and tracking give U₂₃₃₁ = 26.06 m⁻³ (xy² coefficient of horizontal slope x′) and U₄₃₁₁ = 20.18 m⁻³ (x²y coefficient of vertical slope y′), while the analytic matrix writes 3.546 and −2.314 m⁻³. At K₁ = 0.01000 m⁻², both approach zero (0.01823 and −0.01215 m⁻³) while the K₁ → 0 sextupole limit K₂²L³/12 is 22.50 m⁻³. Pure uncoupled terms such as U₂₁₁₁ and all K₂ = 0 terms match tracking.

Run `python OPT-55.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-55.py"

    [Download OPT-55.py](OPT-55.py)

    ```python
    """OPT-55: KQUSE third-order matrix terms proportional to K2² are wrong in the coupled x–y coefficients

    In third-order `KQUSE` matrices and zero-angle bends with quadrupole strength K₁ and sextupole
    strength K₂, the coupled transverse coefficients proportional to K₂² disagree with exact
    Lorentz integration and `KQUSE` kick tracking. For L = 0.3000 m, K₁ = 2.000 m⁻² and K₂ = 100.0 m⁻³,
    exact integration and tracking give U₂₃₃₁ = 26.06 m⁻³ (xy² coefficient of horizontal slope x′) and
    U₄₃₁₁ = 20.18 m⁻³ (x²y coefficient of vertical slope y′), while the analytic matrix writes 3.546
    and −2.314 m⁻³. At K₁ = 0.01000 m⁻², both approach zero (0.01823 and −0.01215 m⁻³) while the
    K₁ → 0 sextupole limit K₂²L³/12 is 22.50 m⁻³. Pure uncoupled terms such as U₂₁₁₁ and all K₂ = 0
    terms match tracking.

    The script exports third-order `KQUSE` matrices via `matrix_output` for L = 0.3 m across
    (K₁, K₂) = (2, 100), (−2, 100), (0.01, 100) and (2, 10) in serial Elegant (and 3-rank Pelegant with
    `--mpi`), plus a zero-angle `SBEN` carrying the same K₁ and K₂, and compares the coupled coefficients
    U₂₃₃₁ and U₄₃₁₁ against exact Lorentz ODE integration and `KQUSE` 200-kick tracking. The uncoupled
    coefficient U₂₁₁₁, the K₂ = 0 `KQUSE` matrix, and the analytic `SEXT` K₁ = 0 limit serve as controls.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict
    from scipy.integrate import solve_ivp

    L = 0.3
    N_KICKS = 200
    FD_STEP = 2e-4
    RTOL_CTRL = 1e-4
    RTOL_DEFECT = 1e-3


    def run_matrix(mode: str, elem_def: str) -> dict[str, float]:
        ele = (
            "&run_setup lattice=lattice.lte, use_beamline=BL, p_central=1000, default_order=3 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&matrix_output SDDS_output=map.sdds, SDDS_output_order=3 &end\n"
            "&bunched_beam n_particles_per_bunch=12 &end\n"
            "&track &end\n"
        )
        out = run(
            {"lattice.lte": f"E: {elem_def}\nBL: LINE=(E)\n", "run.ele": ele},
            mode,
            outputs=("map.sdds",),
        )["map.sdds"]
        skip = {"ElementName", "ElementType", "ElementOccurence"}
        return {c.name: float(out[0, c.name][-1]) for c in out.columns if c.name not in skip}


    def lorentz_ode(k1: float, k2: float, z0: np.ndarray) -> np.ndarray:
        """Exact Lorentz integration through B_y/(B rho) = K1 x + K2/2 (x^2 - y^2), B_x/(B rho) = K1 y + K2 x y."""
        x0, xp0, y0, yp0 = (float(v) for v in z0)
        inv = 1.0 / np.sqrt(1.0 + xp0 * xp0 + yp0 * yp0)
        px0, py0 = xp0 * inv, yp0 * inv

        def rhs(_z: float, state: list[float]) -> list[float]:
            x, px, y, py = state
            pz = np.sqrt(1.0 - px * px - py * py)
            by = k1 * x + 0.5 * k2 * (x * x - y * y)
            bx = k1 * y + k2 * x * y
            return [px / pz, -by, py / pz, bx]

        sol = solve_ivp(rhs, (0.0, L), [x0, px0, y0, py0], method="DOP853", rtol=1e-13, atol=1e-15)
        x, px, y, py = (float(v) for v in sol.y[:, -1])
        pz = np.sqrt(1.0 - px * px - py * py)
        return np.array([x, px / pz, y, py / pz])


    def kquse_track_batch(mode: str, k1: float, k2: float, pts: np.ndarray) -> np.ndarray:
        """Track a batch of initial rays through KQUSE symplectic kick tracking (MATRIX_TRACKING=0)."""
        beam = {
            "x": pts[:, 0],
            "xp": pts[:, 1],
            "y": pts[:, 2],
            "yp": pts[:, 3],
            "t": np.zeros(len(pts)),
            "p": np.full(len(pts), 1000.0),
            "particleID": np.arange(1, len(pts) + 1, dtype=np.int32),
        }
        lte = (
            f"E: KQUSE,L={L!r},K1={k1!r},K2={k2!r},N_KICKS={N_KICKS},MATRIX_TRACKING=0\n"
            "BL: LINE=(E)\n"
        )
        ele = (
            "&run_setup lattice=lattice.lte, use_beamline=BL, p_central=1000, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=in.sdds &end\n"
            "&track &end\n"
        )
        out = particles(
            run({"lattice.lte": lte, "run.ele": ele}, mode, {"in.sdds": beam})["out.sdds"]
        )
        return np.column_stack([out["x"], out["xp"], out["y"], out["yp"]])


    def extract_u2111_u2331_u4311(eval_batch) -> tuple[float, float, float]:
        """Central finite-difference extraction of U2111 (x^3 -> x'), U2331 (x y^2 -> x'), U4311 (x^2 y -> y')."""
        h = FD_STEP
        pts: list[list[float]] = []
        # 0..3: x^3 stencil
        for mult in (-2, -1, 1, 2):
            pts.append([mult * h, 0.0, 0.0, 0.0])
        # 4..9: x * y^2 stencil (a=y, b=x)
        for sb in (1, -1):
            for sa in (1, 0, -1):
                pts.append([sb * h, 0.0, sa * h, 0.0])
        # 10..15: x^2 * y stencil (a=x, b=y)
        for sb in (1, -1):
            for sa in (1, 0, -1):
                pts.append([sa * h, 0.0, sb * h, 0.0])

        out = np.asarray(eval_batch(np.asarray(pts, float)), float)
        u2111 = (-0.5 * out[0, 1] + out[1, 1] - out[2, 1] + 0.5 * out[3, 1]) / (6.0 * h**3)
        w = np.array([1.0, -2.0, 1.0, -1.0, 2.0, -1.0]) / (4.0 * h**3)
        u2331 = float(np.dot(w, out[4:10, 1]))
        u4311 = float(np.dot(w, out[10:16, 3]))
        return float(u2111), u2331, u4311


    def main() -> None:
        defect = False
        sext_limit = 100.0**2 * L**3 / 12.0  # K2^2 L^3 / 12 = 22.5 m^-3 for K2=100, L=0.3
        cases = [
            (2.0, 100.0),
            (-2.0, 100.0),
            (0.01, 100.0),
            (2.0, 10.0),
        ]

        print(f"L={L} m; K1->0 sextupole limit K2^2 L^3 / 12 = {sext_limit:.6g} m^-3 (at K2=100)")
        for mode in modes():
            # Control 1: analytic SEXT matches the K1 -> 0 limit K2^2 L^3 / 12.
            m_sext = run_matrix(mode, f"SEXT,L={L!r},K2=100")
            print(
                f"{mode} control SEXT K2=100 (U2111, U2331, U4311): "
                f"observed=[{m_sext['U2111']:.6g}, {m_sext['U2331']:.6g}, {m_sext['U4311']:.6g}] "
                f"expected=[{sext_limit:.6g}, {sext_limit:.6g}, {sext_limit:.6g}] (K2^2 L^3 / 12)"
            )
            for name in ("U2111", "U2331", "U4311"):
                if not np.isclose(m_sext[name], sext_limit, rtol=1e-12, atol=0.0):
                    sys.exit(f"{mode}: SEXT control {name} disagrees with K2^2 L^3 / 12")

            # Control 2: KQUSE with K2=0 matches QUAD across all transverse cubic terms.
            m_k20 = run_matrix(mode, f"KQUSE,L={L!r},K1=2,K2=0")
            m_quad = run_matrix(mode, f"QUAD,L={L!r},K1=2")
            max_k20_diff = max(
                abs(m_k20[k] - m_quad[k])
                for k in m_k20
                if k.startswith("U") and k[1] in "1234"
            )
            print(f"{mode} control KQUSE(K2=0) vs QUAD max|U_transverse diff|={max_k20_diff:.3e} expected=0")
            if max_k20_diff > 1e-12:
                sys.exit(f"{mode}: KQUSE(K2=0) disagrees with QUAD ({max_k20_diff})")

            for k1, k2 in cases:
                m = run_matrix(mode, f"KQUSE,L={L!r},K1={k1!r},K2={k2!r}")
                ode_vals = extract_u2111_u2331_u4311(
                    lambda pts, k1_=k1, k2_=k2: [lorentz_ode(k1_, k2_, p) for p in pts]
                )
                trk_vals = extract_u2111_u2331_u4311(
                    lambda pts, k1_=k1, k2_=k2, m_=mode: kquse_track_batch(m_, k1_, k2_, pts)
                )
                # Control 3: KQUSE kick tracking agrees with independent Lorentz ODE on all three terms.
                if not np.allclose(trk_vals, ode_vals, rtol=RTOL_CTRL, atol=1e-6):
                    sys.exit(f"{mode} K1={k1} K2={k2}: KQUSE tracking disagrees with Lorentz ODE")
                # Control 4: uncoupled U2111 in KQUSE matrix matches ODE and tracking.
                if not np.isclose(m["U2111"], ode_vals[0], rtol=RTOL_CTRL, atol=1e-6):
                    sys.exit(f"{mode} K1={k1} K2={k2}: uncoupled U2111 control disagrees")

                print(
                    f"{mode} KQUSE K1={k1:g} K2={k2:g}: "
                    f"U2111(ctrl)={m['U2111']:.6g} (ode={ode_vals[0]:.6g}); "
                    f"U2331 observed={m['U2331']:.6g} expected={ode_vals[1]:.6g} (trk={trk_vals[1]:.6g}); "
                    f"U4311 observed={m['U4311']:.6g} expected={ode_vals[2]:.6g} (trk={trk_vals[2]:.6g})"
                )
                defect |= not np.isclose(m["U2331"], ode_vals[1], rtol=RTOL_DEFECT, atol=0.0)
                defect |= not np.isclose(m["U4311"], ode_vals[2], rtol=RTOL_DEFECT, atol=0.0)

            # Zero-angle SBEN with K1 and K2 routes through quse_matrix (bend_matrix.c:65).
            m_sben = run_matrix(mode, f"SBEN,L={L!r},ANGLE=0,K1=2,K2=100")
            ode_pos = extract_u2111_u2331_u4311(lambda pts: [lorentz_ode(2.0, 100.0, p) for p in pts])
            print(
                f"{mode} SBEN ANGLE=0 K1=2 K2=100: "
                f"U2331 observed={m_sben['U2331']:.6g} expected={ode_pos[1]:.6g}; "
                f"U4311 observed={m_sben['U4311']:.6g} expected={ode_pos[2]:.6g}"
            )
            defect |= not np.isclose(m_sben["U2331"], ode_pos[1], rtol=RTOL_DEFECT, atol=0.0)
            defect |= not np.isclose(m_sben["U4311"], ode_pos[2], rtol=RTOL_DEFECT, atol=0.0)

        print(
            f"comparison: tracking/U2111 controls rtol={RTOL_CTRL:g}; "
            f"defect if U2331 or U4311 misses exact Lorentz oracle by >{RTOL_DEFECT:g} relative"
        )
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

