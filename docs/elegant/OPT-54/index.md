---
title: "OPT-54: Third-order QUAD and KQUSE matrices have no cubic path-length terms"
hide:
  - toc
---

# OPT-54 — Third-order QUAD and KQUSE matrices have no cubic path-length terms

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`K1 > 0` cubic block, src/quad_matrix.c:152–202](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L152-L202)<br>[`K1 < 0` cubic block, src/quad_matrix.c:249–299](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L249-L299)<br>[`K1 > 0` cubic block, src/quad_matrix.c:938–1008](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L938-L1008)<br>[`K1 < 0` cubic block, src/quad_matrix.c:1090–1160](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L1090-L1160)<br>[`sextupole_matrix` `U[4]` assignments, src/compute_matrices.c:771–779](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L771-L779)<br>[third-order matrices, doc/elegant.tex:8564–8577](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8564-L8577) |

Elegant's third-order analytic matrices for `QUAD` and `KQUSE` leave all 56 cubic path-length coefficients `U5jkl` equal to zero, although the manual lists quadrupoles among the elements with third-order matrices. Exact hard-edge transport yields six nonzero chromatic path-length terms proportional to δ, the relative momentum offset, and `KQUSE` with nonzero sextupole strength K₂ also has geometric cubic path-length terms. For length L = 0.5000 m and strength K₁ = 0.6000 m⁻², exact transport gives U₅₆₁₁ = −0.01434 m⁻¹, U₅₆₂₁ = 0.06772, U₅₆₂₂ = 0.01177 m, U₅₆₃₃ = −0.01569 m⁻¹, U₅₆₄₃ = −0.08273 and U₅₆₄₄ = −0.01327 m, whereas `QUAD` and `KQUSE` write zero. Second-order path terms, tracking-derived `KQUAD` matrices and analytic `SEXT` cubic path terms are populated accurately.

Run `python OPT-54.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-54.py"

    [Download OPT-54.py](OPT-54.py)

    ```python
    """OPT-54: Third-order QUAD and KQUSE matrices have no cubic path-length terms

    Elegant's third-order analytic matrices for `QUAD` and `KQUSE` leave all 56 cubic path-length
    coefficients `U5jkl` equal to zero, although the manual lists quadrupoles among the elements with
    third-order matrices. Exact hard-edge transport yields six nonzero chromatic path-length terms
    proportional to δ, the relative momentum offset, and `KQUSE` with nonzero sextupole strength K₂
    also has geometric cubic path-length terms. For length L = 0.5000 m and strength K₁ = 0.6000 m⁻²,
    exact transport gives U₅₆₁₁ = −0.01434 m⁻¹, U₅₆₂₁ = 0.06772, U₅₆₂₂ = 0.01177 m, U₅₆₃₃ = −0.01569 m⁻¹,
    U₅₆₄₃ = −0.08273 and U₅₆₄₄ = −0.01327 m, whereas `QUAD` and `KQUSE` write zero. Second-order path
    terms, tracking-derived `KQUAD` matrices and analytic `SEXT` cubic path terms are populated
    accurately.

    The script exports third-order maps via `matrix_output` for `QUAD` (K₁ = ±0.6 m⁻²) and `KQUSE`
    (K₁ = ±0.6 m⁻², K₂ = 0 and 3 m⁻³) in serial Elegant (and 3-rank Pelegant with `--mpi`) and compares
    all 56 `U5jkl` path-length coefficients with exact hard-edge chromatic derivatives and Lorentz ODE
    finite differences. Second-order `T5jk` coefficients of the same elements, a tracking-derived
    `KQUAD` third-order matrix, and an analytic `SEXT` third-order matrix serve as controls.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, run, verdict
    from scipy.integrate import solve_ivp

    L = 0.5
    K1 = 0.6
    K2 = 3.0
    T5_NAMES = ("T511", "T521", "T522", "T533", "T543", "T544")
    U5_CHROM_NAMES = ("U5611", "U5621", "U5622", "U5633", "U5643", "U5644")
    RTOL_CTRL = 1e-12
    RTOL_KQUAD = 1e-3
    RTOL_DEFECT = 1e-6


    def run_matrix(mode: str, elem_def: str, step_factor: float = 1.0) -> dict[str, float]:
        gs = (
            f"&global_settings tracking_matrix_step_factor={step_factor!r} &end\n"
            if step_factor != 1.0
            else ""
        )
        ele = (
            gs
            + "&run_setup lattice=lattice.lte, use_beamline=BL, p_central=1000, default_order=3 &end\n"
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


    def exact_quad_t5(k1: float, length: float, delta: complex = 0.0) -> np.ndarray:
        """Exact quadratic path-length coefficients T5jk(delta) for a hard-edge quadrupole.

        With ds/dz = sqrt(1 + x'^2 + y'^2) = 1 + (x'^2 + y'^2)/2 + O(x'^4) and k(delta) =
        sqrt(|K1|/(1+delta)), integrating (x'^2 + y'^2)/2 over [0, L] yields T511..T544; their first
        derivative in delta at delta=0 gives the six exact chromatic cubic path terms U5611..U5644.
        """
        k1_d = k1 / (1.0 + delta)
        k = np.sqrt(k1_d) if k1 > 0 else np.sqrt(-k1_d)
        kl = k * length
        foc = (
            k * k * (length - np.sin(kl) * np.cos(kl) / k) / 4.0,
            -np.sin(kl) ** 2 / 2.0,
            (length + np.sin(kl) * np.cos(kl) / k) / 4.0,
        )
        defoc = (
            -k * k * (length - np.sinh(kl) * np.cosh(kl) / k) / 4.0,
            np.sinh(kl) ** 2 / 2.0,
            (length + np.sinh(kl) * np.cosh(kl) / k) / 4.0,
        )
        return np.array(foc + defoc if k1 > 0 else defoc + foc)


    def exact_quad_u5_chromatic(k1: float, length: float) -> np.ndarray:
        """Exact U5611..U5644 by complex-step differentiation of exact_quad_t5 at delta = 0."""
        h = 1e-30
        return np.asarray(exact_quad_t5(k1, length, 1j * h).imag / h, dtype=float)


    def exact_kquse_u5211(k1: float, k2: float, length: float) -> float:
        """Geometric cubic path-length coefficient U5211 (x^2 x' -> s) from exact Lorentz integration."""

        def path(x0: float, xp0: float) -> float:
            inv = 1.0 / np.sqrt(1.0 + xp0 * xp0)
            px0 = xp0 * inv

            def rhs(_z: float, state: list[float]) -> list[float]:
                x, px, _s = state
                pz = np.sqrt(1.0 - px * px)
                by = k1 * x + 0.5 * k2 * x * x
                return [px / pz, -by, 1.0 / pz]

            sol = solve_ivp(rhs, (0.0, length), [x0, px0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
            return float(sol.y[2, -1])

        h = 2e-4
        # (1/2) d^3 s / (dx^2 dx') via central differences
        d3 = (
            path(h, h)
            - 2.0 * path(0.0, h)
            + path(-h, h)
            - (path(h, -h) - 2.0 * path(0.0, -h) + path(-h, -h))
        ) / (4.0 * h**3)
        return float(d3)


    def fmt(vals: np.ndarray) -> str:
        return "[" + ", ".join(f"{float(v):.8g}" for v in vals) + "]"


    def main() -> None:
        defect = False
        u5_pos = exact_quad_u5_chromatic(K1, L)
        u5_neg = exact_quad_u5_chromatic(-K1, L)
        t5_pos = exact_quad_t5(K1, L).real
        t5_neg = exact_quad_t5(-K1, L).real
        u5211_kquse_pos = exact_kquse_u5211(K1, K2, L)
        u5211_sext = -K2 * L * L / 4.0  # analytic sextupole_matrix U[4][1][0][0]

        print(f"L={L} m, K1=+-{K1} m^-2, K2={K2} m^-3; chromatic U5 columns: {', '.join(U5_CHROM_NAMES)}")
        for mode in modes():
            # Control 1: tracking-derived KQUAD matrix populates U5611..U5644 accurately.
            m_kq = run_matrix(
                mode,
                f"KQUAD,L={L!r},K1={K1!r},N_SLICES=128,INTEGRATION_ORDER=4,TRACKING_MATRIX=3",
                step_factor=20.0,
            )
            kq_u5 = np.array([m_kq[k] for k in U5_CHROM_NAMES])
            print(
                f"{mode} control KQUAD TRACKING_MATRIX=3 U56xx: "
                f"observed={fmt(kq_u5)} expected={fmt(u5_pos)} (complex-step hard-edge oracle)"
            )
            if not np.allclose(kq_u5, u5_pos, rtol=RTOL_KQUAD, atol=0.0):
                sys.exit(f"{mode}: KQUAD control disagrees with exact U56xx oracle")

            # Control 2: analytic SEXT matrix populates geometric cubic path terms (U5211 = -K2 L^2 / 4).
            m_sext = run_matrix(mode, f"SEXT,L={L!r},K2={K2!r}")
            sext_nz = sum(1 for k, v in m_sext.items() if k.startswith("U5") and v != 0.0)
            print(
                f"{mode} control SEXT K2={K2:g} U5211: "
                f"observed={m_sext['U5211']:.8g} expected={u5211_sext:.8g} (nonzero U5 count={sext_nz})"
            )
            if not np.isclose(m_sext["U5211"], u5211_sext, rtol=RTOL_CTRL, atol=0.0):
                sys.exit(f"{mode}: SEXT control U5211 disagrees with -K2*L^2/4")

            cases = [
                ("QUAD K1=+0.6", f"QUAD,L={L!r},K1={K1!r}", t5_pos, u5_pos, None),
                ("QUAD K1=-0.6", f"QUAD,L={L!r},K1={-K1!r}", t5_neg, u5_neg, None),
                ("KQUSE K1=+0.6 K2=0", f"KQUSE,L={L!r},K1={K1!r},K2=0", t5_pos, u5_pos, None),
                ("KQUSE K1=+0.6 K2=3", f"KQUSE,L={L!r},K1={K1!r},K2={K2!r}", t5_pos, u5_pos, u5211_kquse_pos),
                ("KQUSE K1=-0.6 K2=3", f"KQUSE,L={L!r},K1={-K1!r},K2={K2!r}", t5_neg, u5_neg, None),
            ]
            for label, elem_def, exp_t5, exp_u5, exp_u5211 in cases:
                m = run_matrix(mode, elem_def)
                obs_t5 = np.array([m[k] for k in T5_NAMES])
                if not np.allclose(obs_t5, exp_t5, rtol=RTOL_CTRL, atol=0.0):
                    sys.exit(f"{mode} {label}: T5 control disagrees with exact formula")
                u5_all = [v for k, v in m.items() if k.startswith("U5")]
                nz = sum(1 for v in u5_all if v != 0.0)
                obs_u5 = np.array([m[k] for k in U5_CHROM_NAMES])
                extra = ""
                if exp_u5211 is not None:
                    extra = f"; U5211 observed={m['U5211']:.8g} expected={exp_u5211:.8g}"
                    defect |= not np.isclose(m["U5211"], exp_u5211, rtol=RTOL_DEFECT, atol=0.0)
                print(
                    f"{mode} {label}: nonzero U5={nz}/{len(u5_all)}, U56xx observed={fmt(obs_u5)} "
                    f"expected={fmt(exp_u5)}{extra}"
                )
                defect |= not np.allclose(obs_u5, exp_u5, rtol=RTOL_DEFECT, atol=0.0)

        print(
            f"comparison: T5/SEXT control rtol={RTOL_CTRL:g}, KQUAD control rtol={RTOL_KQUAD:g}, "
            f"defect if any U5 coefficient misses exact oracle by >{RTOL_DEFECT:g} relative"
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

