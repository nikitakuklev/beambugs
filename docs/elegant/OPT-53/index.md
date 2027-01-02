---
title: "OPT-53: MULT with ORDER=0 builds its analytic matrix from the bend angle divided by the length"
hide:
  - toc
---

# OPT-53 — MULT with ORDER=0 builds its analytic matrix from the bend angle divided by the length

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`mult_matrix`, src/compute_matrices.c:3779–3796](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3779-L3796)<br>[`bend_matrix`, src/bend_matrix.c:21–24](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/bend_matrix.c#L21-L24)<br>[MULT definition, doc/mult.tex:3–16](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/mult.tex#L3-L16) |

For a dipole multipole (`MULT` with `ORDER=0`), Elegant's analytic matrix routine passes K₀L/L to `bend_matrix`, which expects the integrated bending angle K₀L, where L is the element length. The resulting matrix uses an angle scaled by 1/L, and zero-length elements clamp L to 10⁻²⁴ m. With `KNL` = 0.01000, tracked finite differences and a 0.01000 rad sector bend both give R₂₆ = 0.01000 at every length, whereas `matrix_output` writes R₂₆ = 0.02000 at L = 0.5 m, 0.005000 at L = 2 m, 0.09983 at L = 0.1 m and −0.8522 with R₂₁ = 8.522×10⁴⁵ m⁻¹ at L = 0. At L = 1 m the ratio K₀L/L equals K₀L, and multipole orders `ORDER` ≥ 1 are unaffected.

Run `python OPT-53.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-53.py"

    [Download OPT-53.py](OPT-53.py)

    ```python
    """OPT-53: MULT with ORDER=0 builds its analytic matrix from the bend angle divided by the length

    For a dipole multipole (`MULT` with `ORDER=0`), Elegant's analytic matrix routine passes K₀L/L to
    `bend_matrix`, which expects the integrated bending angle K₀L, where L is the element length. The
    resulting matrix uses an angle scaled by 1/L, and zero-length elements clamp L to 10⁻²⁴ m. With
    `KNL` = 0.01000, tracked finite differences and a 0.01000 rad sector bend both give R₂₆ = 0.01000
    at every length, whereas `matrix_output` writes R₂₆ = 0.02000 at L = 0.5 m, 0.005000 at L = 2 m,
    0.09983 at L = 0.1 m and −0.8522 with R₂₁ = 8.522×10⁴⁵ m⁻¹ at L = 0. At L = 1 m the ratio K₀L/L
    equals K₀L, and multipole orders `ORDER` ≥ 1 are unaffected.

    The script runs `matrix_output` and central-difference tracking on `MULT,ORDER=0,KNL=0.01` across
    lengths L = 1.0, 0.5, 2.0, 0.1 and 0 m in serial (and 3-rank Pelegant with `--mpi`), comparing R₂₆
    and R₂₁ against an equivalent sector bend `SBEN(L, ANGLE=KNL)`, against finite-difference tracking
    of the same MULT, and against the `bend_matrix(L, KNL/max(L, 1e-24))` formula. L = 1 m (where
    KNL/L = KNL) and an `ORDER=1` quadrupole MULT at L = 0.5 m serve as controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_CENTRAL = 3000.0
    KNL = 0.01
    EPS = 1e-5
    LENGTHS = (1.0, 0.5, 2.0, 0.1, 0.0)


    def run_mult(mode: str, order: int, length: float, knl: float) -> tuple[float, float, float, float]:
        """Return matrix (R26, R21) and finite-difference tracked (R26, R21) for one MULT."""
        lte = f"M: MULT,L={length!r},ORDER={order},KNL={knl!r},N_KICKS=32\nBL: LINE=(M)\n"
        ele_m = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_CENTRAL!r} &end\n"
            "&matrix_output SDDS_output=mat.sdds,SDDS_output_order=1 &end\n"
        )
        mt = run({"lattice.lte": lte, "run.ele": ele_m}, mode=mode, outputs=("mat.sdds",))["mat.sdds"]
        r26_mat = float(mt[0, "R26"][-1])
        r21_mat = float(mt[0, "R21"][-1])

        beam = {
            "x": np.array([EPS, -EPS, 0.0, 0.0]),
            "xp": np.zeros(4),
            "p": P_CENTRAL * np.array([1.0, 1.0, 1.0 + EPS, 1.0 - EPS]),
            "particleID": np.arange(1, 5),
        }
        ele_t = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_CENTRAL!r},"
            "output=out.sdds &end\n"
            "&run_control &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        out = particles(
            run({"lattice.lte": lte, "run.ele": ele_t}, mode=mode, beams={"beam.sdds": beam})[
                "out.sdds"
            ]
        )
        r21_trk = float((out["xp"][0] - out["xp"][1]) / (2.0 * EPS))
        r26_trk = float((out["xp"][2] - out["xp"][3]) / (2.0 * EPS))
        return r26_mat, r21_mat, r26_trk, r21_trk


    def run_sben_r26(mode: str, length: float, angle: float) -> float:
        lte = f"B: SBEN,L={length!r},ANGLE={angle!r}\nBL: LINE=(B)\n"
        ele = (
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_CENTRAL!r} &end\n"
            "&matrix_output SDDS_output=mat.sdds,SDDS_output_order=1 &end\n"
        )
        mt = run({"lattice.lte": lte, "run.ele": ele}, mode=mode, outputs=("mat.sdds",))["mat.sdds"]
        return float(mt[0, "R26"][-1])


    def main() -> None:
        defect = False
        expected_sben_r26 = math.sin(KNL)

        for mode in modes():
            # Control 1: ORDER=1 quadrupole MULT at L = 0.5 m correctly passes K1 = KNL/L.
            _, q_r21_mat, _, q_r21_trk = run_mult(mode, 1, 0.5, 0.2)
            if not np.isclose(q_r21_mat, q_r21_trk, rtol=1e-4):
                sys.exit(f"{mode} ORDER=1 control failed: mat R21={q_r21_mat} vs trk={q_r21_trk}")
            print(
                f"{mode} control ORDER=1 L=0.5 KNL=0.2: mat R21={q_r21_mat:.8g} "
                f"tracked R21={q_r21_trk:.8g}"
            )

            for length in LENGTHS:
                r26_mat, r21_mat, r26_trk, r21_trk = run_mult(mode, 0, length, KNL)
                l_eff = max(length, 1e-24)
                theta_bug = KNL / l_eff
                r26_bug = math.sin(theta_bug)
                r21_bug = -(theta_bug / l_eff) * math.sin(theta_bug)
                if not np.isclose(r26_trk, KNL, rtol=1e-3):
                    sys.exit(f"{mode} L={length}: tracked R26={r26_trk} disagrees with KNL={KNL}")
                if length > 0.0:
                    sben_r26 = run_sben_r26(mode, length, KNL)
                    if not np.isclose(sben_r26, expected_sben_r26, rtol=1e-12):
                        sys.exit(f"{mode} SBEN control R26={sben_r26} != sin(KNL)={expected_sben_r26}")
                if length == 1.0:
                    # Control 2: at L = 1 m, KNL / L == KNL so matrix R26 matches SBEN.
                    if not np.isclose(r26_mat, expected_sben_r26, rtol=1e-12):
                        sys.exit(f"{mode} L=1 control failed: mat R26={r26_mat} != sin(KNL)")
                    print(
                        f"{mode} control L=1: mat R26={r26_mat:.8g} "
                        f"(SBEN sin(KNL)={expected_sben_r26:.8g}, tracked={r26_trk:.8g})"
                    )
                else:
                    print(
                        f"{mode} L={length:g}: mat R26={r26_mat:.8g} "
                        f"(expected~={expected_sben_r26:.8g}, tracked={r26_trk:.8g}, "
                        f"sin(KNL/L)={r26_bug:.8g}); mat R21={r21_mat:.8g} "
                        f"(bug_formula={r21_bug:.8g}, tracked={r21_trk:.8g})"
                    )
                    defect |= abs(r26_mat - expected_sben_r26) > 1e-3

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

