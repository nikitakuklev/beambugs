---
title: "OPT-15: Individual matrix output keeps nonlinear coefficients of preceding elements"
hide:
  - toc
---

# OPT-15 — Individual matrix output keeps nonlinear coefficients of preceding elements

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-03 on Elegant commit [`0355dd6`](https://github.com/rtsoliday/elegant/commit/0355dd6aca12), committed 2026-11-03 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/f2e0c57cb4c4cea85ec4f0ea5eb425e2d49ca9a0]], fix |
| Source | [`null_matrices`, matrix.c:183–200](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/matrix.c#L183-L200)<br>[`initialize_matrices`, matrix.c:130–177](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matrix.c#L130-L177)<br>[`run_matrix_output`, matrix_output.c:422–429](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matrix_output.c#L422-L429)<br>[`SDDS_set_matrices`, matrix_output.c:733–752](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matrix_output.c#L733-L752)<br>[`individual_matrices` writes the individual on-trajectory matrices of the elements, elegant.tex:5638–5639](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5638-L5639) |

Elegant's `matrix_output` with `individual_matrices=1` writes per-element maps on each element's trajectory, but second- and third-order coefficients retain leftover values from earlier elements. A 1 m drift after a 0.4 m quadrupole with K₁ = 0.7 m⁻² is written with T161 = 0.3243, T262 = 0.05496, U1661 = −0.3204 and U2662 = −0.05457, whereas a drift has no dependence on the relative momentum offset δ and all four are 0. Placing the drift first or setting K₁ = 0 gives zeros.

Run `python OPT-15.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-15.py"

    [Download OPT-15.py](OPT-15.py)

    ```python
    """OPT-15: Individual matrix output keeps nonlinear coefficients of preceding elements

    Elegant's `matrix_output` with `individual_matrices=1` writes per-element maps on each element's
    trajectory, but second- and third-order coefficients retain leftover values from earlier elements. A
    1 m drift after a 0.4 m quadrupole with K₁ = 0.7 m⁻² is written with T161 = 0.3243, T262 = 0.05496,
    U1661 = −0.3204 and U2662 = −0.05457, whereas a drift has no dependence on the relative momentum
    offset δ and all four are 0. Placing the drift first or setting K₁ = 0 gives zeros.

    The script writes the individual-element matrices of a quadrupole followed by a drift to an SDDS
    file, in serial Elegant (and with `--mpi` in 3-rank Pelegant), and compares the drift's
    coefficients with the exact drift map. The controls are the drift placed before the quadrupole and
    a quadrupole of zero strength; both give exact zeros. Second-order output, without the third-order
    coefficients, shows the same error.
    """

    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    DRIFT = 1.0  # m
    QUAD = 0.4  # m
    ATOL = 1e-15  # the exact drift coefficients are zero; the control values are exactly zero


    def commands(order):
        return (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central=200, default_order={order}"
            " &end\n"
            "&run_control n_steps=1 &end\n"
            f"&matrix_output SDDS_output=mat.sdds, SDDS_output_order={order}, individual_matrices=1"
            " &end\n"
            "&bunched_beam n_particles_per_bunch=12 &end\n"
            "&track &end\n"
        )


    def drift_row(mode, k1, quad_first, order):
        """R11, R12, T161, T262 (and U1661, U2662 at third order) written for the drift."""
        names = ["R11", "R12", "T161", "T262"] + (["U1661", "U2662"] if order == 3 else [])
        sequence = "Q,D" if quad_first else "D,Q"
        lattice = (
            f"Q: QUAD,L={QUAD!r},K1={k1!r},ORDER={order}\n"
            f"D: DRIF,L={DRIFT!r},ORDER={order}\n"
            f"BL: LINE=({sequence})\n"
        )
        result = run({"lattice.lte": lattice, "run.ele": commands(order)}, mode, outputs=("mat.sdds",))
        matrices = result["mat.sdds"]
        row = list(matrices[0, "ElementName"]).index("D")
        return np.array([float(matrices[0, name][row]) for name in names])


    def fmt(values):
        return "[" + ", ".join(f"{v:.16g}" for v in np.atleast_1d(values)) + "]"


    def compare(label, observed, expected):
        """Print one case; return True when observed and expected disagree."""
        bad = not np.allclose(observed, expected, rtol=0, atol=ATOL)
        print(f"{label}: observed={fmt(observed)} expected={fmt(expected)}")
        return bad


    defect = False
    print("columns: drift R11, R12, T161, T262, U1661, U2662 (second order: first four)")
    for mode in modes():
        for order in (3, 2):
            # A drift is x1 = x + L x', x'1 = x' for every momentum offset, so R11 = R12 = 1 (L = 1 m).
            # The transverse drift relations have no nonlinear coefficients, so T161, T262, U1661 and
            # U2662 are zero; T161 and T262 would be the momentum derivatives of R11 and R22 (the
            # coefficients of x delta and x' delta).
            expected = np.array([1, DRIFT, 0, 0, 0, 0][: 6 if order == 3 else 4])
            for label, k1, quad_first in (
                ("control, drift before quadrupole", 0.7, False),
                ("control, K1=0", 0.0, True),
            ):
                if compare(
                    f"{mode} order={order} {label}", drift_row(mode, k1, quad_first, order), expected
                ):
                    sys.exit("A control has nonzero coefficients: the comparison is not valid.")
            observed = drift_row(mode, 0.7, True, order)
            # Verify the target row is the drift (finite, R11 = 1, R12 = L) before taking the verdict
            # from the nonlinear coefficients alone.
            if not np.isfinite(observed).all() or np.any(np.abs(observed[:2] - expected[:2]) > ATOL):
                sys.exit("The drift row is not finite with R11 = 1 and R12 = L: invalid comparison.")
            compare(f"{mode} order={order} K1=0.7, drift after quadrupole", observed, expected)
            defect |= bool(np.any(np.abs(observed[2:] - expected[2:]) > ATOL))
    print(f"comparison: absolute tolerance {ATOL:g}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-03</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-03</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial and 3-rank Pelegant |

