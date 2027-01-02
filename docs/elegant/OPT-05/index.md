---
title: "OPT-05: Zero-length MULT quadrupole cubic matrix contains infinities"
hide:
  - toc
---

# OPT-05 — Zero-length MULT quadrupole cubic matrix contains infinities

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`mult_matrix`, zero-length substitution, compute_matrices.c:3784–3785](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3784-L3785)<br>[calls `quadrupole_matrix(KnL / length, length, …)`, compute_matrices.c:3797–3798](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3797-L3798)<br>[`quadrupole_matrix`, horizontal-plane U1441 divided by `cos(2kl) - 1`, quad_matrix.c:162](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L162)<br>[U2441 divided by `cos(2kl) - 1`, quad_matrix.c:174](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L174)<br>[vertical-plane U3322 divided by `1 - cosh(2kl)`, quad_matrix.c:180](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L180)<br>[U4322 divided by `1 - cosh(2kl)`, quad_matrix.c:192](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L192)<br>[MULT parameters (`L` defaults to 0, `KNL` is the integrated strength, `MATRIX_ORDER`), track_data.c:505–517](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L505-L517)<br>[the strength definition K_nL, doc/mult.tex:5–15](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/mult.tex#L5-L15) |

The third-order transfer map of a zero-length quadrupole (`MULT` with `L=0`, `ORDER=1` and integrated strength KNL = 0.6 m⁻¹) contains infinite cubic coefficients. Concatenation turns 336 map coefficients into NaN, including R₂₁ (exact value −0.6000 m⁻¹); second-order maps and finite-length (1 μm) third-order maps remain finite. In a thin-lens FODO cell at `default_order=3`, the horizontal tune νₓ, beta function βₓ, and chromaticities dνₓ/dδ, d²νₓ/dδ² and d³νₓ/dδ³ all become NaN, where δ is the relative momentum offset; exact cubic lens maps give νₓ = 0.1081, βₓ = 4.043 m, dνₓ/dδ = −0.09728, d²νₓ/dδ² = 0.2030 and d³νₓ/dδ³ = −0.06786.

Run `python OPT-05.py` with [_cubic_optics.py](../helpers/_cubic_optics.py) and [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-05.py"

    [Download OPT-05.py](OPT-05.py)

    ```python
    """OPT-05: Zero-length MULT quadrupole cubic matrix contains infinities

    The third-order transfer map of a zero-length quadrupole (`MULT` with `L=0`, `ORDER=1` and
    integrated strength KNL = 0.6 m⁻¹) contains infinite cubic coefficients. Concatenation turns 336 map
    coefficients into NaN, including R₂₁ (exact value −0.6000 m⁻¹); second-order maps and finite-length
    (1 μm) third-order maps remain finite. In a thin-lens FODO cell at `default_order=3`, the horizontal
    tune νₓ, beta function βₓ, and chromaticities dνₓ/dδ, d²νₓ/dδ² and d³νₓ/dδ³ all become NaN, where δ
    is the relative momentum offset; exact cubic lens maps give νₓ = 0.1081, βₓ = 4.043 m, dνₓ/dδ =
    −0.09728, d²νₓ/dδ² = 0.2030 and d³νₓ/dδ³ = −0.06786.

    The script builds a thin-lens quadrupole `MULT,L=0,ORDER=1,KNL=0.6` in serial Elegant (and with
    `--mpi` in 3-rank Pelegant) with a third-order map, reads the element's raw matrix from the matrix
    printout and the exported concatenated map, and compares them with the ideal thin-lens kick. The
    same lens in a thin-lens FODO cell gives the linear optics (tune, entrance β and first-order
    chromaticity) and higher-order chromaticities, compared with exact thin-lens matrices and their
    cubic-order tune derivatives. Both control maps (a second-order map of the same lens and a
    third-order map of a 1 μm long lens) are verified finite, with their R₂₁ coefficients matching the
    zero-length and finite-length hard-edge expectations, respectively.
    """

    import re
    import sys

    import numpy as np
    from _cubic_optics import fodo_tune_derivatives
    from _elegant import modes, run, verdict

    KNL = 0.6  # integrated strength, m^-1
    RTOL, ATOL = 1e-6, 1e-12


    def single_lens(length, matrix_order):
        lattice = f"E: MULT,L={length!r},ORDER=1,KNL={KNL!r}{matrix_order}\nBL: LINE=(E)\n"
        # The element matrix is printed to standard output (the "individual matrices" printout),
        # because the exported SDDS map holds only the concatenated product.
        commands = (
            "&run_setup lattice=lattice.lte, use_beamline=BL, p_central=1000, default_order=3 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&matrix_output SDDS_output=map.sdds, SDDS_output_order=3, printout=/dev/stdout,\n"
            " printout_order=3, individual_matrices=1 &end\n"
            "&bunched_beam n_particles_per_bunch=12 &end\n"
            "&track &end\n"
        )
        return {"lattice.lte": lattice, "run.ele": commands}


    def raw_cubic(log):
        """Cubic coefficients U_ijkl of the element's own matrix, from its printout.

        A line `Qijk:` lists U_ijk1 ... U_ijkk. The element section ends where the effective
        (concatenated) matrix section begins.
        """
        start = log.index("E#1 pInput")
        section = log[start : log.index("Effective element matrix", start)]
        cubic = {}
        for label, values in re.findall(
            r"^Q(\d{3}):((?:[ \t]+\S+)+)[ \t]*$", section, flags=re.MULTILINE
        ):
            for l, value in enumerate(values.split(), start=1):
                cubic[f"U{label}{l}"] = float(value)
        return cubic


    def run_lens(mode, length, matrix_order=""):
        out = run(single_lens(length, matrix_order), mode, outputs=("map.sdds",))
        exported = out["map.sdds"]
        row = len(exported[0, "ElementName"]) - 1  # last row: the concatenated map through the lens
        return {c.name: exported[0, c.name][row] for c in exported.columns}, raw_cubic(out["log"])


    def fmt(values):
        return "[" + ", ".join(f"{v:.10g}" for v in np.atleast_1d(values)) + "]"


    def compare(label, observed, expected, rtol=RTOL, atol=ATOL):
        """Print one case; return True when observed and expected disagree (NaN counts as disagreeing)."""
        observed, expected = np.atleast_1d(observed), np.atleast_1d(expected)
        bad = not np.allclose(observed, expected, rtol=rtol, atol=atol)
        print(f"{label}: observed={fmt(observed)} expected={fmt(expected)}")
        return bad


    def ideal_lens_terms():
        """Thin-lens kick to first order in the transverse coordinates.

        x' -> x' - KNL x/(1 + delta), y' -> y' + KNL y/(1 + delta); x is unchanged. An exact
        finite-angle canonical-momentum kick is not an additive slope kick; the coefficients below
        are the transverse-linear chromatic terms. The cubic map keeps the delta dependence through
        delta^2, 1/(1 + delta) = 1 - delta + delta^2, so the xp row has R21 = -KNL, T261 = +KNL
        (x delta) and U2661 = -KNL (x delta^2). The position row has no momentum dependence:
        R11 = 1, U1441 = 0.
        """
        return {"R11": 1.0, "R21": -KNL, "R43": KNL, "T261": KNL, "U2661": -KNL, "U1441": 0.0}


    def thick_lens_r21(length):
        """Exact hard-edge quadrupole R21 = -k sin(k L) with k^2 = KNL/L, for the finite-length control."""
        k = np.sqrt(KNL / length)
        return -k * np.sin(k * length)


    def fodo_linear_optics(plane):
        """Exact (nu, entrance beta, dnu/dp) of the thin-lens FODO cell D QD D QF."""
        sign = 1 if plane == "x" else -1

        def cell(delta):
            qf = np.array([[1.0, 0.0], [-sign * 0.6 / (1 + delta), 1.0]])
            qd = np.array([[1.0, 0.0], [sign * 0.54 / (1 + delta), 1.0]])
            drift = np.array([[1.0, 1.0], [0.0, 1.0]])
            return drift @ qd @ drift @ qf

        m0 = cell(0.0)
        mu = float(np.arccos(np.trace(m0) / 2))
        nu = mu / (2 * np.pi)
        beta0 = float(m0[0, 1] / np.sin(mu))
        step = 1e-30
        dnu = float((np.arccos(np.trace(cell(1j * step)) / 2) / (2 * np.pi)).imag / step)
        return [nu, beta0, dnu]


    FODO_LATTICE = (
        "QF: MULT,ORDER=1,KNL=0.6\nQD: MULT,ORDER=1,KNL=-0.54\nD: DRIF,L=1\nBL: LINE=(QF,D,QD,D)\n"
    )
    FODO_COMMANDS = (
        "&run_setup lattice=lattice.lte, use_beamline=BL, p_central=1000, default_order=3 &end\n"
        "&run_control n_steps=1, n_passes=1 &end\n"
        "&twiss_output filename=twiss.sdds, concat_order=3, higher_order_chromaticity=1,\n"
        " higher_order_chromaticity_points=11, higher_order_chromaticity_range=0.01 &end\n"
        "&bunched_beam n_particles_per_bunch=12 &end\n"
        "&track &end\n"
    )

    defect = False
    for mode in modes():
        # Controls first: a second-order map of the zero-length lens, and a third-order map of a
        # 1 micron lens of the same integrated strength, are verified finite with R21 matching the
        # zero-length and finite-length hard-edge expectations, respectively.
        exported, raw = run_lens(mode, 0, ",MATRIX_ORDER=2")
        finite = all(np.isfinite(v) for v in exported.values() if isinstance(v, (float, np.floating)))
        if not finite or compare(f"{mode} control order 2, R21", exported["R21"], -KNL):
            sys.exit("The second-order control is not finite and exact: the comparison is not valid.")
        short = 1e-6
        exported, raw = run_lens(mode, short)
        finite = all(np.isfinite(v) for v in exported.values() if isinstance(v, (float, np.floating)))
        if not finite or compare(
            f"{mode} control L=1e-6 order 3, R21", exported["R21"], thick_lens_r21(short)
        ):
            sys.exit("The short-lens control is not finite and exact: the comparison is not valid.")

        # The defect: the zero-length lens at third order.
        exported, raw = run_lens(mode, 0)
        ideal = ideal_lens_terms()
        names = list(ideal)
        observed = [exported[n] for n in names]
        print(f"{mode} third-order map {names}")
        defect |= compare(f"{mode} thin lens, exported map", observed, [ideal[n] for n in names])
        bad_columns = sorted(
            n for n, v in exported.items() if isinstance(v, (float, np.floating)) and not np.isfinite(v)
        )
        print(
            f"{mode} thin lens, nonfinite columns of the exported map: observed={len(bad_columns)} expected=0"
        )
        defect |= bool(bad_columns)
        bad_raw = {n: v for n, v in raw.items() if not np.isfinite(v)}
        print(
            f"{mode} thin lens, nonfinite raw cubic coefficients of the element: "
            f"observed={len(bad_raw)} {bad_raw} expected=0"
        )
        defect |= bool(bad_raw)
        print(f"{mode} thin lens, raw U1441: observed={raw['U1441']} expected=0.0")

        # Consequence: the linear optics and higher-order chromaticities of a thin-lens FODO cell.
        twiss = run(
            {"lattice.lte": FODO_LATTICE, "run.ele": FODO_COMMANDS}, mode, outputs=("twiss.sdds",)
        )["twiss.sdds"]
        for plane in "xy":
            linear = [
                float(twiss[f"nu{plane}"][0]),
                float(twiss[0, f"beta{plane}"][0]),
                float(twiss[f"dnu{plane}/dp"][0]),
            ]
            defect |= compare(
                f"{mode} FODO nu{plane}, beta{plane}0, dnu{plane}/dp",
                linear,
                fodo_linear_optics(plane),
                1e-9,
                1e-12,
            )
            observed = [twiss[f"dnu{plane}/dp{order}"][0] for order in (2, 3)]
            defect |= compare(
                f"{mode} FODO dnu{plane}/dp2, dnu{plane}/dp3",
                observed,
                fodo_tune_derivatives(plane, thin=True),
                1e-9,
                1e-12,
            )
    print(f"comparison: rtol={RTOL:g}, atol={ATOL:g}; chromaticities rtol=1e-9, atol=1e-12")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |

