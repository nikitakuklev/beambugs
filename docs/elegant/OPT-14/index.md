---
title: "OPT-14: Slice normalized emittances omit the mean momentum offset"
hide:
  - toc
---

# OPT-14 — Slice normalized emittances omit the mean momentum offset

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P1 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on Elegant commit [`75a2e1a`](https://github.com/rtsoliday/elegant/commit/75a2e1a1a58b), committed 2026-10-24 |
| Status | **Fixed upstream**: not reproduced on 2027-01-01 with Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f) (head build) |
| Commit | [[gh:https://github.com/rtsoliday/elegant/commit/7ee9456c11176e11573ebfba0821f87039ef1256]], fix, opened by others from this evidence |
| Source | [`performSliceAnalysis`, whole-beam values, sliceAnalysis.c:619–622](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sliceAnalysis.c#L619-L622)<br>[the per-slice values, sliceAnalysis.c:670–677](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/sliceAnalysis.c#L670-L677)<br>[`exact_normalized_emittance` states that the approximate normalized emittance is ε⟨βγ⟩, elegant.tex:4386–4387](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4386-L4387)<br>[slice analysis always uses that approximate computation, elegant.tex:7854–7855](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7854-L7855) |

Elegant's `slice_analysis` normalizes each longitudinal slice's geometric emittance by the reference momentum instead of the slice's mean momentum, while whole-beam normalization includes the mean momentum offset. For three monoenergetic slices at 900 mₑc with geometric emittance 2.400×10⁻⁷ m, the physical normalized emittance is 2.160×10⁻⁴ m in both planes. Reference momenta of 450 and 1350 mₑc produce 1.080×10⁻⁴ and 3.240×10⁻⁴ m; references 1% below or above the slice momentum give −1% or +1% errors, and the dispersion-corrected values behave identically.

Run `python OPT-14.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-14.py"

    [Download OPT-14.py](OPT-14.py)

    ```python
    """OPT-14: Slice normalized emittances omit the mean momentum offset

    Elegant's `slice_analysis` normalizes each longitudinal slice's geometric emittance by the reference
    momentum instead of the slice's mean momentum, while whole-beam normalization includes the mean
    momentum offset. For three monoenergetic slices at 900 mₑc with geometric emittance 2.400×10⁻⁷ m,
    the physical normalized emittance is 2.160×10⁻⁴ m in both planes. Reference momenta of 450 and
    1350 mₑc produce 1.080×10⁻⁴ and 3.240×10⁻⁴ m; references 1% below or above the slice momentum give
    −1% or +1% errors, and the dispersion-corrected values behave identically.

    The script tracks 24 particles through a zero-length drift in serial Elegant and runs
    `slice_analysis` with three slices, for reference momenta of 450, 891, 900, 909 and 1350 mₑc. The
    particles are symmetric phase-space quartets whose covariances vanish exactly, so the geometric
    emittance and the normalized emittance follow from the construction without any estimator noise.
    The whole-beam emittance of the same run and the slice values at the reference 900 mₑc, which
    equals the beam momentum, are the controls.
    """

    import sys

    import numpy as np
    from _elegant import run, verdict

    P = 900.0  # momentum of every particle, units of m_e c
    A, B = 8e-4, 3e-4  # m, rad: the phase-space quartet is x = +-A, xp = +-B in all four combinations
    REFERENCES = (450.0, 891.0, 900.0, 909.0, 1350.0)
    RTOL = 1e-12

    # Three slices in time of eight particles: two copies of the quartet each. In y the quartet is
    # scaled to (2 x, xp / 2), which has the same emittance. The mean momentum offset is the same in
    # every slice, so the beam is monoenergetic and has no dispersion.
    BEAM = {
        "x": np.tile([A, A, -A, -A], 6),
        "xp": np.tile([B, -B, B, -B], 6),
        "t": np.repeat([0.0, 2e-10, 4e-10], 8),
        "p": np.full(24, P),
    }
    BEAM["y"] = 2 * BEAM["x"]
    BEAM["yp"] = BEAM["xp"] / 2

    LATTICE = "K: EDRIFT,L=0\nBL: LINE=(K)\n"


    def commands(reference):
        return (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={reference!r}, "
            "output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&slice_analysis output=slices.sdds, n_slices=3, final_values_only=0 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )


    def final(slices, name):
        """Value of a column on the last pass of the run (the only pass here)."""
        return float(slices[0, name][-1])


    def fmt(values):
        return "[" + ", ".join(f"{v:.16g}" for v in np.atleast_1d(values)) + "]"


    def compare(label, observed, expected):
        """Print one case; return True when observed and expected disagree."""
        bad = not np.allclose(observed, expected, rtol=RTOL, atol=0)
        print(f"{label}: observed={fmt(observed)} expected={fmt(expected)}")
        return bad


    defect = False
    print("columns: enx, eny, ecnx, ecny (m) of slice 1; the slices are identical by construction")
    for mode in ("serial",):  # Pelegant compiles out slice_analysis ("not supported for parallel version")
        for reference in REFERENCES:
            result = run(
                {"lattice.lte": LATTICE, "run.ele": commands(reference)},
                mode,
                {"beam.sdds": BEAM},
                outputs=("slices.sdds", "out.sdds"),
            )
            slices = result["slices.sdds"]
            # Within a quartet the means and the x-xp covariance vanish exactly, so the geometric
            # emittance is sqrt(<x^2><xp^2>) = A*B = 2.4e-7 m (the y quartet is the same product). The
            # beam is monoenergetic, so the dispersion correction vanishes and the normalized emittance
            # of the physical momentum P is <beta gamma> * A*B = P*A*B = 2.16e-4 m in both planes.
            expected = P * A * B
            whole = [final(slices, f"{prefix}{plane}") for prefix in ("en", "ecn") for plane in "xy"]
            if compare(f"{mode} reference={reference:g} whole beam (control)", whole, [expected] * 4):
                sys.exit("The whole-beam control disagrees with the quartet value: invalid comparison.")
            columns = [f"{prefix}{plane}" for prefix in ("en", "ecn") for plane in "xy"]
            per_slice = np.array(
                [
                    [final(slices, f"{name}Slice{number:02d}") for name in columns]
                    for number in (1, 2, 3)
                ]
            )
            if not np.isfinite(per_slice).all():
                sys.exit(f"{mode} reference={reference:g}: nonfinite slice emittance.")
            counts = [int(final(slices, f"particlesSlice{number:02d}")) for number in (1, 2, 3)]
            if counts != [8, 8, 8] or not np.array_equal(per_slice, np.tile(per_slice[0], (3, 1))):
                sys.exit(f"{mode}: slices differ or are not populated as designed: {counts}")
            mismatch = compare(f"{mode} reference={reference:g} slice 1", per_slice[0], [expected] * 4)
            if reference == P:
                # Control: with the reference equal to the beam momentum, every slice, plane and
                # emittance (twelve values) equals the physical value.
                if not np.allclose(per_slice, expected, rtol=RTOL, atol=0):
                    sys.exit("The reference = beam momentum control disagrees: invalid comparison.")
            else:
                defect |= mismatch
            print(
                f"{mode} reference={reference:g}: slice/expected={per_slice[0, 0] / expected:.16g},"
                f" reference/beam momentum={reference / P:.16g}"
            )
    print(f"comparison: rtol={RTOL:g}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial |

