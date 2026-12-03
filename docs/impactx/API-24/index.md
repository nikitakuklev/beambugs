---
title: "API-24: plot_survey() raises KeyError: 'k' for a lattice containing SoftQuadrupole"
hide:
  - toc
---

# API-24 — `plot_survey()` raises `KeyError: 'k'` for a lattice containing `SoftQuadrupole`

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on ImpactX release [26.11](https://github.com/BLAST-ImpactX/impactx/tree/26.11) (`f2d3bf8`) |
| Source | [`Survey.py#L85-L90`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/impactx/plot/Survey.py#L85-L90)<br>[`SoftQuad.H#L127`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/elements/SoftQuad.H#L127)<br>[`to_dict()`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/elements.cpp#L3118-L3128)<br>[manual](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/usage/python.rst#L1571-L1583)<br>[skip list](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/impactx/plot/Survey.py#L62-L69)<br>[default height](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/impactx/plot/Survey.py#L82-L83)<br>[`get_element_color()`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/impactx/plot/ElementColors.py#L110-L121)<br>[`SoftQuadrupole` documentation](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/usage/python.rst#L2829-L2845) |

Calling `plot_survey()` on a lattice that contains a `SoftQuadrupole` raises `KeyError: 'k'` instead of drawing it, with or without a reference particle and for every palette. The plot treats each element type whose name contains `Quad` as a quadrupole and reads its strength from the `k` entry of `to_dict()`, but a `SoftQuadrupole` stores its strength as `gscale` and has no `k`. The function is documented to plot all elements of the lattice and draws types it has no special case for at a default height; the same cell built from `Quad` elements is drawn. All other element classes, including the soft-edge `SoftSolenoid` and `RFCavity`, are drawn or, like drifts and markers, skipped by design.

Run `python API-24.py`.

??? example "Reproducer: API-24.py"

    [Download API-24.py](API-24.py)

    ```python
    """API-24: `plot_survey()` raises `KeyError: 'k'` for a lattice containing `SoftQuadrupole`

    Calling `plot_survey()` on a lattice that contains a `SoftQuadrupole` raises `KeyError: 'k'` instead
    of drawing it, with or without a reference particle and for every palette. The plot treats each
    element type whose name contains `Quad` as a quadrupole and reads its strength from the `k` entry of
    `to_dict()`, but a `SoftQuadrupole` stores its strength as `gscale` and has no `k`. The function is
    documented to plot all elements of the lattice and draws types it has no special case for at a
    default height; the same cell built from `Quad` elements is drawn. All other element classes,
    including the soft-edge `SoftSolenoid` and `RFCavity`, are drawn or, like drifts and markers, skipped
    by design.

    The script builds the same focusing-defocusing cell twice, from `Quad` elements with k = ±1 m⁻² and
    from `SoftQuadrupole` elements with gscale = ±1 m⁻² and a constant on-axis profile, and calls
    `plot_survey()` with each of the three palettes, without a reference particle and with a 100 MeV
    proton, on Matplotlib's noninteractive backend. It prints the strength keys of each element's
    `to_dict()` and, per call, whether the plot is drawn and the heights of its rectangles. The `Quad`
    cell and lattices with a `SoftSolenoid` or an `RFCavity`, the other soft-edge elements, are the
    controls.
    """

    import os

    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[name] = "1"

    import traceback
    from importlib.metadata import version

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from impactx import RefPart, elements

    PALETTES = ("cern-lhc", "fnal-booster", "fnal-iota")
    # A one-term cosine series [2] is the constant on-axis profile 2/2 = 1, so gscale is the
    # gradient over the whole length; the documentation gives gscale in the units of Quad.k.
    FLAT = dict(cos_coefficients=[2.0], sin_coefficients=[0.0])


    def cell(quad):
        return elements.KnownElementsList(
            [elements.Drift(ds=0.25), quad(+1.0), elements.Drift(ds=0.5), quad(-1.0), elements.Drift(ds=0.25)]
        )


    def survey(lattice, ref, palette):
        """Draw the lattice; return the rectangle heights, or the exception and where it was raised."""
        fig = plt.figure()
        try:
            ax = lattice.plot_survey(ref=ref, palette=palette)
            fig.canvas.draw()
            return [round(p.get_height(), 3) + 0.0 for p in ax.patches], None
        except Exception as err:  # noqa: BLE001 -- the failure is the observation
            frame = traceback.extract_tb(err.__traceback__)[-1]
            return None, f"{type(err).__name__}: {err} at {os.path.basename(frame.filename)}:{frame.lineno}"
        finally:
            plt.close(fig)


    print(f"impactx-noacc {version('impactx-noacc')}, matplotlib {matplotlib.__version__}, backend {matplotlib.get_backend()}")
    proton = RefPart()
    proton.set_species("proton").set_kin_energy_MeV(100.0)

    hard = cell(lambda k: elements.Quad(ds=0.5, k=k))
    soft = cell(lambda k: elements.SoftQuadrupole(ds=0.5, gscale=k, **FLAT))
    print(f"Quad.to_dict() strength keys: {sorted(set(hard[1].to_dict()) & {'k', 'gscale'})}")
    print(f"SoftQuadrupole.to_dict() strength keys: {sorted(set(soft[1].to_dict()) & {'k', 'gscale'})}")

    # Expected for every call: a drawn plot with one rectangle per non-drift element. plot_survey()
    # documents a plot of all elements of the list; it skips only Drift, ChrDrift, ExactDrift, Empty,
    # Marker and Source and draws a type without a special case at the default height 0.5. Its
    # quadrupole branch draws +-0.8 by the sign of the strength (times charge), as for the Quad cell.
    failures = 0
    for ref_label, ref in (("ref=None", None), ("ref=proton", proton)):
        for palette in PALETTES:
            heights, error = survey(hard, ref, palette)
            if error:
                raise RuntimeError(f"control Quad cell {ref_label} palette={palette}: {error}")
            print(f"control Quad cell {ref_label} palette={palette}: drawn, heights {heights}")
            observed, error = survey(soft, ref, palette)
            failures += error is not None
            print(
                f"SoftQuadrupole cell {ref_label} palette={palette}: observed="
                f"{error if error else f'drawn, heights {observed}'}; expected=drawn, 2 rectangles "
                f"(plot of all elements; the Quad cell of the same strengths draws {heights})"
            )

    for label, element in (
        ("SoftSolenoid", elements.SoftSolenoid(ds=0.5, bscale=1.0, **FLAT)),
        ("RFCavity", elements.RFCavity(ds=0.5, escale=1.0, freq=1.3e9, phase=0.0, **FLAT)),
    ):
        lattice = elements.KnownElementsList([elements.Drift(ds=0.25), element, elements.Drift(ds=0.25)])
        heights, error = survey(lattice, proton, "cern-lhc")
        if error:
            raise RuntimeError(f"control {label}: {error}")
        print(f"control {label} ref=proton: drawn, heights {heights} (default height 0.5)")

    print(f"SoftQuadrupole calls that raise: {failures} of {2 * len(PALETTES)}; expected 0")
    print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

