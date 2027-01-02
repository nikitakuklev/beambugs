---
title: "API-33: Empty serializes as \"None\", breaking lattice round trips and adding a survey glyph"
hide:
  - toc
---

# API-33 — `Empty` serializes as `"None"`, breaking lattice round trips and adding a survey glyph

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Tags | <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [`Empty.H#L28-L38`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/Empty.H#L28-L38)<br>[bound](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L1971-L1990)<br>[shared dictionary helper](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L439-L455)<br>[`_filter_kwargs()`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/extensions/KnownElementsList.py#L829-L855)<br>[`from_dicts`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/extensions/KnownElementsList.py#L863-L879)<br>[`to_py`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/extensions/KnownElementsList.py#L976-L1026)<br>[reconstruction contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/extensions/KnownElementsList.py#L1029-L1049)<br>[skip list](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/plot/Survey.py#L62-L83)<br>[legend](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/plot/Survey.py#L109-L126)<br>[`Empty`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2286-L2288)<br>[serialization test](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/test_element_serialization.py#L122-L126) |

`Empty().to_dict()` returns the type tag `"None"` instead of the class name `Empty`. For a lattice containing an `Empty` element, `KnownElementsList().from_dicts(lattice.to_dicts())` and `lattice.to_py()` raise `AttributeError: module 'impactx.impactx_pybind.elements' has no attribute 'None'`, and `plot_survey()` draws the zero-length element as a vertical line with the legend entry `None`, which it omits for `Marker` and `Drift`. Each of the other 38 element classes reports its class name and survives both round trips.

Run `python API-33.py`.

??? example "Reproducer: API-33.py"

    [Download API-33.py](API-33.py)

    ```python
    """API-33: `Empty` serializes as `"None"`, breaking lattice round trips and adding a survey glyph

    `Empty().to_dict()` returns the type tag `"None"` instead of the class name `Empty`. For a lattice containing an `Empty` element, `KnownElementsList().from_dicts(lattice.to_dicts())` and `lattice.to_py()` raise `AttributeError: module 'impactx.impactx_pybind.elements' has no attribute 'None'`, and `plot_survey()` draws the zero-length element as a vertical line with the legend entry `None`, which it omits for `Marker` and `Drift`. Each of the other 38 element classes reports its class name and survives both round trips.

    The script builds a drift, an `Empty`, a drift and a quadrupole, and the same lattice with a `Marker`
    in place of the `Empty` as the control, and passes both through `to_dict()`, `from_dicts()`, the
    executed code of `to_py()` and `plot_survey()` on Matplotlib's noninteractive backend. It repeats
    the round trips and the survey for one instance of every other element class. A process-local
    override of `Empty.to_dict()` that reports the class name shows what else the round trips need.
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

    import warnings
    from unittest.mock import patch

    import amrex.space3d as amr
    import impactx
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from impactx import elements
    from matplotlib.patches import Rectangle

    # ImpactX warns on every to_dict() of ExactSbend, PlaneXYRot, PRot and ThinDipole that it reports
    # angles in radians; to_dicts() and to_py() request degrees and are unaffected.
    warnings.filterwarnings(
        "ignore", message=r".*\.to_dict\(\) has a known bug", category=RuntimeWarning
    )
    # plot_survey() always adds a legend, which is empty for a lattice of skipped elements.
    warnings.filterwarnings("ignore", message="No artists with labels found", category=UserWarning)

    # One instance of every element class other than Empty, with representative finite parameters
    DS, K = 0.3, 0.2
    MULTIPOLES = dict(ds=DS, k_normal=[0.12, K], k_skew=[0.0, 0.02])
    PROFILE = dict(ds=DS, cos_coefficients=[0.8, 0.2], sin_coefficients=[0.0, 0.1])
    CATALOG = {
        "Aperture": dict(aperture_x=0.02, aperture_y=0.03),
        "BeamMonitor": dict(name="monitor", backend="h5"),
        "Buncher": dict(V=0.5, k=K),
        "CFbend": dict(ds=DS, rc=1.2, k=K),
        "ChrAcc": dict(ds=DS, ez=1.0, bz=0.2),
        "ChrDrift": dict(ds=DS),
        "ChrPlasmaLens": dict(ds=DS, k=K),
        "ChrQuad": dict(ds=DS, k=K),
        "ChrSoftQuadrupole": dict(gscale=0.2, **PROFILE),
        "ConstF": dict(ds=DS, kx=K, ky=0.1, kt=0.03),
        "DipEdge": dict(psi=0.05, rc=1.2, g=0.01),
        "Drift": dict(ds=DS, name="drift"),
        "ExactCFbend": MULTIPOLES,
        "ExactDrift": dict(ds=DS),
        "ExactMultipole": MULTIPOLES,
        "ExactQuad": dict(ds=DS, k=K),
        "ExactSbend": dict(ds=DS, phi=12.0),
        "Kicker": dict(xkick=0.001, ykick=0.002),
        "LinearMap": dict(R=amr.SmallMatrix_6x6_F_SI1_double(np.eye(6).tolist())),
        "Marker": dict(name="marker"),
        "Multipole": dict(multipole=3, K_normal=0.1, K_skew=0.02),
        "NonlinearLens": dict(knll=0.001, cnll=0.01),
        "PlaneXYRot": dict(angle=12.0),
        "PolygonAperture": dict(vertices_x=[0.01, 0.0, -0.01, 0.01], vertices_y=[0.0, 0.01, 0.0, 0.0]),
        "PRot": dict(phi_in=5.0, phi_out=-4.0),
        "Programmable": dict(ds=DS),
        "Quad": dict(ds=DS, k=K),
        "QuadEdge": dict(k=K),
        "RFCavity": dict(escale=1.2, freq=1.3e9, phase=12.0, **PROFILE),
        "Sbend": dict(ds=DS, rc=1.2),
        "ShortRF": dict(V=0.3, freq=1.3e9),
        "SoftQuadrupole": dict(gscale=0.2, **PROFILE),
        "SoftSolenoid": dict(bscale=0.2, **PROFILE),
        "Sol": dict(ds=DS, ks=0.2),
        # construction and serialization only name the file; nothing reads it
        "Source": dict(distribution="openPMD", openpmd_path="beam.h5", name="source"),
        "SpinMap": dict(
            v=amr.SmallMatrix_3x1_F_SI1_double([0.0, 0.0, 0.1]),
            A=amr.SmallMatrix_3x6_F_SI1_double(np.zeros((6, 3)).tolist()),
        ),
        "TaperedPL": dict(k=K, taper=0.2),
        "ThinDipole": dict(theta=12.0, rc=1.2),
    }


    def from_dicts(lattice):
        rebuilt = elements.KnownElementsList()
        rebuilt.from_dicts(lattice.to_dicts())
        return rebuilt


    def via_to_py(lattice):
        """Execute the code that to_py() generates and call its get_lattice()."""
        namespace = {}
        exec(compile(lattice.to_py(), "<to_py>", "exec"), namespace)  # noqa: S102 -- the round trip under test
        return namespace["get_lattice"]()


    def same(rebuilt, lattice):
        return len(rebuilt) == len(lattice) and all(
            type(a) is type(b) and a.isclose(b) for a, b in zip(rebuilt, lattice)
        )


    def attempt(function, lattice):
        """'ok' when the round trip rebuilds the lattice, else what went wrong."""
        try:
            rebuilt = function(lattice)
        except Exception as err:  # noqa: BLE001 -- the failure is the observation
            return f"{type(err).__name__}: {' '.join(str(err).split())}"
        return "ok" if same(rebuilt, lattice) else "rebuilt lattice differs"


    def survey(lattice):
        """Rectangles (s, width, height, edge width), legend labels and the rendered figure."""
        fig, ax = plt.subplots(dpi=100)
        lattice.plot_survey(ax=ax)
        fig.canvas.draw()
        patches = []
        for p in ax.patches:
            if not isinstance(p, Rectangle):
                raise TypeError(f"plot_survey() drew a {type(p).__name__}, not a Rectangle")
            patches.append(
                (
                    round(float(p.get_x()), 6),
                    round(p.get_width(), 6),
                    round(p.get_height(), 6),
                    p.get_linewidth(),
                )
            )
        legend = ax.get_legend()
        labels = [t.get_text() for t in legend.get_texts()] if legend else []
        return fig, ax, patches, labels


    def column_pixels(fig, ax, s):
        """Rendered pixels that differ from the white background in a 5-pixel column at s, 0.1 < y < 0.45."""
        image = np.asarray(fig.canvas.buffer_rgba())[..., :3].astype(int)
        (x, y_low), (_, y_high) = ax.transData.transform([(s, 0.1), (s, 0.45)])
        rows = slice(image.shape[0] - round(y_high), image.shape[0] - round(y_low))
        columns = slice(round(x) - 2, round(x) + 3)
        return int((image[rows, columns].sum(axis=-1) < 3 * 250).sum())


    def surveyed(lattice):
        fig, ax, patches, labels = survey(lattice)
        pixels = column_pixels(fig, ax, 0.5)
        plt.close(fig)
        return patches, labels, pixels


    def cell(middle):
        return elements.KnownElementsList(
            [
                elements.Drift(ds=0.5, name="d1"),
                middle,
                elements.Drift(ds=0.5, name="d2"),
                elements.Quad(ds=0.75, k=0.4, name="q"),
            ]
        )


    print(
        f"impactx {impactx.__version__}, matplotlib {matplotlib.__version__}, backend {matplotlib.get_backend()}"
    )
    empty = elements.Empty()
    marker = elements.Marker("station")
    tags = {
        type(el).__name__: el.to_dict()["type"]
        for el in (marker, elements.Drift(ds=0.5), elements.Quad(ds=0.75, k=0.4))
    }
    print(
        f"Empty().to_dict(): observed={empty.to_dict()!r}; expected type 'Empty' (the class name, "
        f"as for {tags}); hasattr(elements, 'None')={hasattr(elements, 'None')}"
    )
    failures = empty.to_dict()["type"] != "Empty"

    # Control: the same lattice with a Marker, the other zero-length no-op, in place of the Empty
    control, lattice = cell(marker), cell(empty)
    for label, function in (
        ("from_dicts(to_dicts())", from_dicts),
        ("to_py(), then its get_lattice()", via_to_py),
    ):
        expected = attempt(function, control)
        if expected != "ok":
            raise RuntimeError(f"control lattice {label}: {expected}")
        observed = attempt(function, lattice)
        failures += observed != "ok"
        print(
            f"Drift, Empty, Drift, Quad {label}: observed={observed}; expected=ok (the Marker lattice gives {expected})"
        )

    control_plot, plot = surveyed(control), surveyed(lattice)
    failures += plot[:2] != control_plot[:2]
    print(
        f"plot_survey() control Drift, Marker, Drift, Quad: rectangles (s, width, height, edge pt) {control_plot[0]}, legend {control_plot[1]}, {control_plot[2]} drawn pixels at s = 0.5 m"
    )
    print(
        f"plot_survey() Drift, Empty, Drift, Quad: observed rectangles {plot[0]}, legend {plot[1]}, {plot[2]} drawn pixels "
        f"at s = 0.5 m; expected those of the control (Empty is on the survey's skip list, as Marker and Drift are)"
    )

    # Process-local override: Empty.to_dict() reports the class name, all else unchanged
    original = elements.Empty.to_dict


    def class_name_tag(element):
        return dict(original(element), type="Empty")


    def class_name_tag_no_name(element):
        d = class_name_tag(element)
        del d["name"]
        return d


    with patch.object(elements.Empty, "to_dict", class_name_tag):
        emitted = next(ln.strip() for ln in lattice.to_py().splitlines() if "elements.Empty" in ln)
        print(
            f"control, Empty.to_dict() overridden to report type 'Empty': from_dicts {attempt(from_dicts, lattice)}; "
            f"to_py() emits {emitted!r}; its get_lattice() {attempt(via_to_py, lattice)}; plot_survey() equals the Marker control: "
            f"{surveyed(lattice)[:2] == control_plot[:2]}"
        )
    with patch.object(elements.Empty, "to_dict", class_name_tag_no_name):
        print(
            f"control, Empty.to_dict() overridden to report type 'Empty' and omit name: from_dicts "
            f"{attempt(from_dicts, lattice)}; to_py(), then its get_lattice() {attempt(via_to_py, lattice)}"
        )

    # Catalog: every other element class, alone in a lattice
    classes = {n: c for n, c in vars(elements).items() if isinstance(c, type) and hasattr(c, "to_dict")}
    if set(classes) - {"Empty"} != set(CATALOG):
        raise RuntimeError(
            f"element classes changed: {sorted((set(classes) - {'Empty'}) ^ set(CATALOG))}"
        )
    # plot_survey() raises KeyError: 'k' for these classes, a separate survey defect
    SURVEY_RAISES = ("ChrSoftQuadrupole", "SoftQuadrupole")
    totals = dict(tag=0, from_dicts=0, to_py=0, survey=0)
    for kind in sorted(CATALOG, key=str.lower):
        element = classes[kind](**CATALOG[kind])
        one = elements.KnownElementsList([element])
        tag = element.to_dict()["type"]
        rows = dict(tag=tag == kind, from_dicts=attempt(from_dicts, one), to_py=attempt(via_to_py, one))
        text = f"type {tag!r}; from_dicts {rows['from_dicts']}; to_py(), then get_lattice() {rows['to_py']}"
        if kind in SURVEY_RAISES:
            text += "; plot_survey() omitted (raises KeyError: 'k')"
        else:
            patches, labels, _ = surveyed(one)
            # drawn under its class name, or skipped by design without a rectangle or legend entry
            rows["survey"] = labels == [kind] if patches else labels == []
            text += f"; plot_survey() {'legend ' + str(labels) if patches else 'skipped'}"
        for key, value in rows.items():
            totals[key] += value is True or value == "ok"
        print(f"catalog {kind}: {text}")
    n = len(CATALOG)
    print(
        f"catalog of the {n} other element classes: type tag equals class name {totals['tag']} of {n}, from_dicts "
        f"{totals['from_dicts']} of {n}, to_py() {totals['to_py']} of {n}, survey legend equals class name or "
        f"skipped {totals['survey']} of {n - len(SURVEY_RAISES)} ({', '.join(SURVEY_RAISES)} omitted; raise KeyError: 'k')"
    )
    print(f"Empty checks that fail (type tag, from_dicts, to_py, survey): {failures} of 4; expected 0")
    print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">survey glyph</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Found<br><small class="bb-scope">lattice round trips and survey glyph</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

