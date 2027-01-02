---
title: "API-26: Python SoftQuadrupole, SoftSolenoid and RFCavity constructors reject the documented default field profile"
hide:
  - toc
---

# API-26 — Python `SoftQuadrupole`, `SoftSolenoid` and `RFCavity` constructors reject the documented default field profile

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`SoftQuadrupole.py#L77-L80`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/extensions/SoftQuadrupole.py#L77-L80)<br>[`SoftSolenoid.py#L76-L79`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/extensions/SoftSolenoid.py#L76-L79)<br>[`RFCavity.py#L82-L85`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/extensions/RFCavity.py#L82-L85)<br>[`__init__.py#L38-L46`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/impactx/__init__.py#L38-L46)<br>[`elements.cpp#L2458-L2459`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L2458-L2459)<br>[`#L2811-L2812`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L2811-L2812)<br>[`#L3146-L3147`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L3146-L3147)<br>[`#L3236-L3265`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L3236-L3265)<br>[keyword-only constructors contract](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/install/upgrade.rst#L156-L168)<br>[`RFCavity`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2675-L2676)<br>[`SoftSolenoid`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2772-L2775)<br>[`SoftQuadrupole`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2900-L2903)<br>[`ChrSoftQuadrupole`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2922-L2943)<br>[`#L2916`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/python.rst#L2916)<br>[element initializer](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitElement.cpp#L305-L405)<br>[`quadrupole_softedge`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L1659-L1671)<br>[`quadrupole_softedge_chromatic`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L1737-L1749) |

The Python documentation marks `cos_coefficients` and `sin_coefficients` optional with built-in default on-axis profiles for `SoftQuadrupole`, `ChrSoftQuadrupole`, `SoftSolenoid` and `RFCavity`, and also documents raw field-data keywords (`z`, `gradient_on_axis`, `ncoef`) for `ChrSoftQuadrupole`. Calling any of the four constructors with both coefficient arrays omitted or `None` raises `TypeError: incompatible constructor arguments`, because the compiled constructors require both arrays; `ChrSoftQuadrupole` has no Python wrapper, so it also rejects `z`, `gradient_on_axis` and `ncoef`. An inputs file omitting coefficients builds the documented defaults of 25, 25, 35 and 25 Fourier terms, and passing those arrays explicitly constructs equal elements; `SoftQuadrupole` accepts the raw field-data keywords.

Run `python API-26.py`.

??? example "Reproducer: API-26.py"

    [Download API-26.py](API-26.py)

    ```python
    """API-26: Python `SoftQuadrupole`, `SoftSolenoid` and `RFCavity` constructors reject the documented default field profile

    The Python documentation marks `cos_coefficients` and `sin_coefficients` optional with built-in
    default on-axis profiles for `SoftQuadrupole`, `ChrSoftQuadrupole`, `SoftSolenoid` and `RFCavity`,
    and also documents raw field-data keywords (`z`, `gradient_on_axis`, `ncoef`) for
    `ChrSoftQuadrupole`. Calling any of the four constructors with both coefficient arrays omitted or
    `None` raises `TypeError: incompatible constructor arguments`, because the compiled constructors
    require both arrays; `ChrSoftQuadrupole` has no Python wrapper, so it also rejects `z`,
    `gradient_on_axis` and `ncoef`. An inputs file omitting coefficients builds the documented defaults
    of 25, 25, 35 and 25 Fourier terms, and passing those arrays explicitly constructs equal elements;
    `SoftQuadrupole` accepts the raw field-data keywords.

    The script loads an inputs file with a `quadrupole_softedge`, a `quadrupole_softedge_chromatic`, a
    `solenoid_softedge` and an `rfcavity` element without coefficients, which yields the documented
    default profiles. It then calls each Python constructor with the same parameters, once omitting
    both arrays and once passing `None` for both, and also passes the documented raw field-data
    keywords (`z`, `gradient_on_axis`, `ncoef`) to `ChrSoftQuadrupole`. Passing the default arrays
    explicitly to each class and passing the raw field-data keywords to `SoftQuadrupole` are the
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

    import inspect
    import sys
    import tempfile

    import impactx
    from impactx import ImpactX, elements

    # Python class, inputs-file type and the element parameters shared by both routes
    CASES = (
        ("SoftQuadrupole", "quadrupole_softedge", dict(ds=0.5, gscale=1.0)),
        ("ChrSoftQuadrupole", "quadrupole_softedge_chromatic", dict(ds=0.5, gscale=1.0)),
        ("SoftSolenoid", "solenoid_softedge", dict(ds=0.5, bscale=1.0)),
        ("RFCavity", "rfcavity", dict(ds=0.5, escale=1.0, freq=1.3e9, phase=0.0)),
    )
    NAMES = ("q", "c", "s", "r")


    def without_name(el):
        return {k: v for k, v in el.to_dict().items() if k != "name"}


    def construct(cls, **kwargs):
        try:
            el = cls(**kwargs)
        except Exception as err:  # noqa: BLE001 -- the failure is the observation
            first = str(err).splitlines()[0].removesuffix(" The following argument types are supported:")
            return None, f"{type(err).__name__}: {first}"
        return el, None


    def signature_summary(cls):
        try:
            params = inspect.signature(cls.__init__).parameters
        except ValueError:
            return "compiled builtin (no Python wrapper; cos_coefficients and sin_coefficients required)"
        return (
            f"cos_coefficients={params['cos_coefficients'].default!r} "
            f"sin_coefficients={params['sin_coefficients'].default!r}"
        )


    print(f"impactx {impactx.__version__}")
    sim = ImpactX()
    sim.particle_shape = 1
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.tiny_profiler = False
    sim.memory_profiler = False
    sim.verbose = 0
    sim.init_grids()
    failures = 0
    try:
        # Inputs-file route: each array is documented as optional with a default profile, and the
        # element initializer starts from the class's default coefficients and keeps them when the
        # key is absent.
        lines = [f"lattice.elements = {' '.join(NAMES)}"]
        for n, (_cls, kind, params) in zip(NAMES, CASES, strict=True):
            lines.append(f"{n}.type = {kind}")
            lines += [f"{n}.{key} = {value!r}" for key, value in params.items()]
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "inputs_softedge.in")
            with open(path, "w") as f:
                f.write("\n".join(lines) + "\n")
            sim.load_inputs_file(path)
            sys.stdout.flush()  # the initializer prints a status line from C++
            sim.init_lattice_elements_from_inputs()
        defaults = list(sim.lattice)

        for (cls_name, kind, params), default in zip(CASES, defaults, strict=True):
            cls = getattr(elements, cls_name)
            cos, sin = list(default.cos_coefficients), list(default.sin_coefficients)
            print(
                f"{cls_name}: Python signature {signature_summary(cls)}; inputs-file {kind} without "
                f"coefficients: {len(cos)} cosine and {len(sin)} sine terms"
            )
            # Control: the default arrays passed explicitly give the inputs-file element.
            el, error = construct(cls, **params, cos_coefficients=cos, sin_coefficients=sin)
            assert error is None and without_name(el) == without_name(default), (cls_name, error)
            print("  control, default arrays passed explicitly: constructs, equal to the inputs-file element")
            for label, extra in (
                ("both arrays omitted", {}),
                ("both arrays None", dict(cos_coefficients=None, sin_coefficients=None)),
            ):
                el, error = construct(cls, **params, **extra)
                equal = error is None and without_name(el) == without_name(default)
                failures += not equal
                observed = error if error else f"constructs, equal to the inputs-file element: {equal}"
                print(
                    f"  {label}: observed={observed}; expected=constructs with the default profile "
                    f"({len(cos)}/{len(sin)} terms), equal to the inputs-file element"
                )

        # Raw on-axis field-data conversion keywords documented for both SoftQuadrupole and
        # ChrSoftQuadrupole (python.rst): z, gradient_on_axis, ncoef -> Fourier coefficients.
        z_grid = [-0.25 + 0.5 * i / 20 for i in range(21)]
        g_grid = [1.0] * 21
        field_kwargs = dict(ds=0.5, gscale=1.0, z=z_grid, gradient_on_axis=g_grid, ncoef=5)
        sq_field, sq_err = construct(elements.SoftQuadrupole, **field_kwargs)
        assert sq_err is None and sq_field is not None and len(sq_field.cos_coefficients) == 5, sq_err
        print(
            "SoftQuadrupole raw field-data control (z, gradient_on_axis, ncoef): constructs with "
            f"{len(sq_field.cos_coefficients)} cosine and {len(sq_field.sin_coefficients)} sine terms"
        )
        csq_field, csq_err = construct(elements.ChrSoftQuadrupole, **field_kwargs)
        csq_ok = (
            csq_err is None
            and csq_field is not None
            and list(csq_field.cos_coefficients) == list(sq_field.cos_coefficients)
            and list(csq_field.sin_coefficients) == list(sq_field.sin_coefficients)
        )
        failures += not csq_ok
        observed = csq_err if csq_err else f"constructs, matching SoftQuadrupole: {csq_ok}"
        print(
            f"ChrSoftQuadrupole raw field-data (z, gradient_on_axis, ncoef): observed={observed}; "
            "expected=constructs with 5/5 Fourier terms matching SoftQuadrupole"
        )
    finally:
        sim.finalize()

    total_checks = 2 * len(CASES) + 1
    print(f"documented constructor calls that fail: {failures} of {total_checks}; expected 0")
    print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

