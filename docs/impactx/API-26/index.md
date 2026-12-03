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
| Last reproduced | 2026-11-28 on ImpactX release [26.11](https://github.com/BLAST-ImpactX/impactx/tree/26.11) (`f2d3bf8`) |
| Source | [`SoftQuadrupole.py#L77-L80`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/impactx/extensions/SoftQuadrupole.py#L77-L80)<br>[`SoftSolenoid.py#L76-L79`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/impactx/extensions/SoftSolenoid.py#L76-L79)<br>[`RFCavity.py#L82-L85`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/impactx/extensions/RFCavity.py#L82-L85)<br>[`elements.cpp#L2458-L2459`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/elements.cpp#L2458-L2459)<br>[`#L2811-L2812`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/elements.cpp#L2811-L2812)<br>[`#L3146-L3147`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/python/elements.cpp#L3146-L3147)<br>[`RFCavity`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/usage/python.rst#L2621-L2622)<br>[`SoftSolenoid`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/usage/python.rst#L2718-L2721)<br>[`SoftQuadrupole`](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/usage/python.rst#L2846-L2849)<br>[element initializer](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/src/initialization/InitElement.cpp#L305-L384)<br>[`quadrupole_softedge` parameters](https://github.com/BLAST-ImpactX/impactx/blob/f2d3bf8f8a6fc46870957067d4b611ab9b0aa2ef/docs/source/usage/parameters.rst#L1659-L1671) |

The Python documentation lists the `cos_coefficients` and `sin_coefficients` arguments of `SoftQuadrupole`, `SoftSolenoid` and `RFCavity` as optional, with built-in default on-axis profiles (a tanh-fringe quadrupole, a thin-shell solenoid and a 9-cell TESLA cavity), and the constructor signatures show both as `None`. Omitting both, or passing `None`, raises `TypeError: incompatible constructor arguments`, because the Python wrapper forwards neither array and the compiled constructor requires both. An inputs file that omits them gets the documented default profiles of 25, 35 and 25 Fourier terms, and passing those arrays explicitly constructs the same element.

Run `python API-26.py`.

??? example "Reproducer: API-26.py"

    [Download API-26.py](API-26.py)

    ```python
    """API-26: Python `SoftQuadrupole`, `SoftSolenoid` and `RFCavity` constructors reject the documented default field profile

    The Python documentation lists the `cos_coefficients` and `sin_coefficients` arguments of
    `SoftQuadrupole`, `SoftSolenoid` and `RFCavity` as optional, with built-in default on-axis profiles
    (a tanh-fringe quadrupole, a thin-shell solenoid and a 9-cell TESLA cavity), and the constructor
    signatures show both as `None`. Omitting both, or passing `None`, raises `TypeError: incompatible
    constructor arguments`, because the Python wrapper forwards neither array and the compiled
    constructor requires both. An inputs file that omits them gets the documented default profiles of
    25, 35 and 25 Fourier terms, and passing those arrays explicitly constructs the same element.

    The script loads an inputs file with a `quadrupole_softedge`, a `solenoid_softedge` and an
    `rfcavity` element that give no coefficients, which yields the documented default profiles. It then
    calls each Python constructor with the same parameters, once omitting both arrays and once passing
    `None` for both, as the documented signature shows. Passing the default arrays explicitly is the
    control: it constructs an element equal to the one the inputs file gives.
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
    from importlib.metadata import version

    from impactx import ImpactX, elements

    # Python class, inputs-file type and the element parameters shared by both routes
    CASES = (
        ("SoftQuadrupole", "quadrupole_softedge", dict(ds=0.5, gscale=1.0)),
        ("SoftSolenoid", "solenoid_softedge", dict(ds=0.5, bscale=1.0)),
        ("RFCavity", "rfcavity", dict(ds=0.5, escale=1.0, freq=1.3e9, phase=0.0)),
    )
    NAMES = ("q", "s", "r")


    def without_name(el):
        return {k: v for k, v in el.to_dict().items() if k != "name"}


    def construct(cls, **kwargs):
        try:
            el = cls(**kwargs)
        except Exception as err:  # noqa: BLE001 -- the failure is the observation
            first = str(err).splitlines()[0].removesuffix(" The following argument types are supported:")
            return None, f"{type(err).__name__}: {first}"
        return el, None


    print(f"impactx-noacc {version('impactx-noacc')}")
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
        for n, (_cls, kind, params) in zip(NAMES, CASES):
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

        for (cls_name, kind, params), default in zip(CASES, defaults):
            cls = getattr(elements, cls_name)
            cos, sin = list(default.cos_coefficients), list(default.sin_coefficients)
            signature = inspect.signature(cls.__init__).parameters
            print(
                f"{cls_name}: Python signature cos_coefficients={signature['cos_coefficients'].default!r} "
                f"sin_coefficients={signature['sin_coefficients'].default!r}; inputs-file {kind} without "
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
    finally:
        sim.finalize()

    print(f"constructor calls that do not give the default profile: {failures} of {2 * len(CASES)}; expected 0")
    print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

