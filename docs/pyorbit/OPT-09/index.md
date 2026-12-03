---
title: "OPT-09: EnvelopeSolver raises NameError in every envelope integration, and match_twiss passes one argument too many"
hide:
  - toc
---

# OPT-09 — `EnvelopeSolver` raises `NameError` in every envelope integration, and `match_twiss` passes one argument too many

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Optics |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on PyORBIT commit [`1f7fce3`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/1f7fce37f08f), committed 2026-11-19 |
| Source | [`matching.py#L1-L6`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/py/orbit/matching/matching.py#L1-L6)<br>[`#L210-L223`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/py/orbit/matching/matching.py#L210-L223)<br>[`#L238-L288`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/py/orbit/matching/matching.py#L238-L288)<br>[`#L290-L311`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/py/orbit/matching/matching.py#L290-L311)<br>[`examples/Matching/match_envelop.py`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/examples/Matching/match_envelop.py)<br>[`tests/examples/matching/test_match_envelop.py#L41`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/tests/examples/matching/test_match_envelop.py#L41)<br>[`pip-tests.sh#L3`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/.github/workflows/pip-tests.sh#L3) |

`orbit.matching.EnvelopeSolver` integrates the beam envelope in `envelope_odeint`, which calls a function `odeint` that the module never imports. `match_root`, the solver for the matched envelope with space charge and dispersion, and every direct envelope integration therefore stop with `NameError` before the first derivative evaluation, and the envelope-matching example shipped with the code fails at its first call. `match_twiss` calls the equally unimported `root` and also passes the beamline as an extra argument, so it raises `TypeError` even when both names are supplied. With `odeint` bound to the SciPy function, `match_root` returns the matched envelope: for a FODO cell with βx = 11.13 m at its start and an emittance of 1 mm·mrad, 3.337 mm, equal to √(βx·ε).

Run `python OPT-09.py`.

??? example "Reproducer: OPT-09.py"

    [Download OPT-09.py](OPT-09.py)

    ```python
    """OPT-09: `EnvelopeSolver` raises `NameError` in every envelope integration, and `match_twiss` passes one argument too many

    `orbit.matching.EnvelopeSolver` integrates the beam envelope in `envelope_odeint`, which calls a function `odeint` that the module never imports. `match_root`, the solver for the matched envelope with space charge and dispersion, and every direct envelope integration therefore stop with `NameError` before the first derivative evaluation, and the envelope-matching example shipped with the code fails at its first call. `match_twiss` calls the equally unimported `root` and also passes the beamline as an extra argument, so it raises `TypeError` even when both names are supplied. With `odeint` bound to the SciPy function, `match_root` returns the matched envelope: for a FODO cell with βx = 11.13 m at its start and an emittance of 1 mm·mrad, 3.337 mm, equal to √(βx·ε).

    The script builds a FODO cell from TEAPOT elements, reads its optics with `Optics().readtwiss_teapot`, and calls `match_root`, `envelope_odeint` and `match_twiss` without space charge or momentum spread. The control binds `odeint` and `root` in the module to the SciPy functions and repeats the calls. The expected envelope at the cell start is sqrt(beta * emittance) with beta from the matrix-lattice Twiss, which `match_root` and `envelope_odeint` then return and `match_twiss` does not reach.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import scipy.integrate
    import scipy.optimize
    from orbit.core.bunch import Bunch
    from orbit.matching import EnvelopeSolver, Optics, matching
    from orbit.teapot import DriftTEAPOT, QuadTEAPOT, TEAPOT_Lattice


    def fodo():
        lattice = TEAPOT_Lattice("fodo")
        for name, kind, length, kq in (
            ("qf", QuadTEAPOT, 0.5, 0.5),
            ("d1", DriftTEAPOT, 2.0, None),
            ("qd", QuadTEAPOT, 0.5, -0.5),
            ("d2", DriftTEAPOT, 2.0, None),
        ):
            node = kind(name)
            node.setLength(length)
            if kq is not None:
                node.addParam("kq", kq)
            lattice.addNode(node)
        lattice.initialize()
        return lattice


    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(1.0)
    beamline = Optics().readtwiss_teapot(fodo(), bunch)
    emit = 1.0e-6
    betx0, bety0 = beamline[0].data["betx"], beamline[0].data["bety"]
    expected = (math.sqrt(betx0 * emit), math.sqrt(bety0 * emit))
    calls = {
        "match_root": lambda s: s.match_root(emit, emit, 0.0, 0.0),
        "envelope_odeint": lambda s: s.envelope_odeint(emit, emit, 0.0, 0.0, expected[0], 0.0, expected[1], 0.0, 0.0, 0.0),
        "match_twiss": lambda s: s.match_twiss(emit, emit, 0.0, 0.0),
    }


    def run(label):
        results = {}
        for name, call in calls.items():
            try:
                out = call(EnvelopeSolver(beamline))
                got = (float(out[0][0]), float(out[2][0]))
                ok = all(abs(g - e) < 1e-6 * e for g, e in zip(got, expected))
                print(f"{label} {name}: envelope at start x {got[0]:.6e} m, y {got[1]:.6e} m; expected {expected[0]:.6e}, {expected[1]:.6e} ({'equal' if ok else 'DIFFERENT'})")
                results[name] = "ok" if ok else "wrong"
            except (NameError, TypeError) as exc:
                print(f"{label} {name}: {type(exc).__name__}: {exc}; expected envelope at start x {expected[0]:.6e} m, y {expected[1]:.6e} m")
                results[name] = type(exc).__name__
        return results


    shipped = run("as shipped:")
    matching.odeint, matching.root = scipy.integrate.odeint, scipy.optimize.root
    control = run("control (odeint and root bound):")
    reproduced = set(shipped.values()) == {"NameError"} and control == {"match_root": "ok", "envelope_odeint": "ok", "match_twiss": "TypeError"}
    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | main (`1f7fce37f08f`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

