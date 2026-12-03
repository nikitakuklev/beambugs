---
title: "IO-33: MAD-X export turns mixed-order thin Multipole steering into reference bending"
hide:
  - toc
---

# IO-33 — MAD-X export turns mixed-order thin Multipole steering into reference bending

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on xtrack release [v0.119.3](https://github.com/xsuite/xtrack/tree/v0.119.3) (`c311462`) |
| Tags | <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [`multipole_to_mad_str`, mad_writer.py:317–360](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/mad_writer.py#L317-L360)<br>[`Line.to_madx_sequence`, line.py:883–900](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/line.py#L883-L900)<br>[TWISS `tmmult`, twiss.f90:5346–5358](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/twiss.f90#L5346-L5358)<br>[TRACK `ttmult`, trrun.f90:1208–1213](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/trrun.f90#L1208-L1213)<br>[SURVEY, survey.f90:494–521](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/7998e738eca575c82a424138517c2a17115f3cdb/src/survey.f90#L494-L521) |

Exporting a line to a MAD-X sequence writes a straight thin Multipole (hxl = 0) whose strength arrays extend beyond the dipole order as a MAD-X MULTIPOLE with angle = 0, where KNL[0] and KSL[0] act as reference-orbit bending instead of steering. Normal and skew steering then vanish from MAD-X TWISS, TRACK and PTC trajectories. With a 0.2000 m⁻¹ integrated quadrupole term, dipole strengths KNL[0] = 50.00 μrad and KSL[0] = −30.00 μrad followed by a 10.00 m drift give zero exit coordinates instead of x = −0.5000 mm and y = −0.3000 mm, and the exported survey turns by −50.00 μrad. An impulse oracle and an equivalent corrector-plus-multipole export establish the correct result; Multipoles with length-one strength arrays export correctly.

Run `python IO-33.py`.

??? example "Reproducer: IO-33.py"

    [Download IO-33.py](IO-33.py)

    ```python
    """IO-33: MAD-X export turns mixed-order thin Multipole steering into reference bending

    Exporting a line to a MAD-X sequence writes a straight thin Multipole (hxl = 0) whose strength arrays extend beyond the dipole order as a MAD-X MULTIPOLE with angle = 0, where KNL[0] and KSL[0] act as reference-orbit bending instead of steering. Normal and skew steering then vanish from MAD-X TWISS, TRACK and PTC trajectories. With a 0.2000 m⁻¹ integrated quadrupole term, dipole strengths KNL[0] = 50.00 μrad and KSL[0] = −30.00 μrad followed by a 10.00 m drift give zero exit coordinates instead of x = −0.5000 mm and y = −0.3000 mm, and the exported survey turns by −50.00 μrad. An impulse oracle and an equivalent corrector-plus-multipole export establish the correct result; Multipoles with length-one strength arrays export correctly.

    Setup: Needs cpymad (MAD-X), and runs on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

    The script exports zero-length Multipoles with steering plus quadrupole, sextupole or padded zero terms, followed by a drift, and tracks one proton in native Xtrack and in MAD-X TWISS, TRACK and PTC. The expected exit is the integrated multipole impulse followed by the drift, with TRACK's exact drift accounted for; centered differences give the steering response. Controls are dipole-only and pure higher-order Multipoles, an off-axis ray, and the same field split into a corrector and a colocated multipole, whose export also keeps a straight survey.
    """

    import importlib
    import json
    import math
    import os
    import platform
    from importlib.metadata import version
    from pathlib import Path
    from tempfile import TemporaryDirectory

    for _name in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[_name] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import xobjects as xo
    import xtrack as xt
    from cpymad.madx import Madx

    xo.settings.allow_kernel_compilation = False
    PC = 7e12
    DRIFT = 10.0
    CTX = xo.ContextCpu(omp_num_threads=0)
    ZERO = (0.0, 0.0, 0.0, 0.0)


    def analytic(knl, ksl, initial, exact_drift=False):
        # Impulse dpx = -Re F, dpy = +Im F with F = sum (knl[n] + i ksl[n]) z^n/n!,
        # z = x + i y, then the drift (paraxial, or exact for MAD-X TRACK).
        x, px, y, py = initial
        z = complex(x, y)
        field = sum(complex(b, a) * z**n / math.factorial(n) for n, (b, a) in enumerate(zip(knl, ksl)))
        px -= field.real
        py += field.imag
        ps = math.sqrt(1 - px**2 - py**2) if exact_drift else 1.0
        return np.array([x + DRIFT * px / ps, px, y + DRIFT * py / ps, py])


    def make_line(knl, ksl, split=False):
        elements = {}
        if split:
            elements["c"] = xt.Multipole(knl=[knl[0]], ksl=[ksl[0]], hxl=0)
            elements["m"] = xt.Multipole(knl=[0, *knl[1:]], ksl=[0, *ksl[1:]], hxl=0)
        else:
            elements["m"] = xt.Multipole(knl=knl, ksl=ksl, hxl=0)
        elements["d"] = xt.Drift(length=DRIFT, model="expanded")
        return xt.Line(elements=elements)


    def native(line, initial):
        p = xt.Particles(_context=CTX, p0c=PC, x=initial[0], px=initial[1], y=initial[2], py=initial[3])
        for element in line._elements:
            element.track(p)
        assert p.state[0] == 1
        return np.array([p.x[0], p.px[0], p.y[0], p.py[0]])


    def madx(source, initial, extra=False):
        x, px, y, py = initial
        with TemporaryDirectory() as scratch, Madx(stdout=False, cwd=scratch) as mad:
            mad.input(source)
            mad.beam(particle="proton", pc=PC / 1e9)
            mad.use(sequence="seq")
            tw = mad.twiss(betx=10, bety=12, x=x, px=px, y=y, py=py)
            out = {"TWISS": np.array([tw.x[-1], tw.px[-1], tw.y[-1], tw.py[-1]])}
            mad.input("track, onepass=true, onetable=true, file=false; "
                      f"start, x={x:.17g}, px={px:.17g}, y={y:.17g}, py={py:.17g}; "
                      "run, turns=1; endtrack;")
            t = mad.table.trackone
            assert t.turn[-1] == 1 and abs(t.s[-1] - DRIFT) < 1e-14
            out["TRACK"] = np.array([t.x[-1], t.px[-1], t.y[-1], t.py[-1]])
            if extra:
                mad.input("ptc_create_universe; ptc_create_layout, model=2, method=6, nst=5, exact=false; "
                          f"ptc_start, x={x:.17g}, px={px:.17g}, y={y:.17g}, py={py:.17g}; "
                          "ptc_track, icase=4, onetable=true, dump=false; ptc_track_end; ptc_end;")
                t = mad.table.trackone
                out["PTC"] = np.array([t.x[-1], t.px[-1], t.y[-1], t.py[-1]])
                s = mad.survey()
                out["survey_X_theta"] = np.array([s.x[-1], s.theta[-1]])
            return out


    def fmt(v):
        return "(" + ",".join(f"{c:.6e}" for c in v) + ")"


    def case(label, knl, ksl, initial=ZERO, split=False, extra=False, must_pass=False):
        line = make_line(knl, ksl, split)
        values = {"native": native(line, initial), **madx(line.to_madx_sequence("seq"), initial, extra)}
        for engine, observed in values.items():
            if engine == "survey_X_theta":
                s = line.survey()
                expected = np.array([float(s.X[-1]), float(s.theta[-1])])
                ok = np.max(np.abs(observed - expected)) <= 1e-15
                print(f"{label} survey (X,theta): observed={fmt(observed)} expected={fmt(expected)} "
                      "derivation=native survey with hxl=0")
            else:
                expected = analytic(knl, ksl, initial, exact_drift=engine == "TRACK")
                ok = np.max(np.abs(observed - expected)) <= 2e-18
                print(f"{label} {engine} (x,px,y,py): observed={fmt(observed)} expected={fmt(expected)} "
                      f"derivation=multipole impulse then {DRIFT:.2f}_m drift")
            if must_pass or engine == "native":
                assert ok, (label, engine)
            values[engine] = (observed, ok)
        return values


    def main():
        print(f"RUNTIME python={platform.python_version()} cpymad={version('cpymad')} "
              "context=ContextCpu(serial) double compilation=forbidden")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")
        a, b = 50e-6, -30e-6
        failures = []
        for label, knl, ksl, kw in (
            ("normal+quadrupole", [a, 0.2], [0.0, 0.0], dict(extra=True)),
            ("skew+quadrupole", [0.0, 0.2], [b, 0.0], {}),
            ("combined+quadrupole", [a, 0.2], [b, 0.0], dict(extra=True)),
            ("combined+sextupole", [a, 0.0, 0.6], [b, 0.0, -0.3], {}),
            ("combined+quadrupole_off_axis", [a, 0.2], [b, 0.0], dict(initial=(0.002, 0.0, -0.001, 0.0))),
            ("combined+padded_zero", [a, 0.0], [b, 0.0], {}),
        ):
            values = case(label, knl, ksl, **kw)
            failures += [f"{label}/{e}" for e, (_, ok) in values.items() if e != "native" and not ok]
        case("CONTROL dipole_only", [a], [b], extra=True, must_pass=True)
        case("CONTROL higher_only_off_axis", [0.0, 0.2], [0.0, 0.0], initial=(0.002, 0.0, -0.001, 0.0),
             must_pass=True)
        case("CONTROL corrector_plus_colocated_multipole", [a, 0.2], [b, 0.0], split=True, extra=True,
             must_pass=True)

        # At x = y = 0 higher orders vanish: d(px)/d(knl[0]) = -1, d(py)/d(ksl[0]) = +1.
        eps = 1e-7
        for component, index, target in (("normal", 1, -1.0), ("skew", 3, 1.0)):
            pair = []
            for sign in (-1, 1):
                knl = [sign * eps if component == "normal" else 0.0, 0.2]
                ksl = [sign * eps if component == "skew" else 0.0, 0.0]
                line = make_line(knl, ksl)
                pair.append({"native": native(line, ZERO), **madx(line.to_madx_sequence("seq"), ZERO)})
            for engine in ("native", "TWISS", "TRACK"):
                derivative = (pair[1][engine][index] - pair[0][engine][index]) / (2 * eps)
                print(f"RESPONSE {component} {engine}: observed={derivative:.10g} expected={target} "
                      "derivation=centered difference of the steering coefficient")

        libraries = sorted({row.split()[-1] for row in Path("/proc/self/maps").read_text().splitlines()
                            if "/xsuite/lib/" in row and ".so" in row})
        print("KERNEL_LIBRARIES", json.dumps(libraries))
        print(f"COUNTS observed_failing_comparisons={len(failures)} expected=0: {failures}")
        print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial; cpymad 1.19.0, MAD-X 5.09.03 ordinary Twiss and TRACK |
| Confirmed<br><small class="bb-scope">thin hxl=0 Multipole steering and reference geometry on MAD-X export</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), Xsuite 0.69.0 head set, serial prebuilt kernels (compilation forbidden), CPU, double; cpymad 1.19.0, MAD-X 5.09.03 |

