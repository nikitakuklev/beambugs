---
title: "IO-32: MAD-X export writes thick-magnet multipoles that TWISS and TRACK ignore"
hide:
  - toc
---

# IO-32 — MAD-X export writes thick-magnet multipoles that TWISS and TRACK ignore

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`_knl_ksl_to_mad`, mad_writer.py:96–128](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/mad_writer.py#L96-L128)<br>[Bend](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/mad_writer.py#L479)<br>[Sextupole](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/mad_writer.py#L512)<br>[Octupole](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/mad_writer.py#L541)<br>[Quadrupole](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/mad_writer.py#L570)<br>[`_HasKnlKsl`, _common.py:398–412](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/_common.py#L398-L412)<br>[`Line.to_madx_sequence`, line.py:883–902](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/line.py#L883-L902)<br>[reserves thick-element KNL/KSL for PTC, which spreads them over the length, ptc-general.tex:472–516](https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/3865cb633e66fb4cf53d2f37b00c919dbd6ab495/doc/latexuguide/ptc-general.tex#L472-L516) |

Exporting a line to a MAD-X sequence writes integrated additional multipoles (`KNL`, `KSL`) of thick `Bend`, `RBend`, `Sextupole`, `Octupole`, and `Multipole` elements, and higher orders of thick `Quadrupole` elements, onto the thick MAD-X element without warning. MAD-X PTC applies these arrays, while MAD-X `TWISS` and direct `TRACK` ignore them. For a 7.000 GeV/c proton at (x, y) = (3.000, 2.000) mm entering a 1.400 m quadrupole with gradient k₁ = 0.4000 m⁻² and `KNL[2]` = 0.02000 m⁻², native tracking and an explicit thin-lens MAD-X sequence shift exit vertical normalized momentum pᵧ by 0.1311 μrad, whereas exported `TWISS` and `TRACK` return the clean quadrupole orbit. Normal and skew orders 0 to 5 behave alike.

Run `python IO-32.py`.

??? example "Reproducer: IO-32.py"

    [Download IO-32.py](IO-32.py)

    ```python
    """IO-32: MAD-X export writes thick-magnet multipoles that TWISS and TRACK ignore

    Exporting a line to a MAD-X sequence writes integrated additional multipoles (`KNL`, `KSL`) of thick `Bend`, `RBend`, `Sextupole`, `Octupole`, and `Multipole` elements, and higher orders of thick `Quadrupole` elements, onto the thick MAD-X element without warning. MAD-X PTC applies these arrays, while MAD-X `TWISS` and direct `TRACK` ignore them. For a 7.000 GeV/c proton at (x, y) = (3.000, 2.000) mm entering a 1.400 m quadrupole with gradient k₁ = 0.4000 m⁻² and `KNL[2]` = 0.02000 m⁻², native tracking and an explicit thin-lens MAD-X sequence shift exit vertical normalized momentum pᵧ by 0.1311 μrad, whereas exported `TWISS` and `TRACK` return the clean quadrupole orbit. Normal and skew orders 0 to 5 behave alike.

    Setup: Requires `cpymad` (MAD-X) and SciPy, and runs on Linux so the script can list loaded prebuilt libraries through `/proc/self/maps`.

    For each family, order, and polarity, the script exports a field-free thick host carrying one embedded coefficient and tracks one ray in MAD-X `TWISS`, direct `TRACK` (`Quadrupole` and `Bend`), and PTC. The expected exit comes from the analytic multipole impulse between half bodies, which native tracking and a handwritten thin-lens MAD-X sequence reproduce; PTC is compared against DOP853 integration of the uniformly distributed field. A finite-gradient quadrupole with an embedded normal or skew sextupole error checks the realistic magnitude.
    """

    import importlib
    import json
    import math
    import os
    import platform
    import tempfile
    from importlib.metadata import version
    from pathlib import Path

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
    from scipy.integrate import solve_ivp

    xo.settings.allow_kernel_compilation = False
    CTX = xo.ContextCpu(omp_num_threads=0)
    LENGTH = 0.8
    INITIAL = np.array([0.003, 0.0, 0.002, 0.0])
    PC = 7e9


    def kick(position, order, strength, skew):
        # F = (KNL + i KSL) z^n / n! with z = x + i y; dpx = -Re F, dpy = +Im F
        # for a positive reference charge.
        value = strength * (1j if skew else 1) * complex(*position) ** order / math.factorial(order)
        return np.array([-value.real, value.imag])


    def half_body(ray, length, gradient=0.0):
        # Exact thick-quadrupole transfer (focusing in x, defocusing in y) or drift.
        out = np.array(ray, dtype=float)
        if gradient == 0:
            out[[0, 2]] += length * out[[1, 3]]
            return out
        k = math.sqrt(gradient)
        for i, c, s, sign in ((0, math.cos(k * length), math.sin(k * length), -1),
                               (2, math.cosh(k * length), math.sinh(k * length), 1)):
            out[i] = c * ray[i] + s / k * ray[i + 1]
            out[i + 1] = sign * k * s * ray[i] + c * ray[i + 1]
        return out


    def impulse_oracle(length, order, strength, skew, gradient=0.0):
        mid = half_body(INITIAL, length / 2, gradient)
        mid[[1, 3]] += kick(mid[[0, 2]], order, strength, skew)
        return half_body(mid, length / 2, gradient)


    def uniform_oracle(length, order, strength, skew, gradient=0.0):
        # PTC spreads thick-element KNL/KSL uniformly over the body length.
        def rhs(_, r):
            f = kick(r[[0, 2]], order, strength, skew) / length
            return [r[1], -gradient * r[0] + f[0], r[3], gradient * r[2] + f[1]]
        sol = solve_ivp(rhs, (0, length), INITIAL, method="DOP853", rtol=3e-14, atol=1e-18)
        assert sol.success
        return sol.y[:, -1]


    def native(element):
        p = xt.Particles(_context=CTX, p0c=PC, x=INITIAL[0], px=INITIAL[1], y=INITIAL[2], py=INITIAL[3])
        element.track(p)
        assert p.state[0] == 1
        return np.array([p.x[0], p.px[0], p.y[0], p.py[0]])


    def madx(source, *, track=False, ptc=False, nst=20):
        x, px, y, py = INITIAL
        with tempfile.TemporaryDirectory() as scratch, Madx(stdout=False, cwd=scratch) as mad:
            mad.input(source)
            mad.beam(particle="proton", pc=PC / 1e9)
            mad.use(sequence="seq")
            tw = mad.twiss(betx=10, bety=12, x=x, px=px, y=y, py=py)
            out = {"TWISS": np.array([float(tw[c][-1]) for c in ("x", "px", "y", "py")]),
                   "parsed": {n: list(getattr(mad.elements.m, n, [])) for n in ("knl", "ksl")}}
            if track:
                mad.input("track, onepass=true, onetable=true, file=false; "
                          f"start,x={x:.17g},px={px:.17g},y={y:.17g},py={py:.17g}; "
                          "run,turns=1; endtrack;")
                tab = mad.table.trackone
                out["TRACK"] = np.array([float(tab[c][-1]) for c in ("x", "px", "y", "py")])
            if ptc:
                mad.input("ptc_create_universe; "
                          f"ptc_create_layout,model=1,method=6,nst={nst},exact=false; "
                          f"ptc_start,x={x:.17g},px={px:.17g},y={y:.17g},py={py:.17g}; "
                          "ptc_track,icase=4,onetable=true,dump=false; ptc_track_end; ptc_end;")
                tab = mad.table.trackone
                out["PTC"] = np.array([float(tab[c][-1]) for c in ("x", "px", "y", "py")])
            return out


    def explicit_lens(length, order, strength, skew, gradient=0.0):
        # Two half bodies around a thin lens. A dipole term needs a KICKER: MAD-X
        # reads a normal dipole MULTIPOLE without angle as reference bending.
        if order == 0:
            lens = f"kicker,hkick={0 if skew else -strength:.17g},vkick={strength if skew else 0:.17g}"
        else:
            lens = f"multipole,{'ksl' if skew else 'knl'}={{{','.join(['0'] * order + [f'{strength:.17g}'])}}}"
        return (f"seq:sequence,l={length:.17g},refer=centre; "
                f"a:quadrupole,l={length / 2:.17g},k1={gradient:.17g},at={length / 4:.17g}; "
                f"m:{lens},at={length / 2:.17g}; "
                f"b:quadrupole,l={length / 2:.17g},k1={gradient:.17g},at={3 * length / 4:.17g}; "
                "endsequence;")


    def check(label, observed, expected, tol):
        err = float(np.max(np.abs(np.asarray(observed) - expected)))
        assert err <= tol, (label, observed, expected, err)


    def fmt(v):
        return "(" + ",".join(f"{c:.6e}" for c in v) + ")"


    def main():
        print(f"RUNTIME python={platform.python_version()} cpymad={version('cpymad')} "
              f"scipy={version('scipy')} context=ContextCpu(serial) double compilation=forbidden")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")

        lost = total = 0
        families = (xt.Quadrupole, xt.Bend, xt.Sextupole, xt.Octupole)
        for family in families:
            for order in range(6):
                if family is xt.Quadrupole and order == 0:
                    continue  # quadrupole dipole steering: same writer path, recorded separately
                # Equal 2 urad kick magnitude at the launch point for every order.
                strength = 2e-6 * math.factorial(order) / abs(complex(0.003, 0.002)) ** order
                for skew in (False, True):
                    arr = [0.0] * order + [strength]
                    element = family(length=LENGTH, model="drift-kick-drift-expanded",
                                     integrator="uniform", num_multipole_kicks=1,
                                     **{"ksl" if skew else "knl": arr})
                    source = xt.Line(elements={"m": element}).to_madx_sequence("seq")
                    expected = impulse_oracle(LENGTH, order, strength, skew)
                    label = f"{family.__name__} {'KSL' if skew else 'KNL'}[{order}]"
                    check(label + " native", native(element), expected, 2e-17)
                    control = madx(explicit_lens(LENGTH, order, strength, skew), track=True)
                    check(label + " explicit TWISS", control["TWISS"], expected, 2e-16)
                    check(label + " explicit TRACK", control["TRACK"], expected, 2e-12)
                    thick = madx(source, track=family in families[:2], ptc=True)
                    assert thick["parsed"]["ksl" if skew else "knl"][order] == strength
                    check(label + " PTC", thick["PTC"], uniform_oracle(LENGTH, order, strength, skew), 2e-16)
                    for engine in ("TWISS", "TRACK"):
                        if engine not in thick:
                            continue
                        total += 1
                        inactive = np.max(np.abs(thick[engine] - INITIAL)) <= 2e-15
                        lost += bool(inactive and np.max(np.abs(thick[engine] - expected)) > 1e-7)
                        print(f"{label} {engine}: observed={fmt(thick[engine])} expected={fmt(expected)} "
                              "derivation=half body, impulse -Re/+Im[(KNL+iKSL)z^n/n!], half body; "
                              "native, explicit-lens MAD-X and PTC(uniform field) agree")

        for skew in (False, True):
            length, gradient, strength = 1.4, 0.4, 0.02
            kw = {"ksl" if skew else "knl": [0, 0, strength]}
            common = dict(length=length, k1=gradient, model="mat-kick-mat", integrator="uniform",
                          num_multipole_kicks=1)
            element = xt.Quadrupole(**common, **kw)
            expected = impulse_oracle(length, 2, strength, skew, gradient)
            clean = half_body(INITIAL, length, gradient)
            check("realistic native", native(element), expected, 2e-17)
            check("realistic clean native", native(xt.Quadrupole(**common)), clean, 2e-17)
            control = madx(explicit_lens(length, 2, strength, skew, gradient), track=True)
            check("realistic explicit TWISS", control["TWISS"], expected, 2e-16)
            check("realistic explicit TRACK", control["TRACK"], expected, 2e-12)
            thick = madx(xt.Line(elements={"m": element}).to_madx_sequence("seq"),
                         track=True, ptc=True, nst=80)
            check("realistic PTC", thick["PTC"], uniform_oracle(length, 2, strength, skew, gradient), 2e-16)
            for engine in ("TWISS", "TRACK"):
                total += 1
                tol = 2e-16 if engine == "TWISS" else 2e-12
                same_as_clean = np.max(np.abs(thick[engine] - clean)) <= tol
                lost += bool(same_as_clean)
                print(f"REALISTIC quadrupole p0c={PC / 1e9:.3f}GeV k1=0.4/m L=1.4m "
                      f"{'KSL' if skew else 'KNL'}[2]=0.02/m^2 "
                      f"{engine}: observed={fmt(thick[engine])} expected={fmt(expected)} "
                      f"clean_quadrupole={fmt(clean)} omitted_change={fmt(expected - clean)} "
                      "derivation=exact quadrupole halves around the sextupole impulse")

        libraries = sorted({row.split()[-1] for row in Path("/proc/self/maps").read_text().splitlines()
                            if "/xsuite/lib/" in row and ".so" in row})
        print("KERNEL_LIBRARIES", json.dumps(libraries))
        print(f"COUNTS observed_inactive_exports={lost}/{total} expected=0/{total}")
        print("DEFECT REPRODUCED" if lost else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial; cpymad 1.19.0, MAD-X 5.09.03 ordinary Twiss, TRACK and PTC |
| Confirmed<br><small class="bb-scope">embedded KNL/KSL orders 0–5 on unsliced Quadrupole, Bend, Sextupole and Octupole in MAD-X TWISS; direct TRACK on Quadrupole and Bend</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), Xsuite 0.69.0 head set, serial prebuilt kernels (compilation forbidden), CPU, double; cpymad 1.19.0, MAD-X 5.09.03 |

