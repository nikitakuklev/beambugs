---
title: "IO-34: LineSegmentMap fixed-RF reload silently switches to nonlinear longitudinal tracking"
hide:
  - toc
---

# IO-34 — LineSegmentMap fixed-RF reload silently switches to nonlinear longitudinal tracking

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on xtrack release [v0.119.0](https://github.com/xsuite/xtrack/tree/v0.119.0) (`81c4ad1`) |
| Source | [`BeamElement.to_dict`, base_element.py:856–870](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/base_element.py#L856-L870)<br>[`HybridClass` serializer, hybrid_class.py:293–343](https://github.com/xsuite/xobjects/blob/fa6d954aa2ad9ae7034cb1b53c667d3929c0ffe3/xobjects/hybrid_class.py#L293-L343)<br>[constructor, line_segment_map.py:303–375](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/beam_elements/line_segment_map.py#L303-L375)<br>[`_serialize_element` and `_deserialize_element`, line.py:7965–7981](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/line.py#L7965-L7981)<br>[`longitudinal_motion`, linesegmentmap.h:197–307](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/beam_elements/elements_src/linesegmentmap.h#L197-L307)<br>[constructor contract, line_segment_map.py:151–183](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/beam_elements/line_segment_map.py#L151-L183)<br>[save/load documentation, environment.rst:1055–1084](https://github.com/xsuite/xsuite/blob/b04bac5604e67eaa10d7055514f0c44b26b4ac97/docs/environment.rst#L1055-L1084)<br>[smooth longitudinal equations, xtrack.tex:5420–5520](https://github.com/xsuite/xsuite/blob/b04bac5604e67eaa10d7055514f0c44b26b4ac97/docs/physics_manual/xtrack.tex#L5420-L5520) |

Saving a LineSegmentMap in `linear_fixed_rf` mode and reloading its dictionary or JSON, alone or within a Line or Environment, returns an element in `nonlinear` mode, so the selected linear synchrotron rotation becomes sinusoidal RF kicks between half slippages. Reloading must preserve the chosen model; the harmonic map of the documented smooth longitudinal equations reproduces the original element's tracking. In a 26.66 km ring at 450.0 GeV/c with momentum-compaction factor αₚ = 3.225×10⁻⁴ and 6.000 MV of 400.8 MHz RF at phase π, an on-energy proton at longitudinal offset ζ = 15.00 cm receives a 24.43% smaller energy kick, and after 1,000 turns its ζ differs from the original model's by 0.2577 m. In-memory copies and nonlinear-mode reloads preserve tracking.

Run `python IO-34.py`.

??? example "Reproducer: IO-34.py"

    [Download IO-34.py](IO-34.py)

    ```python
    """IO-34: LineSegmentMap fixed-RF reload silently switches to nonlinear longitudinal tracking

    Saving a LineSegmentMap in `linear_fixed_rf` mode and reloading its dictionary or JSON, alone or within a Line or Environment, returns an element in `nonlinear` mode, so the selected linear synchrotron rotation becomes sinusoidal RF kicks between half slippages. Reloading must preserve the chosen model; the harmonic map of the documented smooth longitudinal equations reproduces the original element's tracking. In a 26.66 km ring at 450.0 GeV/c with momentum-compaction factor αₚ = 3.225×10⁻⁴ and 6.000 MV of 400.8 MHz RF at phase π, an on-energy proton at longitudinal offset ζ = 15.00 cm receives a 24.43% smaller energy kick, and after 1,000 turns its ζ differs from the original model's by 0.2577 m. In-memory copies and nonlinear-mode reloads preserve tracking.

    Setup: Run on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

    The script builds fixed-RF segments for two proton rings above transition with stable phase π, and derives the expected one-turn map as the exponential of the smooth longitudinal generator. It reloads each segment through element, Line and Environment dictionaries and JSON, and identifies the reloaded motion with an independent mass-shell drift–kick–drift calculation. A 1,000-turn run compares the harmonic invariant before and after reload; copying, a payload that names the mode, and nonlinear-mode round trips are controls.
    """

    import importlib
    import io
    import json
    import os
    import platform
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
    from scipy.linalg import expm

    xo.settings.allow_kernel_compilation = False
    C_LIGHT = 299792458.0
    CTX = xo.ContextCpu(omp_num_threads=0)


    def tracked(element, initial, p0c):
        p = xt.Particles(_context=CTX, p0c=p0c, zeta=initial[0], pzeta=initial[1])
        element.track(p)
        assert np.all(p.state > 0)
        return np.array([p.zeta, p.pzeta])


    def mass_shell_delta(pzeta, beta0, energy0, p0c):
        # E - E0 = beta0*p0c*pzeta; delta = sqrt(1 + (2*E0*dE + dE^2)/p0c^2) - 1,
        # rationalized to avoid subtracting nearby roots.
        de = beta0 * p0c * pzeta
        excess = (2 * energy0 * de + de**2) / p0c**2
        return excess / (np.sqrt(1 + excess) + 1)


    def json_reload(obj, name):
        stream = io.StringIO()
        obj.to_json(stream)
        return xt.load(string=stream.getvalue(), format="json")[name]


    def run_case(label, p0c, length, alpha, voltage, frequency, amplitude, turns):
        ref = xt.Particles(_context=CTX, p0c=p0c)
        beta0, gamma0, energy0 = float(ref.beta0[0]), float(ref.gamma0[0]), float(ref.energy0[0])
        eta = alpha - gamma0**-2
        assert eta > 0 and amplitude < beta0 * C_LIGHT / frequency / 2  # inside the bucket
        print(f"CASE {label}: proton p0c={p0c / 1e9:.4g}_GeV C={length / 1e3:.4g}_km "
              f"alpha_p={alpha:.4g} eta={eta:.4g} V={voltage / 1e6:.4g}_MV f_rf={frequency / 1e6:.4g}_MHz "
              f"phase_rf=pi amplitude=(zeta={amplitude * 100:.4g}_cm,pzeta=0)")
        args = dict(length=length, qx=0.31, qy=0.32, betx=20.0, bety=30.0,
                    longitudinal_mode="linear_fixed_rf", momentum_compaction_factor=alpha,
                    voltage_rf=voltage, frequency_rf=frequency, phase_rf=np.pi)
        original = xt.LineSegmentMap(_context=CTX, **args)
        payload = original.to_dict()
        reloaded = xt.LineSegmentMap.from_dict(dict(payload), _context=CTX)
        changed = [n for n in original._xofields
                   if not np.array_equal(getattr(original, n), getattr(reloaded, n))]
        print(f"MODE {label}: observed={reloaded.longitudinal_mode}(flag {reloaded.longitudinal_mode_flag}) "
              f"expected={original.longitudinal_mode}(flag {payload['longitudinal_mode_flag']}) "
              f"changed_fields={changed} derivation=reload must preserve the saved element")

        # Smooth linear model, stable phase pi, unit positive charge, per turn:
        # d(pzeta) = B*zeta, d(zeta) = -A*pzeta, A = eta*C, B = 2*pi*f*V/(beta0^3*E0*c).
        # The one-turn map is exp([[0,-A],[B,0]]), conserving I = zeta^2 + (A/B)*pzeta^2.
        a = eta * length
        b = 2 * np.pi * frequency * voltage / (beta0**3 * energy0 * C_LIGHT)
        matrix = expm(np.array([[0.0, -a], [b, 0.0]]))
        beta_s = np.sqrt(a / b)
        z = np.array([0.0, 1e-6, amplitude / 2, amplitude, -amplitude])
        initial = np.array([z, np.zeros_like(z)])
        expected = matrix @ initial
        before = tracked(original, initial, p0c)
        after = tracked(reloaded, initial, p0c)
        np.testing.assert_allclose(before, expected, rtol=3e-13, atol=2e-18)
        # Reloaded law: at pzeta=0 the first half slippage vanishes; the RF gain
        # V*sin(2*pi*f*zeta/(beta0*c)) divided by beta0*p0c gives pzeta, then half
        # slippage -A/2*delta. Bounds cover binary64 rounding of sqrt(...)-1 and sin(pi-x).
        kick = voltage * np.sin(2 * np.pi * frequency * z / (beta0 * C_LIGHT)) / (beta0 * p0c)
        zeta_nl = z - 0.5 * a * mass_shell_delta(kick, beta0, energy0, p0c)
        eps = np.finfo(float).eps
        np.testing.assert_allclose(after[0], zeta_nl, rtol=3e-13, atol=4 * eps * a)
        np.testing.assert_allclose(after[1], kick, rtol=3e-12, atol=8 * eps * voltage / (beta0 * p0c))
        for i in (2, 3):
            print(f"KICK {label} zeta={z[i] * 100:.4g}_cm: observed_pzeta={after[1, i]:.6e} "
                  f"expected_pzeta={expected[1, i]:.6e} deficit={100 * (1 - after[1, i] / expected[1, i]):.4f}% "
                  "derivation=exp([[0,-eta*C],[2*pi*f*V/(beta0^3*E0*c),0]]); "
                  "observed matches the sinusoidal drift-kick-drift law")

        routes = {"element_dict": reloaded,
                  "element_json": xt.LineSegmentMap.from_dict(
                      json.loads(json.dumps(payload, cls=xo.JEncoder)), _context=CTX),
                  "element_dict_no_cpu_copy": xt.LineSegmentMap.from_dict(
                      original.to_dict(copy_to_cpu=False), _context=CTX)}
        line = xt.Line(elements=[original.copy()], element_names=["segment"])
        line.particle_ref = ref.copy()
        routes["line_dict"] = xt.Line.from_dict(line.to_dict())["segment"]
        routes["line_json_xt.load"] = json_reload(line, "segment")
        env = xt.Environment()
        env.elements["segment"] = original.copy()
        env.new_line(name="ring", components=["segment"])
        routes["environment_dict"] = xt.Environment.from_dict(env.to_dict())["segment"]
        routes["environment_json_xt.load"] = json_reload(env, "segment")
        switched = 0
        for route, element in routes.items():
            result = tracked(element, initial, p0c)
            same_as_original = np.array_equal(result, before)
            switched += element.longitudinal_mode == "nonlinear" and np.array_equal(result, after)
            print(f"ROUNDTRIP {label}/{route}: observed_mode={element.longitudinal_mode} "
                  f"tracking_preserved={same_as_original} expected_mode=linear_fixed_rf "
                  "expected_tracking_preserved=True")

        named = xt.LineSegmentMap.from_dict({**payload, "longitudinal_mode": "linear_fixed_rf"},
                                            _context=CTX)
        nonlinear = xt.LineSegmentMap(_context=CTX, **{**args, "longitudinal_mode": "nonlinear"})
        for name, element, target in (
            ("copy", original.copy(), before),
            ("payload_naming_the_mode", named, before),
            ("nonlinear_construct", nonlinear, after),
            ("nonlinear_roundtrip", xt.LineSegmentMap.from_dict(nonlinear.to_dict()), after),
        ):
            assert np.array_equal(tracked(element, initial, p0c), target), name
            print(f"CONTROL {label}/{name}: observed=exact_tracking_match expected=exact_tracking_match")

        if turns:
            finals = {}
            for name, element in (("original", original), ("reloaded", reloaded)):
                ring = xt.Line(elements=[element.copy()])
                ring.particle_ref = ref.copy()
                ring.build_tracker(_context=CTX)
                p = xt.Particles(_context=CTX, p0c=p0c, zeta=amplitude, pzeta=0)
                ring.track(p, num_turns=turns, turn_by_turn_monitor=True)
                assert np.all(p.state > 0)
                mon = ring.record_last_track
                invariant = mon.zeta[0]**2 + (beta_s * mon.pzeta[0])**2
                finals[name] = (float(p.zeta[0]),
                                float(np.max(np.abs(invariant / amplitude**2 - 1))))
            analytic = (np.linalg.matrix_power(matrix, turns) @ np.array([amplitude, 0]))[0]
            assert abs(finals["original"][0] - analytic) < 1e-11 * abs(analytic)
            print(f"TURNS {label} n={turns}: observed_reloaded_zeta={finals['reloaded'][0]:.6g}_m "
                  f"expected_zeta={analytic:.6g}_m difference={finals['reloaded'][0] - analytic:.4g}_m "
                  f"invariant_change_reloaded={100 * finals['reloaded'][1]:.4g}% "
                  f"invariant_change_original={finals['original'][1]:.3g} derivation=R^{turns} of the "
                  "harmonic map; original element agrees")
        return switched, len(routes)


    def main():
        print(f"RUNTIME python={platform.python_version()} context=ContextCpu(serial) double "
              "deterministic compilation=forbidden")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")
        # LHC-like injection: a 7.5 cm rms bunch makes 15 cm a two-sigma particle.
        s1, n1 = run_case("ring_450GeV", 450e9, 26658.883, 3.225e-4, 6e6, 400.8e6, 0.15, 1000)
        s2, n2 = run_case("ring_25.92GeV", 25.92e9, 2000.0, 1e-2, 10e6, 100e6, 0.30, 0)
        libraries = sorted({row.split()[-1] for row in Path("/proc/self/maps").read_text().splitlines()
                            if "/xsuite/lib/" in row and ".so" in row})
        print("KERNEL_LIBRARIES", json.dumps(libraries))
        print(f"COUNTS observed_mode_switching_reloads={s1 + s2}/{n1 + n2} expected=0/{n1 + n2}")
        print("DEFECT REPRODUCED" if s1 + s2 else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), Xsuite 0.69.0 head set; source, Python serialization, CPU, float64, serial; no tracking kernel |
| Confirmed<br><small class="bb-scope">fixed-RF mode change on element reload; not the tracking impact</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), Xsuite 0.69.0 head set; source, Python serialization, CPU, float64, serial; no tracking kernel |
| Confirmed<br><small class="bb-scope">fixed-RF mode and tracking preservation on element, Line and Environment dictionary/JSON reloads</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), Xsuite 0.69.0 head set, serial prebuilt kernels (compilation forbidden), CPU, double |

