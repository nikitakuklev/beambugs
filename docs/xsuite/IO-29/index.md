---
title: "IO-29: Fixed-qs LineSegmentMap fails dictionary and JSON round trips"
hide:
  - toc
---

# IO-29 — Fixed-qs LineSegmentMap fails dictionary and JSON round trips

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Source | [LineSegmentMap.__init__](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/beam_elements/line_segment_map.py#L303-L332)<br>[HybridClass serialization](https://github.com/xsuite/xobjects/blob/fa6d954aa2ad9ae7034cb1b53c667d3929c0ffe3/xobjects/hybrid_class.py#L293-L353)<br>[constructor contract](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/beam_elements/line_segment_map.py#L151-L183)<br>[save/load contract](https://github.com/xsuite/xsuite/blob/54569d7408238c560265728a45b2ce87ee900223/docs/environment.rst#L1055-L1084) |

Saving a `LineSegmentMap` with a prescribed synchrotron tune (`qs`) and reloading its dictionary or JSON raises `AssertionError`. For nonzero tune, the serializer emits four zero RF arrays that the fixed-tune constructor rejects; at zero tune, omitted defaults select nonlinear mode and fail on the missing momentum-compaction factor. The dictionary and JSON interfaces are documented to reconstruct saved elements, lines, and environments with their parameters intact. A documented 26.00 km, 7.000 TeV/c proton-ring model saves without error, but the saved line fails to reload. Nonlinear-RF round trips and in-memory copies of the fixed-tune element succeed.

Run `python IO-29.py`.

??? example "Reproducer: IO-29.py"

    [Download IO-29.py](IO-29.py)

    ```python
    """IO-29: Fixed-qs LineSegmentMap fails dictionary and JSON round trips

    Saving a `LineSegmentMap` with a prescribed synchrotron tune (`qs`) and reloading its dictionary or JSON raises `AssertionError`. For nonzero tune, the serializer emits four zero RF arrays that the fixed-tune constructor rejects; at zero tune, omitted defaults select nonlinear mode and fail on the missing momentum-compaction factor. The dictionary and JSON interfaces are documented to reconstruct saved elements, lines, and environments with their parameters intact. A documented 26.00 km, 7.000 TeV/c proton-ring model saves without error, but the saved line fails to reload. Nonlinear-RF round trips and in-memory copies of the fixed-tune element succeed.

    The script builds a fixed-tune element and a documented one-turn ring map inline. It checks element dictionaries and public `Line` and `Environment` reloads against exact field preservation. Removing the four inactive RF fields isolates the nonzero-tune conflict, while zero-tune and other-mode cases expose the mode-selection boundary.
    """

    import os

    for variable in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[variable] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_FORCE_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import importlib.metadata
    import json
    import platform
    import sys
    import tempfile
    import traceback
    from pathlib import Path

    import xobjects as xo
    import xtrack as xt

    RF_FIELDS = ("voltage_rf", "frequency_rf", "lag_rf", "phase_rf")
    CONSTRUCTOR_ASSERTIONS = {
        "assert voltage_rf is None",
        "assert frequency_rf is None",
        "assert lag_rf is None",
        "assert phase_rf is None",
        "assert momentum_compaction_factor is not None",
    }


    def plain(data):
        return json.loads(json.dumps(data, cls=xo.JEncoder))


    def element_snapshot(element):
        return plain(element.to_dict())


    def line_snapshot(line):
        return {
            "names": list(line.element_names),
            "elements": {name: element_snapshot(line.get(name))
                         for name in line.element_names},
            "length": float(line.get_length()),
            "reference": plain(line.particle_ref.to_dict()),
        }


    def environment_snapshot(env):
        return {name: line_snapshot(line) for name, line in env.lines.items()}


    def check_reload(label, restore, expected, snapshot, *, control=False):
        # Exact equality is the contract here: serialization changes representation,
        # not model parameters. An exception is counted only at the implicated checks.
        try:
            restored = restore()
        except AssertionError as error:
            frame = traceback.extract_tb(error.__traceback__)[-1]
            if (Path(frame.filename).name != "line_segment_map.py"
                    or frame.line not in CONSTRUCTOR_ASSERTIONS or control):
                raise
            print(f"CASE {label}: observed=AssertionError ({frame.line}; "
                  f"line_segment_map.py:{frame.lineno}); restored=0/1; "
                  "expected=1/1 exactly preserved; "
                  "derivation=from_dict/to_dict and JSON round-trip contract")
            return True
        equal = snapshot(restored) == expected
        print(f"CASE {label}: observed=restored 1/1, exactly_preserved={equal}; "
              "expected=1/1 exactly preserved; "
              "derivation=from_dict/to_dict and JSON round-trip contract")
        if control and not equal:
            raise AssertionError(f"Control {label} did not preserve its input")
        return not equal


    def json_reload(obj):
        # Use the documented public save/load pair on a real JSON file.
        with tempfile.TemporaryDirectory(prefix="segment-serialization-") as directory:
            path = Path(directory) / "model.json"
            obj.to_json(path)
            return xt.load(path)


    def make_line(element, p0c=1e9):
        line = xt.Line(elements={"segment": element})
        line.particle_ref = xt.Particles(p0c=p0c, mass0=xt.PROTON_MASS_EV)
        return line


    def register_line(line):
        env = line.env
        ring = env.new_line(name="ring", components=list(line.element_names))
        ring.particle_ref = line.particle_ref
        return env


    def main():
        if not __debug__:
            raise RuntimeError("Run with Python assertions enabled")
        print(f"RUNTIME Python={platform.python_version()} platform={platform.platform()}")
        print("CONTEXT serial CPU, float64; no tracking kernel, no compilation; "
              "deterministic inline inputs, no RNG")

        fixed = xt.LineSegmentMap(length=8, qx=0.31, qy=0.32, qs=0.01, bets=4)
        original = element_snapshot(fixed)
        print("SERIALIZED " + json.dumps(
            {key: original[key] for key in (*RF_FIELDS, "qs", "bets",
                                           "longitudinal_mode_flag")}, sort_keys=True))
        principal = []
        principal.append(check_reload(
            "fixed_qs/direct_dict",
            lambda: xt.LineSegmentMap.from_dict(fixed.to_dict()),
            original, element_snapshot))
        principal.append(check_reload(
            "fixed_qs/json_dict",
            lambda: xt.LineSegmentMap.from_dict(plain(fixed.to_dict())),
            original, element_snapshot))
        # Explicit mode selection does not remove the four mutually exclusive inputs.
        principal.append(check_reload(
            "fixed_qs/explicit_mode",
            lambda: xt.LineSegmentMap.from_dict(
                dict(plain(fixed.to_dict()), longitudinal_mode="linear_fixed_qs")),
            original, element_snapshot))
        check_reload("control/fixed_qs_copy", fixed.copy, original,
                     element_snapshot, control=True)
        without_rf = {key: value for key, value in original.items() if key not in RF_FIELDS}
        check_reload("control/remove_four_placeholders",
                     lambda: xt.LineSegmentMap.from_dict(without_rf),
                     original, element_snapshot, control=True)

        fixed_line = make_line(fixed)
        principal.append(check_reload(
            "fixed_qs/line_dict", lambda: xt.Line.from_dict(fixed_line.to_dict()),
            line_snapshot(fixed_line), line_snapshot))
        principal.append(check_reload(
            "fixed_qs/line_json", lambda: json_reload(fixed_line),
            line_snapshot(fixed_line), line_snapshot))
        fixed_env = register_line(fixed_line)
        principal.append(check_reload(
            "fixed_qs/environment_json", lambda: json_reload(fixed_env),
            environment_snapshot(fixed_env), environment_snapshot))

        # These are the one-turn map and reference momentum in upstream xwakes.rst.
        # The map alone suffices: no wake, collective plugin, or beam-gas setup enters.
        realistic = make_line(xt.LineSegmentMap(
            length=26000, betx=50, bety=40, qx=62.28, qy=62.31,
            longitudinal_mode="linear_fixed_qs", qs=1e-3, bets=100), p0c=7e12)
        print("MODEL documented_proton_ring: length=2.600e+04 m; p0c=7.000e+12 eV; "
              "qx=62.28; qy=62.31; qs=0.001000; bets=100.0 m")
        principal.append(check_reload(
            "fixed_qs/documented_ring_json", lambda: json_reload(realistic),
            line_snapshot(realistic), line_snapshot))

        for label, changes in (
            ("zero_length", {"length": 0}),
            ("zero_qs", {"qs": 0}),
            ("negative_bets", {"bets": -4}),
            ("finite_bucket", {"bucket_length": 1e-9}),
        ):
            element = xt.LineSegmentMap(**dict(
                {"length": 8, "qx": 0.31, "qy": 0.32, "qs": 0.01, "bets": 4},
                **changes))
            principal.append(check_reload(
                f"fixed_qs/{label}",
                lambda element=element: xt.LineSegmentMap.from_dict(plain(element.to_dict())),
                element_snapshot(element), element_snapshot))

        for mode in ("frozen", "nonlinear", "linear_fixed_rf"):
            args = {} if mode == "frozen" else {
                "voltage_rf": 1e6, "frequency_rf": 1e8,
                "momentum_compaction_factor": 0.01,
            }
            element = xt.LineSegmentMap(length=8, qx=0.31, qy=0.32,
                                        longitudinal_mode=mode, **args)
            check_reload(f"boundary/{mode}_json_dict",
                         lambda element=element: xt.LineSegmentMap.from_dict(
                             plain(element.to_dict())),
                         element_snapshot(element), element_snapshot,
                         control=mode == "nonlinear")
            if mode == "linear_fixed_rf":
                restored = xt.LineSegmentMap.from_dict(plain(element.to_dict()))
                print(f"DETAIL linear_fixed_rf: observed_mode={restored.longitudinal_mode}; "
                      f"observed_flag={restored.longitudinal_mode_flag}; "
                      "expected_mode=linear_fixed_rf; expected_flag=3; "
                      "derivation=preserve selected longitudinal model")
            if mode == "nonlinear":
                control_line = make_line(element)
                check_reload("control/nonlinear_line_json",
                             lambda control_line=control_line: json_reload(control_line),
                             line_snapshot(control_line), line_snapshot, control=True)
                control_env = register_line(control_line)
                check_reload("control/nonlinear_environment_json",
                             lambda control_env=control_env: json_reload(control_env),
                             environment_snapshot(control_env), environment_snapshot,
                             control=True)

        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = sys.modules.get(name)
            if module is not None:
                print(f"PACKAGE {name} {getattr(module, '__version__', '?')} {module.__file__}")
            else:
                print(f"DISTRIBUTION {name} {importlib.metadata.version(name)} (not imported)")
        print(f"COUNT fixed_qs_failures={sum(principal)}/{len(principal)}; "
              "expected=0; derivation=all supported round trips preserve the input")
        print("DEFECT REPRODUCED" if any(principal) else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 / Xsuite 0.69.0 head set (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), source, Python serialization, CPU, float64, serial; no tracking kernel |
| Confirmed<br><small class="bb-scope">fixed-qs element, Line and Environment dictionary/JSON reloads, including zero tune</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 / Xsuite 0.69.0 head set (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), source, Python serialization, CPU, float64, serial; no tracking kernel |

