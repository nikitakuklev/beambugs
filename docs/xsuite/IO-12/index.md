---
title: "IO-12: XYShift stores NaN for omitted zero offsets"
hide:
  - toc
---

# IO-12 — XYShift stores NaN for omitted zero offsets

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Source | [XYShift's documented map and zero defaults, xy_shift.py:13–26](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/xy_shift.py#L13-L26)<br>[constructor and survey transform, lines 42–52](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/xy_shift.py#L42-L52)<br>[tracking subtraction, track_xyshift.h:9–15](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_xyshift.h#L9-L15)<br>[backtracking sign, xyshift.h:15–25](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/xyshift.h#L15-L25)<br>[XYShift, apireference.rst:454–459](https://github.com/xsuite/xsuite/blob/54569d7408238c560265728a45b2ce87ee900223/docs/apireference.rst#L454-L459)<br>[Field.value_from_args, struct.py:153–157](https://github.com/xsuite/xobjects/blob/fa6d954aa2ad9ae7034cb1b53c667d3929c0ffe3/xobjects/struct.py#L153-L157)<br>[NumpyScalar, scalar.py:31–36](https://github.com/xsuite/xobjects/blob/fa6d954aa2ad9ae7034cb1b53c667d3929c0ffe3/xobjects/scalar.py#L31-L36)<br>[zero-eliding serialization and reconstruction, hybrid_class.py:295–332](https://github.com/xsuite/xobjects/blob/dfe34ae824bd8b202015f4350e655238b5bb9511/xobjects/hybrid_class.py#L295-L332)<br>[Line.from_json, line.py:549–556](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/line.py#L549-L556)<br>[Line.to_json, lines 943–960](https://github.com/xsuite/xtrack/blob/ad5e808cdc5b9a881eac2f41e32a0b7d11cc7028/xtrack/line.py#L943-L960) |

Constructing the deprecated `XYShift` element with either transverse offset omitted stores NaN instead of its documented zero default. With a 2.500 mm horizontal offset and omitted vertical offset, tracking turns a finite vertical coordinate into NaN, and a subsequent drift marks the particle lost. Saving and reloading an explicitly initialized `XYShift` also introduces NaN whenever zero-eliding serialization omits a zero offset and reconstruction re-enters the constructor. Direct coordinate subtraction and round-trip preservation establish the expected finite offsets; supplying both offsets works prior to serialization, direct copies preserve explicit zeros, and `Translation` initializes omitted offsets to zero.

Run `python IO-12.py` with [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: IO-12.py"

    [Download IO-12.py](IO-12.py)

    ```python
    """IO-12: XYShift stores NaN for omitted zero offsets

    Constructing the deprecated `XYShift` element with either transverse offset omitted stores NaN
    instead of its documented zero default. With a 2.500 mm horizontal offset and omitted vertical
    offset, tracking turns a finite vertical coordinate into NaN, and a subsequent drift marks the
    particle lost. Saving and reloading an explicitly initialized `XYShift` also introduces NaN whenever
    zero-eliding serialization omits a zero offset and reconstruction re-enters the constructor. Direct
    coordinate subtraction and round-trip preservation establish the expected finite offsets; supplying
    both offsets works prior to serialization, direct copies preserve explicit zeros, and `Translation`
    initializes omitted offsets to zero.

    The script applies the documented coordinate subtraction to fixed finite particles and checks
    omitted arguments, explicit offsets, survey, and backtracking. It reloads explicitly initialized
    zero-offset elements through element dictionaries, line dictionaries, and an in-memory JSON file,
    with copy and `Translation` controls. It uses serial prebuilt kernels with compilation disabled.
    """

    import io
    import warnings

    from _prebuilt import CTX, identity, kernels, np, xt

    XY = np.array([0.0012, -0.0034])
    DX, DY = 0.0025, -0.0018
    matches = []
    np.set_printoptions(precision=17, linewidth=10000)


    def record(label, observed, expected, derivation, *, control=False):
        observed, expected = np.asarray(observed), np.asarray(expected)
        passed = bool(np.all(np.isfinite(observed)) and np.array_equal(observed, expected))
        if control:
            np.testing.assert_array_equal(observed, expected)
        print(
            f"{label}: observed={observed} expected={expected} derivation={derivation} match={passed}"
        )
        matches.append(passed)


    def particle():
        return xt.Particles(_context=CTX, p0c=2.3e9, x=XY[0], y=XY[1])


    def main():
        identity()
        # The deprecation warning is documented; it does not replace zero defaults.
        warnings.filterwarnings("ignore", message="XYShift is deprecated", category=FutureWarning)
        for name, kwargs, offsets in (
            ("none", {}, (0.0, 0.0)),
            ("dx_only", {"dx": DX}, (DX, 0.0)),
            ("dy_only", {"dy": DY}, (0.0, DY)),
            ("explicit_zero_dx", {"dx": 0.0}, (0.0, 0.0)),
            ("both_zero", {"dx": 0.0, "dy": 0.0}, (0.0, 0.0)),
            ("explicit_horizontal", {"dx": DX, "dy": 0.0}, (DX, 0.0)),
            ("both_nonzero", {"dx": DX, "dy": DY}, (DX, DY)),
        ):
            element = xt.XYShift(_context=CTX, **kwargs)
            explicit = "dx" in kwargs and "dy" in kwargs
            record(
                name + "/fields",
                [getattr(element, field) for field in ("dx", "dy")],
                offsets,
                "omitted displacement=0",
                control=explicit,
            )
            forward = particle()
            element.track(forward)
            record(
                name + "/forward",
                [forward.x[0], forward.y[0]],
                XY - offsets,
                "(x,y)_out=(x,y)_in-(dx,dy)",
                control=explicit,
            )
            assert forward.state[0] == 1
            survey = xt.Line(elements=[element]).survey()
            record(
                name + "/survey",
                survey.XYZ[-1],
                [*offsets, 0.0],
                "reference origin advances by (dx,dy,0)",
                control=explicit,
            )
            line = xt.Line(elements=[element, xt.Drift(_context=CTX, length=0.2)])
            line.build_tracker(_context=CTX)
            backward = particle()
            line.track(backward, ele_start=0, num_elements=1, backtrack=True)
            record(
                name + "/backtrack",
                [backward.x[0], backward.y[0]],
                XY + offsets,
                "inverse translation adds (dx,dy)",
                control=explicit,
            )
            tracked = particle()
            line.track(tracked)
            record(
                name + "/line state",
                tracked.state,
                [1],
                "finite translated coordinates survive a 0.2 m drift",
                control=explicit,
            )
            if explicit:
                # Serialization elides zero-valued fields; reloading re-enters the
                # constructor with omitted arguments.
                saved = element.to_dict()
                print(f"{name}/serialized: {saved}")
                saved_line = xt.Line(elements=[element], element_names=["shift"])
                buffer = io.StringIO()
                saved_line.to_json(buffer)
                buffer.seek(0)
                for path, restored in (
                    ("element_dict", xt.XYShift.from_dict(saved)),
                    ("line_dict", xt.Line.from_dict(saved_line.to_dict())["shift"]),
                    ("line_json", xt.Line.from_json(buffer)["shift"]),
                    ("copy", element.copy()),
                ):
                    record(
                        name + "/" + path,
                        [restored.dx, restored.dy],
                        offsets,
                        "round-trip preservation of explicitly valid offsets",
                        control=path == "copy" or 0.0 not in offsets,
                    )
        for name, kwargs, offsets in (
            ("none", {}, (0.0, 0.0)),
            ("x", {"shift_x": DX}, (DX, 0.0)),
            ("y", {"shift_y": DY}, (0.0, DY)),
        ):
            element = xt.Translation(_context=CTX, **kwargs)
            tracked = particle()
            element.track(tracked)
            record(
                "Translation/" + name,
                [tracked.x[0], tracked.y[0]],
                XY - offsets,
                "documented replacement subtracts finite zero-default offsets",
                control=True,
            )
        kernels()
        print(
            f"COMPARISONS total={len(matches)} pass={sum(matches)} fail={len(matches) - sum(matches)}"
        )
        print("NOT REPRODUCED" if all(matches) else "DEFECT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed packages, prebuilt kernels (compilation forbidden), CPU, double, serial |

