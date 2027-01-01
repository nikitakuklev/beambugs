---
title: "IO-19: pymadng receives non-integer ranges and logranges with a changed step when stop is off the grid"
hide:
  - toc
---

# IO-19 — pymadng receives non-integer ranges and logranges with a changed step when `stop` is off the grid

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on pymadng release [v1.0.1](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/tree/v1.0.1) (`93b2cd9`) |
| Source | [`madl_pymad.mad#L139-L144`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L139-L144)<br>[`madl_range.mad#L81-L93`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L81-L93)<br>[`madl_range.mad#L322-L323`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L322-L323)<br>[`madp_pymad.py#L636-L651`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L636-L651)<br>[`mad_mod_numrange.rst#L34-L44`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_numrange.rst#L34-L44)<br>[`mad_gen_python.rst#L79`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_python.rst#L79) |

A non-integer `MAD.range` or a `MAD.logrange` whose stop is not reached exactly by its
steps arrives in Python through pymadng with shifted values. MAD-NG sends the start, the requested
stop and the number of values, and pymadng builds that many points ending exactly at the stop, which
changes the step and every value but the first. `MAD.range(0.1, 1, 0.25)`, which holds 0.1, 0.35,
0.6 and 0.85, arrives as 0.1, 0.4, 0.7 and 1, and `MAD.logrange(1, 20, 2)` arrives with the factor
2.115 instead of 2. Because the element count matches, results computed in MAD-NG silently pair with
wrong scan points. Ranges whose stop lies on the grid are received correctly.

Run `python IO-19.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-19.py"

    [Download IO-19.py](IO-19.py)

    ```python
    """IO-19: pymadng receives non-integer ranges and logranges with a changed step when `stop` is off the grid

    A non-integer `MAD.range` or a `MAD.logrange` whose stop is not reached exactly by its steps arrives
    in Python through pymadng with shifted values. MAD-NG sends the start, the requested stop and the
    number of values, and pymadng builds that many points ending exactly at the stop, which changes the
    step and every value but the first. `MAD.range(0.1, 1, 0.25)`, which holds 0.1, 0.35, 0.6 and 0.85,
    arrives as 0.1, 0.4, 0.7 and 1, and `MAD.logrange(1, 20, 2)` arrives with the factor 2.115 instead
    of 2. Because the element count matches, results computed in MAD-NG silently pair with wrong scan
    points. Ranges whose stop lies on the grid are received correctly.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    The script receives ranges and logranges from MAD-NG and compares them with start + k step, or start
    step^k, computed in exact rational arithmetic up to the stop. MAD-NG's own list of the values, from
    `r:totable()`, must equal the exact one in every case. A range and a logrange whose stop is on the
    grid are the control cases.
    """

    import math
    import os
    import sys
    from fractions import Fraction

    import _madng
    import pymadng
    from pymadng import MAD

    ON_GRID = [("range", "0.1", "1.1", "0.25"), ("logrange", "1", "16", "2")]
    OFF_GRID = [
        ("range", "0.1", "1", "0.25"),
        ("range", "1", "0", "-0.3"),
        ("logrange", "1", "20", "2"),
        ("logrange", "1", "500", "10"),
    ]


    def exact(kind: str, start: str, stop: str, step: str) -> list[float]:
        """start + k step (start step^k for a logrange) up to stop, in rational arithmetic."""
        a, b, s = Fraction(start), Fraction(stop), Fraction(step)
        values, down = [], s < (0 if kind == "range" else 1)
        while a >= b if down else a <= b:
            values.append(float(a))
            a = a + s if kind == "range" else a * s
        return values


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")

        with MAD(mad_path=str(_madng.binary())) as mad:

            def off(case: tuple[str, str, str, str]) -> bool:
                kind, *args = case
                want = exact(*case)
                mad.send(
                    f"local r = MAD.{kind}({', '.join(args)}) py:send(r:totable(), true) py:send(r)"
                )
                in_mad, got = [float(v) for v in mad.recv()], [float(v) for v in mad.recv()]

                def same(values: list[float]) -> bool:
                    return len(values) == len(want) and all(map(math.isclose, values, want))

                if not same(in_mad):
                    sys.exit(
                        f"MAD-NG's own values {in_mad} differ from {want}; the comparison is invalid."
                    )
                print(
                    f"MAD.{kind}({', '.join(args)}): observed {[round(v, 4) for v in got]}, "
                    f"expected {[round(v, 4) for v in want]} (exact steps, r:totable()), "
                    f"{'agrees' if same(got) else 'off'}"
                )
                return not same(got)

            print("Control cases (stop on the grid):")
            controls = [off(case) for case in ON_GRID]
            if any(controls):
                sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
            print("Stop off the grid:")
            defect = [off(case) for case in OFF_GRID]
        _madng.verdict(any(defect))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | pymadng 1.0.1 (`93b2cd914cb5`), pymadng 1.0.1 source (93b2cd914cb5), Python 3.13, MAD-NG 1.2.0 (78b2387e982b), CPU, serial |

