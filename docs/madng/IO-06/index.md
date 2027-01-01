---
title: "IO-06: pymadng receives descending integer ranges without their trailing values"
hide:
  - toc
---

# IO-06 — pymadng receives descending integer ranges without their trailing values

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on pymadng release [v1.0.1](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/tree/v1.0.1) (`93b2cd9`) |
| Source | [`madp_pymad.py#L668-L675`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L668-L675)<br>[`madl_pymad.mad#L159-L166`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L159-L166)<br>[`madl_pymad.mad#L328`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L328)<br>[`madl_range.mad#L81-L85`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L81-L85)<br>[`mad_mod_numrange.rst#L34-L36`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_numrange.rst#L34-L36) |

Receiving a descending integer `MAD.range` in Python via pymadng silently drops its trailing values.
MAD-NG transmits the inclusive triple `(start, stop, step)` unchanged, and `recv_int_range`
constructs Python's exclusive `range(start, stop + 1, step)` for every sign of `step` instead of
using `stop - 1` when `step < 0`. A descending range therefore omits every element in
`[stop, stop + 1]`: `MAD.range(8, 2, -1)` arrives as `[8, 7, 6, 5, 4]` instead of
`[8, 7, 6, 5, 4, 3, 2]`, `MAD.range(12, 0, -3)` drops `0`, and the singleton `MAD.range(7, 7, -1)`
arrives empty. Ascending integer ranges (`step > 0`) are received accurately.

Run `python IO-06.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-06.py"

    [Download IO-06.py](IO-06.py)

    ```python
    """IO-06: pymadng receives descending integer ranges without their trailing values

    Receiving a descending integer `MAD.range` in Python via pymadng silently drops its trailing values.
    MAD-NG transmits the inclusive triple `(start, stop, step)` unchanged, and `recv_int_range`
    constructs Python's exclusive `range(start, stop + 1, step)` for every sign of `step` instead of
    using `stop - 1` when `step < 0`. A descending range therefore omits every element in
    `[stop, stop + 1]`: `MAD.range(8, 2, -1)` arrives as `[8, 7, 6, 5, 4]` instead of
    `[8, 7, 6, 5, 4, 3, 2]`, `MAD.range(12, 0, -3)` drops `0`, and the singleton `MAD.range(7, 7, -1)`
    arrives empty. Ascending integer ranges (`step > 0`) are received accurately.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    The script creates ascending and descending `MAD.range(start, stop, step)` objects in MAD-NG and
    sends each both as a native range (`irng`) and materialized via `r:totable()` (list protocol,
    independent ground truth). Ascending ranges are the control cases; descending ranges expose the
    missing trailing elements.
    """

    import os
    import sys

    import _madng
    import pymadng
    from pymadng import MAD

    CONTROLS = [
        (2, 8, 2),
        (3, 3, 1),
        (5, 1, 1),
    ]

    DESCENDING = [
        (8, 2, -1),
        (12, 0, -3),
        (7, 7, -1),
        (4, -2, -2),
        (10, 1, -4),
    ]


    def query_range(mad: MAD, triple: tuple[int, int, int]) -> tuple[range, list[int]]:
        mad.send(f"local r = MAD.range{triple}; py:send(r:totable(), true); py:send(r)")
        expected = [int(v) for v in mad.recv()]
        received = mad.recv()
        return received, expected


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")

        with MAD(mad_path=str(_madng.binary())) as mad:
            print("Control cases (ascending MAD.range):")
            for triple in CONTROLS:
                rng, expected = query_range(mad, triple)
                observed = list(rng)
                agrees = observed == expected
                print(
                    f"MAD.range{triple}: observed {rng!r} -> {observed}, expected {expected} (MAD r:totable()), "
                    f"{'agrees' if agrees else 'off'}"
                )
                if not agrees:
                    sys.exit(
                        "An ascending control disagrees with MAD r:totable(); the comparison is invalid."
                    )

            print("Descending MAD.range:")
            defect = False
            for triple in DESCENDING:
                rng, expected = query_range(mad, triple)
                observed = list(rng)
                agrees = observed == expected
                defect = defect or not agrees
                print(
                    f"MAD.range{triple}: observed {rng!r} -> {observed}, expected {expected} (MAD r:totable()), "
                    f"{'agrees' if agrees else 'off'}"
                )

        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | pymadng 1.0.0 (`fa21c8630304`), pymadng 1.0.0 source (fa21c8630304), Python 3.13, MAD-NG 1.2.0 (8f11e76977dd), CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | pymadng 1.0.0 (`fa21c8630304`), pymadng 1.0.0 source (fa21c8630304), Python 3.13, MAD-NG 1.2.0 (8f11e76977dd), CPU, serial |

