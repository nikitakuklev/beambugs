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
