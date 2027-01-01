---
title: "MAP-12: range and nrange with an integer step and fractional endpoints disagree between #r and iteration, corrupting grids sent to Python"
hide:
  - toc
---

# MAP-12 — `range` and `nrange` with an integer step and fractional endpoints disagree between `#r` and iteration, corrupting grids sent to Python

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_range.mad#L132-L159`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L132-L159)<br>[`madl_range.mad#L163-L192`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L163-L192)<br>[`madl_range.mad#L136-L138`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L136-L138)<br>[`madl_range.mad#L81-L85`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L81-L85)<br>[`madl_range.mad#L311`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L311)<br>[`madl_range.mad#L250-L258`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_range.mad#L250-L258)<br>[`madl_pymad.mad#L139-L144`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_pymad.mad#L139-L144)<br>[`madp_pymad.py#L636-L642`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.py/blob/93b2cd914cb52c018eefaadde8221fd0b56d65e4/src/pymadng/madp_pymad.py#L636-L642)<br>[`mad_mod_numrange.rst#L32-L40`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_numrange.rst#L32-L40)<br>[`mad_mod_numrange.rst#L136-L148`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_numrange.rst#L136-L148) |

`range` and `nrange` skip their rounding adjustment when the step is an integer,
including the default step 1, so with fractional endpoints the length `#r` of a range r and the
number of values it iterates over can differ by one. `range(1.1, 4.1)` iterates over 1.1, 2.1, 3.1
and 4.1 but has `#r` = 3, while `range(4.3, -1.7, -3)` has `#r` = 3 but stops after two values.
pymadng transfers the endpoints and the length, so Python receives `range(1.1, 4.1)` as 1.1, 2.6,
4.1. Of 36000 ranges with one-decimal endpoints and integer steps, 1512 are inconsistent. Fractional
steps and endpoints exact in binary are unaffected.

Run `python MAP-12.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-12.py"

    [Download MAP-12.py](MAP-12.py)

    ```python
    """MAP-12: `range` and `nrange` with an integer step and fractional endpoints disagree between `#r` and iteration, corrupting grids sent to Python

    `range` and `nrange` skip their rounding adjustment when the step is an integer, including the
    default step 1, so with fractional endpoints the length `#r` of a range r and the number of values
    it iterates over can differ by one. `range(1.1, 4.1)` iterates over 1.1, 2.1, 3.1 and 4.1 but has
    `#r` = 3, while `range(4.3, -1.7, -3)` has `#r` = 3 but stops after two values. pymadng transfers
    the endpoints and the length, so Python receives `range(1.1, 4.1)` as 1.1, 2.6, 4.1. Of 36000 ranges
    with one-decimal endpoints and integer steps, 1512 are inconsistent. Fractional steps and endpoints
    exact in binary are unaffected.

    Setup: Install pymadng in the active Python environment; the script connects it to the MAD-NG
    executable named by MADNG_BIN.

    The script prints the length and the iterated values of single ranges, then counts the ranges whose
    length and iteration disagree among starts −9.9 to 10 by 0.1, 2 to 37 points and five steps, with the
    stop rounded to one decimal. It sends `range(1.1, 4.1)` to Python and compares it with the decimal
    grid. Steps with a fractional part and `range(1.25, 4.25)`, exact in binary, are the control cases.
    """

    import os
    import sys

    import _madng
    import numpy as np
    import pymadng
    from pymadng import MAD

    SCRIPT = r"""
    local range, nrange in MAD
    local printf in MAD.utility
    local function count (r) local n = 0 for _ in ipairs(r) do n = n+1 end return n end
    local function out (k, r) printf("%s_len = %d\n%s_iter = %d\n", k, #r, k, count(r)) end
    out('default' , range(1.1, 4.1))
    out('down'    , range(4.3, -1.7, -3))
    out('nrange'  , nrange(4.3, -1.7, 3))
    out('half'    , range(1.1, 4.1, 0.5))
    out('binary'  , range(1.25, 4.25))
    local function scan (k, tenths) -- start a/10, n points, step s/10, stop (a + (n-1) s)/10
      local t, bad = 0, 0
      for a=-99,100 do for n=2,37 do for _,s in ipairs(tenths) do
        local r = range(a/10, (a + (n-1)*s)/10, s/10)
        t = t+1
        if #r ~= count(r) then bad = bad+1 end
      end end end
      printf("%s_total = %d\n%s_bad = %d\n", k, t, k, bad)
    end
    scan('integer'   , {10, 20, 30, -10, -20})
    scan('fractional', {1, 5, 7, 15, -3})
    """


    def main() -> None:
        for key, val in _madng.THREADS.items():
            os.environ.setdefault(key, val)
        print(f"{_madng.mad_version()}; pymadng {pymadng.__version__}")
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        with MAD(mad_path=str(_madng.binary())) as mad:
            mad.send("py:send(MAD.range(1.25, 4.25)) py:send(MAD.range(1.1, 4.1))")
            control, received = np.asarray(mad.recv()), np.asarray(mad.recv())

        # Number of points of a decimal grid: (stop - start)/step + 1.
        print("Control cases:")
        controls = _madng.report(
            [
                ("range(1.1, 4.1, 0.5), #r", o["half_len"], 7, "3.0/0.5 + 1"),
                ("range(1.1, 4.1, 0.5), iterated", o["half_iter"], 7, "3.0/0.5 + 1"),
                ("range(1.25, 4.25), #r", o["binary_len"], 4, "3/1 + 1"),
                ("range(1.25, 4.25), iterated", o["binary_iter"], 4, "3/1 + 1"),
                ("range(1.25, 4.25) in Python, points", control.size, 4, "3/1 + 1"),
                (
                    "fractional steps, #r differs from iteration",
                    o["fractional_bad"],
                    0,
                    f"{o['fractional_total']:.0f} ranges",
                ),
            ],
            rtol=0,
            atol=0,
        )
        if controls or not np.array_equal(control, [1.25, 2.25, 3.25, 4.25]):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Integer steps with fractional endpoints:")
        defect = _madng.report(
            [
                ("range(1.1, 4.1), #r", o["default_len"], 4, "3/1 + 1"),
                ("range(1.1, 4.1), iterated", o["default_iter"], 4, "3/1 + 1"),
                ("range(4.3, -1.7, -3), #r", o["down_len"], 3, "6/3 + 1"),
                ("range(4.3, -1.7, -3), iterated", o["down_iter"], 3, "6/3 + 1"),
                ("nrange(4.3, -1.7, 3), #r", o["nrange_len"], 3, "size argument"),
                ("nrange(4.3, -1.7, 3), iterated", o["nrange_iter"], 3, "size argument"),
                (
                    "integer steps, #r differs from iteration",
                    o["integer_bad"],
                    0,
                    f"{o['integer_total']:.0f} ranges",
                ),
                ("range(1.1, 4.1) in Python, points", received.size, 4, "3/1 + 1"),
                ("range(1.1, 4.1) in Python, second point", float(received[1]), 2.1, "1.1 + 1"),
            ],
            rtol=0,
            atol=1e-12,
        )
        print(f"range(1.1, 4.1) received in Python: {received.tolist()}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

