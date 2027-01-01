---
title: "IO-17: MADX:load aborts when an element defined inside a sequence is placed again in the same sequence"
hide:
  - toc
---

# IO-17 — `MADX:load` aborts when an element defined inside a sequence is placed again in the same sequence

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_madx.mad#L408-L432`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L408-L432)<br>[`madl_madx.mad#L453-L480`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L453-L480)<br>[`madl_sequence.mad#L1657-L1660`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1657-L1660)<br>[`madl_madx.mad#L882-L889`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L882-L889)<br>[`mad_gen_madx.rst#L86`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_madx.rst#L86) |

`MADX:load` aborts on a MAD-X sequence that defines an element in its body and places
it again further down, such as `qx: quadrupole, l=1, k1=0.12, at=2;` followed by `qx, at=7;`. The
translation places the second occurrence by calling the element by its name inside the same
definition, before the sequence has published it. The name then evaluates to 0, the value of
undefined MAD-X variables, and the load stops with `attempt to call global 'qx' (a number value)`.
MAD-X accepts the file and places the quadrupole at both positions. The file loads correctly when
the element is defined before the sequence or in an earlier one.

Run `python IO-17.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-17.py"

    [Download IO-17.py](IO-17.py)

    ```python
    """IO-17: `MADX:load` aborts when an element defined inside a sequence is placed again in the same sequence

    `MADX:load` aborts on a MAD-X sequence that defines an element in its body and places it again
    further down, such as `qx: quadrupole, l=1, k1=0.12, at=2;` followed by `qx, at=7;`. The translation
    places the second occurrence by calling the element by its name inside the same definition, before
    the sequence has published it. The name then evaluates to 0, the value of undefined MAD-X variables,
    and the load stops with `attempt to call global 'qx' (a number value)`. MAD-X accepts the file and
    places the quadrupole at both positions. The file loads correctly when the element is defined before
    the sequence or in an earlier one.

    The script loads the same 12 m sequence of two quadrupoles and two sextupoles three times, with the
    elements defined before the sequence, in an earlier sequence and in the sequence itself. The
    expected entry positions are the centres given in the file minus half the lengths. The first two
    files are the control cases.
    """

    import sys

    import _madng

    LINE = "lat: sequence, l=12, refer=centre;\n"
    USE = " qx, at=2;\n sx, at=4;\n qx, at=7;\n sx, at=9;\nendsequence;\n"
    FILES = {
        "defined before the sequence": "qx: quadrupole, l=1, k1=0.12;\nsx: sextupole, l=0.4, k2=3;\n"
        + LINE
        + USE,
        "defined in an earlier sequence": "pre: sequence, l=12, refer=centre;\n"
        " qx: quadrupole, l=1, k1=0.12, at=2;\n sx: sextupole, l=0.4, k2=3, at=4;\nendsequence;\n"
        + LINE
        + USE,
        "defined in the same sequence": LINE
        + " qx: quadrupole, l=1, k1=0.12, at=2;\n sx: sextupole, l=0.4, k2=3, at=4;\n"
        " qx, at=7;\n sx, at=9;\nendsequence;\n",
    }
    # Entry positions [m]: `at` is the centre (refer=centre), so entry = at - l/2. MAD-X gives the same layout.
    EXPECTED = "QX 1.5, SX 3.8, QX 6.5, SX 8.8"

    SCRIPT = r"""
    local MADX in MAD
    local ok, err = pcall(MADX.load, MADX, 'lat.madx')
    if not ok then print('RESULT|'..tostring(err):match('attempt[^\n]*')) return end
    local t = {}
    for i,e in MADX.lat:iter() do
      if e.name:sub(1,1) ~= '$' then t[#t+1] = string.format('%s %.10g', e.name, MADX.lat:spos(i)) end
    end
    print('RESULT|'..table.concat(t, ', '))
    """


    def off(label: str) -> bool:
        out = _madng.run_mad(SCRIPT, files={"lat.madx": FILES[label]})["stdout"]
        got = next(ln for ln in out.splitlines() if ln.startswith("RESULT|")).removeprefix("RESULT|")
        print(
            f"{label}: observed {got!r}, expected {EXPECTED!r} (entry = at - l/2), "
            f"{'agrees' if got == EXPECTED else 'off'}"
        )
        return got != EXPECTED


    def main() -> None:
        print(_madng.mad_version())
        print("Control cases:")
        if any([off("defined before the sequence"), off("defined in an earlier sequence")]):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Elements placed twice in the sequence that defines them:")
        _madng.verdict(off("defined in the same sequence"))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

