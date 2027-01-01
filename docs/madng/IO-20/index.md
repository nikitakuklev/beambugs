---
title: "IO-20: sequence:update() fails on a copied sequence that contains an assembly"
hide:
  - toc
---

# IO-20 — `sequence:update()` fails on a copied sequence that contains an `assembly`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_sequence.mad#L672-L688`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L672-L688)<br>[`madl_sequence.mad#L926-L936`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L926-L936)<br>[`madl_sequence.mad#L1367-L1374`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1367-L1374)<br>[`madl_sequence.mad#L415-L430`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L415-L430)<br>[`mad_gen_sequence.rst#L216-L217`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L216-L217)<br>[`mad_gen_sequence.rst#L266-L267`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L266-L267) |

Calling `sequence:update()` on a copy of a sequence containing an `assembly` aborts
with an `invalid from of 'assembly:` error, even when nothing was changed. MAD-NG places an
assembly's exit relative to its entry object, and `sequence:copy` leaves that reference pointing to
the entry in the original sequence instead of the copy. When `update()` recomputes positions, it
fails to locate that original entry in the copy and stops. Updating the original sequence, or a copy
without an assembly, preserves all element positions.

Run `python IO-20.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-20.py"

    [Download IO-20.py](IO-20.py)

    ```python
    """IO-20: `sequence:update()` fails on a copied sequence that contains an `assembly`

    Calling `sequence:update()` on a copy of a sequence containing an `assembly` aborts with an
    `invalid from of 'assembly:` error, even when nothing was changed. MAD-NG places an assembly's exit
    relative to its entry object, and `sequence:copy` leaves that reference pointing to the entry in the
    original sequence instead of the copy. When `update()` recomputes positions, it fails to locate that
    original entry in the copy and stops. Updating the original sequence, or a copy without an assembly,
    preserves all element positions.

    The script copies a 9 m sequence holding an assembly between two quadrupoles and calls `update()` on
    the original and on the copy, without any other change. The expected positions follow from the `at`
    attributes. The copy before `update()`, the original after it and an updated copy of the same layout
    without the assembly are the control cases.
    """

    import sys

    import _madng

    # Entries [m] of $start, q0, assembly entry, q1, assembly exit (2 + 4), q2, $end, from the `at` below.
    EXPECTED = "0 0.5 2 2.5 6 7 9"
    EXPECTED_PLAIN = "0 0.5 2.5 7 9"

    SCRIPT = r"""
    local sequence in MAD
    local assembly, quadrupole in MAD.element
    local function line ()
      return sequence 'line' { l=9, refer='entry', quadrupole 'q0' { at=0.5, l=0.4 },
        assembly 'g' { at=2, l=4, quadrupole 'q1' { at=2.5, l=0.5, k1=0.4 } },
        quadrupole 'q2' { at=7, l=0.6 } }
    end
    local function plain ()
      return sequence 'plain' { l=9, refer='entry', quadrupole 'q0' { at=0.5, l=0.4 },
        quadrupole 'q1' { at=2.5, l=0.5, k1=0.4 }, quadrupole 'q2' { at=7, l=0.6 } }
    end
    local function show (key, s, ok, err)
      local t = {}
      for i=1,#s do t[i] = string.format('%.10g', s:spos(i)) end
      err = ok and 'none' or tostring(err):gsub(' 0x%x+', ''):match('invalid[^\n]*')
      print(string.format('%s|%s|%s', key, table.concat(t, ' '), err))
    end
    local s, p, c = line(), plain(), line():copy()
    show('copy', c, true)
    show('original', s, pcall(s.update, s))
    p = p:copy() show('plain', p, pcall(p.update, p))
    show('update', c, pcall(c.update, c))
    """


    def main() -> None:
        print(_madng.mad_version())
        rows = (ln.split("|") for ln in _madng.run_mad(SCRIPT)["stdout"].splitlines() if "|" in ln)
        got = {key: (positions, error) for key, positions, error in rows}

        def off(label: str, key: str, expected: str) -> bool:
            positions, error = got[key]
            agrees = positions == expected and error == "none"
            print(
                f"{label}: observed positions {positions}, error {error}, "
                f"expected {expected} (from at), error none, {'agrees' if agrees else 'off'}"
            )
            return not agrees

        print("Control cases:")
        controls = [
            off("copy with an assembly, before update()", "copy", EXPECTED),
            off("original with an assembly, update()", "original", EXPECTED),
            off("copy without an assembly, update()", "plain", EXPECTED_PLAIN),
        ]
        if any(controls):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("update() of the copy with an assembly, nothing changed:")
        _madng.verdict(off("copy with an assembly, update()", "update", EXPECTED))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

