---
title: "IO-01: sequence:update() and move drop the placement offset of sub-sequence elements"
hide:
  - toc
---

# IO-01 — `sequence:update()` and `move` drop the placement offset of sub-sequence elements

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_sequence.mad#L843-L907`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L843-L907)<br>[`madl_sequence.mad#L514-L565`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L514-L565)<br>[`madl_sequence.mad#L781-L801`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L781-L801)<br>[`madl_sequence.mad#L1367-L1374`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1367-L1374)<br>[`madl_sequence.mad#L568-L607`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L568-L607)<br>[`madl_sequence.mad#L454-L511`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L454-L511)<br>[`madl_sequence.mad#L1332-L1355`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1332-L1355)<br>[`mad_gen_sequence.rst#L216-L217`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L216-L217)<br>[`mad_gen_sequence.rst#L296-L300`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L296-L300)<br>[`mad_gen_sequence.rst#L338-L359`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L338-L359)<br>[`ex-rbend-rbarc.mad#L22-L27`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/examples/ex-rbend-rbarc/ex-rbend-rbarc.mad#L22-L27) |

A sequence built from sub-sequences loses their placement when `update()` recomputes
positions, for example after an element length changes, or when `move` is applied to their elements.
The constructor places each sub-sequence element at the sub-sequence's position plus the element's
own `at` and discards the sub-sequence, while `update()` and `move` re-place it from `at` alone, as
if measured from the start of the line. A 6 m sub-sequence placed at 4 m in a 20 m line, with
elements at 0.5, 2, 3.5 and 5 m inside it, silently moves back by 4 m when a later quadrupole is
lengthened and `update()` is called. The same layout written as a flat sequence keeps its positions.

Run `python IO-01.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-01.py"

    [Download IO-01.py](IO-01.py)

    ```python
    """IO-01: `sequence:update()` and `move` drop the placement offset of sub-sequence elements

    A sequence built from sub-sequences loses their placement when `update()` recomputes positions, for
    example after an element length changes, or when `move` is applied to their elements. The
    constructor places each sub-sequence element at the sub-sequence's position plus the element's own
    `at` and discards the sub-sequence, while `update()` and `move` re-place it from `at` alone, as if
    measured from the start of the line. A 6 m sub-sequence placed at 4 m in a 20 m line, with elements
    at 0.5, 2, 3.5 and 5 m inside it, silently moves back by 4 m when a later quadrupole is lengthened
    and `update()` is called. The same layout written as a flat sequence keeps its positions.

    The script builds a 20 m line from a 6 m sub-sequence placed at 4 m and a quadrupole at 14 m,
    changes the quadrupole length and calls `update()`, then applies `move` to two sub-sequence elements
    of a second copy. The expected positions are the sub-sequence entry plus each element's position
    inside it, which the constructor gives. The same layout written as a flat sequence is the control
    case and must keep its positions.
    """

    import sys

    import _madng

    ENTRY = 4.0  # entry of the sub-sequence in the line [m]
    LOCAL = {"c_qa": 0.5, "c_sx": 2.0, "c_qb": 3.5, "c_mc": 5.0}  # entries inside the sub-sequence [m]

    SCRIPT = r"""
    local sequence in MAD
    local quadrupole, sextupole, marker in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local names = {'c_qa', 'c_sx', 'c_qb', 'c_mc', 'q9'}
    local function cell () -- 6 m sub-sequence, element entries relative to its own entry
      return sequence 'c' { l=6, refer='entry',
        quadrupole 'c_qa' { at=0.5, l=0.5, k1= 0.7 },
        sextupole  'c_sx' { at=2.0, l=0.3 },
        quadrupole 'c_qb' { at=3.5, l=0.5, k1=-0.7 },
        marker     'c_mc' { at=5.0 } }
    end
    local function line () -- the sub-sequence at 4 m and a quadrupole at 14 m
      return sequence 'line' { l=20, refer='entry', cell() { at=4 }, quadrupole 'q9' { at=14, l=0.4, k1=0.2 } }
    end
    local function flat () -- the same layout written flat
      return sequence 'flat' { l=20, refer='entry',
        quadrupole 'c_qa' { at=4.5, l=0.5, k1= 0.7 },
        sextupole  'c_sx' { at=6.0, l=0.3 },
        quadrupole 'c_qb' { at=7.5, l=0.5, k1=-0.7 },
        marker     'c_mc' { at=9.0 },
        quadrupole 'q9'   { at=14, l=0.4, k1=0.2 } }
    end
    local function dump (tag, s) for _,n in ipairs(names) do out(tag..'_'..n, s:spos(n)) end end
    local s, f = line(), flat()
    dump('sub_built', s) dump('flat_built', f)
    s.q9.l, f.q9.l = 0.6, 0.6
    s:update() f:update()
    dump('sub_update', s) dump('flat_update', f)
    local sm, fm = line(), flat()
    sm:move{'c_qa', 'c_mc'} fm:move{'c_qa', 'c_mc'}
    dump('sub_move', sm) dump('flat_move', fm)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        expected = {name: ENTRY + at for name, at in LOCAL.items()}

        def cases(tag: str, names) -> list[tuple[str, float, float, str]]:
            return [
                (f"{tag}, {n} entry s", o[f"{tag}_{n}"], expected[n], f"{ENTRY:g} m + {LOCAL[n]:g} m")
                for n in names
            ]

        print("Control cases:")
        controls = _madng.report(
            cases("sub_built", LOCAL)
            + cases("flat_update", LOCAL)
            + cases("flat_move", ("c_qa", "c_mc"))
            + [("sub_update, q9 entry s", o["sub_update_q9"], 14.0, "at=14 m, refer='entry'")],
            rtol=0,
            atol=1e-12,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Sub-sequence after update() and move:")
        defect = _madng.report(
            cases("sub_update", LOCAL) + cases("sub_move", ("c_qa", "c_mc")), rtol=0, atol=1e-12
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

