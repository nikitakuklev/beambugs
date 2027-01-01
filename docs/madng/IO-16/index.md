---
title: "IO-16: MADX:load with rbarc=true converts an inherited RBEND length again when its parent was already converted"
hide:
  - toc
---

# IO-16 — `MADX:load` with `rbarc=true` converts an inherited `RBEND` length again when its parent was already converted

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_sequence.mad#L765-L776`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L765-L776)<br>[`madl_madx.mad#L706-L713`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L706-L713)<br>[`mad_gen_madx.rst#L57-L58`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_madx.rst#L57-L58)<br>[`mad_gen_elements.rst#L839-L840`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L839-L840) |

With `rbarc=true`, `MADX:load` converts an inherited `RBEND` length from chord to arc
multiple times whenever the child is placed after its parent. Because `rbarc` wraps a placed
parent's length into a chord-to-arc function and marks only the parent as converted, a child
inheriting that length (`rb2: rb1;`) silently wraps it again. For a 2 m chord and a 0.2 rad bend
angle, the arc length exceeds the chord by 3.337 mm (matching MAD-X), but by 6.680 mm for the child
and 10.03 mm for a grandchild. Children placed before their parent, children of an unplaced parent,
and children setting their own length are converted once.

Run `python IO-16.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-16.py"

    [Download IO-16.py](IO-16.py)

    ```python
    """IO-16: `MADX:load` with `rbarc=true` converts an inherited `RBEND` length again when its parent was already converted

    With `rbarc=true`, `MADX:load` converts an inherited `RBEND` length from chord to arc multiple times
    whenever the child is placed after its parent. Because `rbarc` wraps a placed parent's length into a
    chord-to-arc function and marks only the parent as converted, a child inheriting that length
    (`rb2: rb1;`) silently wraps it again. For a 2 m chord and a 0.2 rad bend angle, the arc length
    exceeds the chord by 3.337 mm (matching MAD-X), but by 6.680 mm for the child and 10.03 mm for a
    grandchild. Children placed before their parent, children of an unplaced parent, and children
    setting their own length are converted once.

    The script loads a MAD-X file with chains of inherited `RBEND` definitions (chord 2 m, angle 0.2
    rad) and reads the length of each bend in its sequence, and the distance between its entry and exit
    from `survey`. The expected length is the circular arc on the chord, L (a/2)/sin(a/2) with the chord
    L and the angle a, and the expected distance is the chord itself. The placed parent, a child placed
    before its parent, a child with its own length and a child of a parent that is not placed are the
    control cases.
    """

    import math
    import sys

    import _madng

    CHORD, ANGLE = 2.0, 0.2  # L and ANGLE of every RBEND [m], [rad]

    # rb1..rb3 inherit from each other and are placed parent first; the same chain is placed child first,
    # with a length of its own, and with its parent never placed.
    MADX_FILE = """\
    rb1: rbend, l=2, angle=0.2;  rb2: rb1;  rb3: rb2;
    ca1: rbend, l=2, angle=0.2;  ca2: ca1;
    cb1: rbend, l=2, angle=0.2;  cb2: cb1, l=2;
    cc1: rbend, l=2, angle=0.2;  cc2: cc1;
    parent_first: sequence, l=12; rb1, at=2; rb2, at=6; rb3, at=10; endsequence;
    child_first: sequence, l=8; ca2, at=2; ca1, at=6; endsequence;
    own_length: sequence, l=8; cb1, at=2; cb2, at=6; endsequence;
    parent_unplaced: sequence, l=4; cc2, at=2; endsequence;
    """

    SCRIPT = r"""
    local MADX, survey in MAD
    local printf in MAD.utility
    MADX:load('in.madx', {rbarc=true})
    for _,n in ipairs{'parent_first', 'child_first', 'own_length', 'parent_unplaced'} do
      local s = MADX[n]
      -- save='atall' records the frame at the entry and at the exit of each element
      local t = survey { sequence=s, implicit=true, observe=0, save='atall' }
      for i=2,#s-1 do
        local name, first, last = s[i].name
        for k=1,#t do if t[k].name == name then first = first or t[k] ; last = t[k] end end
        printf("%s_arc = %.17g\n"  , name, s:ds(i))
        printf("%s_chord = %.17g\n", name,
               math.sqrt((last.x-first.x)^2 + (last.y-first.y)^2 + (last.z-first.z)^2))
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT, files={"in.madx": MADX_FILE})["stdout"])
        # Circular arc of bend angle a on the chord c: l = c (a/2)/sin(a/2). MAD-X gives the same length.
        arc = CHORD * (ANGLE / 2) / math.sin(ANGLE / 2)

        def cases(*names: str) -> list[tuple[str, float, float, str]]:
            rows = []
            for n in names:
                excess = (o[f"{n}_arc"] - CHORD) * 1e3
                rows.append((f"{n}, arc - L [mm]", excess, (arc - CHORD) * 1e3, "L (a/2)/sin(a/2) - L"))
                gap = (o[f"{n}_chord"] - CHORD) * 1e3
                rows.append((f"{n}, entry-exit distance - L [mm]", gap, 0.0, "L is the chord"))
            return rows

        print("Control cases:")
        controls = _madng.report(cases("RB1", "CA2", "CA1", "CB1", "CB2", "CC2"), rtol=0, atol=1e-9)
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Children placed after their parent:")
        defect = _madng.report(cases("RB2", "RB3"), rtol=0, atol=1e-9)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

