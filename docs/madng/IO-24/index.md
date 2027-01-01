---
title: "IO-24: sequence:reflect() swaps the entry and exit misalignment of assembly elements"
hide:
  - toc
---

# IO-24 — `sequence:reflect()` swaps the entry and exit misalignment of `assembly` elements

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_sequence.mad#L1672-L1676`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1672-L1676)<br>[`madl_sequence.mad#L612-L637`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L612-L637)<br>[`madl_sequence.mad#L672-L675`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L672-L675)<br>[`madl_etrck.mad#L951-L961`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L951-L961)<br>[`madl_esurv.mad#L149-L157`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_esurv.mad#L149-L157)<br>[`madl_esurv.mad#L361-L376`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_esurv.mad#L361-L376)<br>[`madl_etrck.mad#L1284-L1295`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1284-L1295)<br>[`mad_phy_alignments.rst#L56`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_alignments.rst#L56)<br>[`mad_gen_sequence.rst#L229-L230`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L229-L230) |

`sequence:reflect()` reverses an `assembly` without swapping its entry and exit roles,
so `track` and `survey` apply the closing misalignment before the content and the opening one after
it. For a 2 m assembly in a 5 m straight line with a 10 mrad yaw, `survey` ends 50.00 mm off axis
instead of 0. With a 1 mm horizontal offset around a thin quadrupole of integrated strength 0.3
m⁻¹, a ray exits at horizontal position x = 0.6087 mm instead of the analytic 1.659 mm (matching an
inverted −1 mm offset), which the hand-mirrored line reproduces. Reflecting a line without
misalignment is accurate.

Run `python IO-24.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-24.py"

    [Download IO-24.py](IO-24.py)

    ```python
    """IO-24: `sequence:reflect()` swaps the entry and exit misalignment of `assembly` elements

    `sequence:reflect()` reverses an `assembly` without swapping its entry and exit roles, so `track`
    and `survey` apply the closing misalignment before the content and the opening one after it. For a
    2 m assembly in a 5 m straight line with a 10 mrad yaw, `survey` ends 50.00 mm off axis instead of
    0. With a 1 mm horizontal offset around a thin quadrupole of integrated strength 0.3 m⁻¹, a ray
    exits at horizontal position x = 0.6087 mm instead of the analytic 1.659 mm (matching an inverted
    −1 mm offset), which the hand-mirrored line reproduces. Reflecting a line without misalignment is
    accurate.

    The script reflects a 5 m line holding a marker and a 2 m assembly around a thin quadrupole,
    misaligned by a 1 mm horizontal offset or a 10 mrad yaw, and tracks a particle and a damap through
    it. The expected exit position is an exact drift, a thin kick about the displaced axis and an exact
    drift, and `survey` must end on the axis. The original line, the mirrored line written by hand and
    the reflected line without misalignment are the control cases.
    """

    import math
    import sys

    import _madng

    X, PX, KL, DX = 1e-3, 2e-4, 0.3, 1e-3  # ray [m], [1]; integrated gradient [1/m]; offset [m]
    L, SQ, S_MIRROR = 5.0, 1.75, 3.25  # line length, quadrupole position forward and mirrored [m]

    SCRIPT = r"""
    local sequence, beam, track, survey in MAD
    local assembly, multipole, marker in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local function asm (at, sq, mis) -- 2 m assembly around a thin quadrupole at sq
      return assembly 'g' { at=at, l=2, misalign=mis, multipole 'q' { at=sq, knl={0, 0.3} } }
    end
    for key,mis in pairs{ none={}, dx={dx=1e-3}, dtheta={dtheta=0.01} } do
      local fwd = sequence 'fwd' { l=5, refer='entry', asm(1, 1.75, mis), marker 'm' { at=4 } }
      local mir = sequence 'mir' { l=5, refer='entry', marker 'm' { at=1 }, asm(2, 3.25, mis) }
      for name,seq in pairs{ forward=fwd, by_hand=mir, reflect=fwd:reflect() } do
        local k, sv = key..'_'..name, survey { sequence=seq }
        local bm, X0 = beam { pc=3 }, {x=1e-3, px=2e-4}
        local _, p = track { sequence=seq, beam=bm, X0=X0, save=false }
        local _, m = track { sequence=seq, beam=bm, X0=X0, save=false, mapdef=1 }
        out(k..'_x', p[1].x) out(k..'_map', m[1].x:get0()) out(k..'_offaxis', sv.x[#sv])
      end
    end
    """


    def exit_x(sq: float, dx: float) -> float:
        """Exact drift, thin quadrupole kick about its displaced axis, exact drift."""
        x = X + sq * PX / math.sqrt(1 - PX**2)
        px = PX - KL * (x - dx)
        return x + (L - sq) * px / math.sqrt(1 - px**2)


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        def cases(key: str, seq: str) -> list[tuple[str, float, float, str]]:
            k, sq = f"{key}_{seq}", SQ if seq == "forward" else S_MIRROR
            rows = [(f"{k}, survey end off axis [m]", o[f"{k}_offaxis"], 0.0, "straight line")]
            if key != "dtheta":
                want = exit_x(sq, DX if key == "dx" else 0.0)
                rows += [
                    (
                        f"{k}, particle exit x [m]",
                        o[f"{k}_x"],
                        want,
                        "drift, offset thin quadrupole, drift",
                    ),
                    (f"{k}, C++ damap exit x [m]", o[f"{k}_map"], want, "same"),
                ]
            return rows

        print("Control cases:")
        controls = _madng.report(
            cases("none", "forward")
            + cases("dx", "forward")
            + cases("dtheta", "forward")
            + cases("dx", "by_hand")
            + cases("dtheta", "by_hand")
            + cases("none", "reflect"),
            rtol=0,
            atol=1e-12,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Reflected sequence with a misaligned assembly:")
        defect = _madng.report(cases("dx", "reflect") + cases("dtheta", "reflect"), rtol=0, atol=1e-12)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">yaw misalignment</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

