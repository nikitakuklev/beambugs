---
title: "IO-25: sequence:cycle('$start') adds an extra turn to track, survey and twiss, doubling ring tunes"
hide:
  - toc
---

# IO-25 — `sequence:cycle('$start')` adds an extra turn to `track`, `survey` and `twiss`, doubling ring tunes

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_sequence.mad#L1877-L1893`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1877-L1893)<br>[`madl_sequence.mad#L1804-L1814`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1804-L1814)<br>[`madl_sequence.mad#L1836-L1846`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1836-L1846)<br>[`mad_gen_sequence.rst#L234-L235`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L234-L235) |

Calling `cycle('$start')` should be a no-op because the sequence already starts there,
yet it silently makes `track`, `survey` and `twiss` run one turn more than requested. When the cycle
point is the first element, the sequence iterator stops at the last element as usual but still sets
the closing-pass flag meant for an interior marker. For a 64 m ring of 16 FODO cells, `survey` and
`twiss` report 128 m, `track` with `nturn=1` runs two turns, and `twiss` gives a horizontal tune of
6.297 instead of 3.149. The same extra turn occurs with `cycle('$end')` in the backward direction.
Cycling at an interior marker gives the expected results.

Run `python IO-25.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-25.py"

    [Download IO-25.py](IO-25.py)

    ```python
    """IO-25: `sequence:cycle('$start')` adds an extra turn to `track`, `survey` and `twiss`, doubling ring tunes

    Calling `cycle('$start')` should be a no-op because the sequence already starts there, yet it
    silently makes `track`, `survey` and `twiss` run one turn more than requested. When the cycle point
    is the first element, the sequence iterator stops at the last element as usual but still sets the
    closing-pass flag meant for an interior marker. For a 64 m ring of 16 FODO cells, `survey` and
    `twiss` report 128 m, `track` with `nturn=1` runs two turns, and `twiss` gives a horizontal tune of
    6.297 instead of 3.149. The same extra turn occurs with `cycle('$end')` in the backward direction.
    Cycling at an interior marker gives the expected results.

    The script computes the tune, the length, the end point of `survey` and the passages through the 16
    defocusing quadrupoles in one turn of `track` for a ring of 16 FODO cells, with the cycle at
    `$start`, and at `$end` in the backward direction. The expected tune is the phase advance of a cell
    from thick transfer matrices, times the number of cells. The ring without a cycle and with the cycle
    at an interior marker are the control cases.
    """

    import math
    import sys

    import _madng

    NCELL, LCELL, LQ, K1 = 16, 4.0, 0.2, 3.0  # cells, cell and quadrupole length [m], gradient [1/m^2]

    SCRIPT = r"""
    local sequence, beam, track, survey, twiss in MAD
    local quadrupole, marker in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local bm = beam { particle='proton', energy=450 }
    local function ring () -- 16 FODO cells of 4 m, a marker after each focusing quadrupole
      local r = { l=64, refer='entry', beam=bm }
      for c=0,15 do
        r[#r+1] = quadrupole 'qf' { at=4*c+0.5, l=0.2, k1= 3 }
        r[#r+1] = marker     'mk' { at=4*c+1.5 }
        r[#r+1] = quadrupole 'qd' { at=4*c+2.5, l=0.2, k1=-3 }
      end
      return sequence 'ring' (r)
    end
    for _,c in ipairs{ {'none', nil, 1}, {'marker', 'mk', 1}, {'start', '$start', 1},
                       {'end_back', '$end', -1} } do
      local s, key, dir = ring(), c[1], c[3]
      if c[2] then s:cycle(c[2]) end
      local tw = twiss { sequence=s, dir=dir }
      local sv = survey { sequence=s, dir=dir }
      local tk = track { sequence=s, dir=dir, X0={0,0,0,0,0,0}, nturn=1, observe=0 }
      local n = 0 -- rows of qd: passages through these quadrupoles
      for i=1,#tk do if tk[i].name == 'qd' then n = n+1 end end
      out(key..'_q1', dir*tw.q1) out(key..'_length', dir*tw.length)
      out(key..'_z', dir*sv.z[#sv]) out(key..'_visits', n)
    end
    """


    def quad(k: float, ln: float) -> list[list[float]]:
        w = math.sqrt(abs(k))
        if k > 0:
            c, s = math.cos(w * ln), math.sin(w * ln)
            return [[c, s / w], [-w * s, c]]
        c, s = math.cosh(w * ln), math.sinh(w * ln)
        return [[c, s / w], [w * s, c]]


    def matmul(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
        return [[sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # Tune of the ring: phase advance of one cell from the trace of its matrix, times the number of cells.
        drift = [[1.0, LCELL / 2 - LQ], [0.0, 1.0]]
        cell = matmul(matmul(quad(K1, LQ), drift), matmul(quad(-K1, LQ), drift))
        q1 = NCELL * math.acos((cell[0][0] + cell[1][1]) / 2) / (2 * math.pi)

        def cases(key: str, label: str) -> list[tuple[str, float, float, str]]:
            return [
                (f"{label}, twiss q1", o[f"{key}_q1"], q1, "thick transfer matrices"),
                (f"{label}, twiss length [m]", o[f"{key}_length"], NCELL * LCELL, "16 cells of 4 m"),
                (f"{label}, survey end z [m]", o[f"{key}_z"], NCELL * LCELL, "16 cells of 4 m"),
                (f"{label}, qd passages in track", o[f"{key}_visits"], NCELL, "nturn=1, 16 qd"),
            ]

        print("Control cases:")
        controls = _madng.report(
            cases("none", "no cycle") + cases("marker", "cycle('mk')"), rtol=1e-9, atol=0
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Cycle at the first element of the traversal:")
        defect = _madng.report(
            cases("start", "cycle('$start')") + cases("end_back", "cycle('$end'), dir=-1"),
            rtol=1e-9,
            atol=0,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">track and survey</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

