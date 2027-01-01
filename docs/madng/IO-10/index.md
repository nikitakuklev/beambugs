---
title: "IO-10: sequence:misalign with an element as range ignores per-index lists and passes no index to callbacks"
hide:
  - toc
---

# IO-10 — `sequence:misalign` with an element as range ignores per-index lists and passes no index to callbacks

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_sequence.mad#L1258-L1281`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1258-L1281)<br>[`madl_sequence.mad#L1237-L1243`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1237-L1243)<br>[`madl_sequence.mad#L1298-L1317`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1298-L1317)<br>[`mad_gen_sequence.rst#L221-L225`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L221-L225) |

When `sequence:misalign` receives an element of the sequence as its range, it ignores
the index of that element. A per-index list is read as one uniform misalignment without offsets, so
the requested offset is dropped and any existing misalignment erased, and a callback receives `nil`
instead of the index, all without a message. In a 10 m line with a 1 m quadrupole of normalized
gradient k₁ = 0.6 m⁻² at index 3, a list whose third entry is a 3 mm horizontal offset leaves an
on-axis ray at exit position x = 0 instead of 8.983 mm, the analytic value for the offset
quadrupole. Selecting the quadrupole by name or by an index range applies the offset.

Run `python IO-10.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-10.py"

    [Download IO-10.py](IO-10.py)

    ```python
    """IO-10: `sequence:misalign` with an element as range ignores per-index lists and passes no index to callbacks

    When `sequence:misalign` receives an element of the sequence as its range, it ignores the index of
    that element. A per-index list is read as one uniform misalignment without offsets, so the requested
    offset is dropped and any existing misalignment erased, and a callback receives `nil` instead of the
    index, all without a message. In a 10 m line with a 1 m quadrupole of normalized gradient k₁ = 0.6
    m⁻² at index 3, a list whose third entry is a 3 mm horizontal offset leaves an on-axis ray at exit
    position x = 0 instead of 8.983 mm, the analytic value for the offset quadrupole. Selecting the
    quadrupole by name or by an index range applies the offset.

    The script misaligns the same quadrupole with a dense per-index list and with a callback that looks
    up that list, selecting it by name, by index range and as an element object, and tracks an on-axis
    ray. The expected offset is the list entry of index 3, and the expected exit position is the
    thick-quadrupole formula about the displaced axis. The name and index-range selections and a uniform
    offset applied to the element are the control cases.
    """

    import math
    import sys

    import _madng

    K1, LQ, LD = 0.6, 1.0, 5.0  # quadrupole gradient [1/m^2], its length and the path after it [m]
    DX = 3e-3  # offset that the list holds for the index of the quadrupole, 3 [m]

    SCRIPT = r"""
    local sequence, beam, track in MAD
    local quadrupole in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local list = { {dx=1e-3}, {dx=2e-3}, {dx=3e-3}, {dx=4e-3}, {dx=5e-3} } -- one entry per index
    local target = { -- three ways to select the same quadrupole
      name = \s -> 'q2', range = \s -> {3, 3, 'idx'}, element = \s -> s.q2 }
    local function case (key, tgt, mis, before)
      local s = sequence 'line' { l=10, refer='entry',
        quadrupole 'q1' { at=1, l=1, k1=0 }, quadrupole 'q2' { at=4, l=1, k1=0.6 },
        quadrupole 'q3' { at=7, l=1, k1=0 } }
      if before then s:misalign({dx=before}, {3, 3, 'idx'}) end
      s:misalign(mis, target[tgt](s))
      local a = s:ealign(3)
      local t = track { sequence=s, beam=beam{}, X0={0,0,0,0,0,0}, misalign=true }
      out(key..'_dx', a and a.dx or 0) out(key..'_x', t[#t].x)
    end
    for _,tgt in ipairs{'name', 'range', 'element'} do
      local idx = -1 -- index received by the callback, -1 for nil
      case('list_'..tgt, tgt, list)
      case('call_'..tgt, tgt, \i -> do idx = i or -1 return list[i] end)
      out('call_'..tgt..'_idx', idx)
    end
    case('uniform_element', 'element', {dx=3e-3})
    case('over_range'  , 'range'  , list, 7e-3)
    case('over_element', 'element', list, 7e-3)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # On-axis ray through a quadrupole displaced by dx, then a drift (paraxial):
        # x = dx (1 - cos wl) + L dx w sin wl, w = sqrt(k1)
        w = math.sqrt(K1)
        x_exp = DX * (1 - math.cos(w * LQ)) + LD * DX * w * math.sin(w * LQ)

        def cases(key: str) -> list[tuple[str, float, float, str]]:
            src = "uniform offset given" if key == "uniform_element" else "entry 3 of the list"
            rows = [
                (f"{key}, dx [m]", o[f"{key}_dx"], DX, src),
                (f"{key}, exit x [m]", o[f"{key}_x"], x_exp, "offset thick quadrupole + 5 m drift"),
            ]
            if f"{key}_idx" in o:
                rows.insert(0, (f"{key}, index received", o[f"{key}_idx"], 3.0, "index of q2"))
            return rows

        print("Control cases:")
        controls = _madng.report(
            cases("list_name")
            + cases("list_range")
            + cases("call_name")
            + cases("call_range")
            + cases("uniform_element")
            + cases("over_range"),
            rtol=1e-5,
            atol=0,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Quadrupole given as an element (index -1 stands for nil):")
        defect = _madng.report(
            cases("list_element") + cases("call_element") + cases("over_element"),
            rtol=1e-5,
            atol=0,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Found<br><small class="bb-scope">callbacks</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

