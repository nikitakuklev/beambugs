---
title: "TRK-28: adaptive slicing skips elements with their own method once any element has warned"
hide:
  - toc
---

# TRK-28 — `adaptive` slicing skips elements with their own `method` once any element has warned

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L1656-L1671`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1656-L1671)<br>[`madl_etrck.mad#L1608`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1608)<br>[`madl_etrck.mad#L1517-L1525`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1517-L1525)<br>[`mad_cmd_track.rst#L163`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L163) |

With `adaptive=true` or `adaptive='save'`, `track` raises the number of slices of
elements that are integrated too coarsely. Once an element with fixed slice weights, which cannot be
raised, has printed its warning, every later element with its own `method` is skipped: it keeps its
slices and is not reported. For a 2 m, 0.1 rad `sbend` with gradient `k1 = 0.3` m⁻² and `method=4`
behind a strong sextupole with two slice weights, the transfer-matrix element R₂₁ (∂px/∂x) is
−0.4005 instead of −0.4902 m⁻¹. With the sextupole off or behind the bend, the bend gets 46 slices
and agrees with the exact matrix. Elements that use the command's method are adapted correctly.

Run `python TRK-28.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-28.py"

    [Download TRK-28.py](TRK-28.py)

    ```python
    """TRK-28: `adaptive` slicing skips elements with their own `method` once any element has warned

    With `adaptive=true` or `adaptive='save'`, `track` raises the number of slices of elements that are
    integrated too coarsely. Once an element with fixed slice weights, which cannot be raised, has
    printed its warning, every later element with its own `method` is skipped: it keeps its slices and
    is not reported. For a 2 m, 0.1 rad `sbend` with gradient `k1 = 0.3` m⁻² and `method=4` behind a
    strong sextupole with two slice weights, the transfer-matrix element R₂₁ (∂px/∂x) is −0.4005
    instead of −0.4902 m⁻¹. With the sextupole off or behind the bend, the bend gets 46 slices and
    agrees with the exact matrix. Elements that use the command's method are adapted correctly.

    The script tracks an order-1 damap through a sextupole with slice weights and a gradient `sbend`
    with `method=4`, and compares the matrix with the closed form of a sector bend with gradient. The
    sextupole acts as a drift on the axis; at full strength its slices are too coarse and it warns. The
    sextupole switched off, the reverse order and the bend with the method of the command are the
    control cases.
    """

    import math
    import sys

    import _madng

    L, ANGLE, K1 = 2.0, 0.1, 0.3  # combined-function bend: length [m], angle [rad], gradient [1/m²]

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local sextupole, sbend in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=7 }
    local function run (key, adaptive, coarse, method, last)
      -- the slice weights of the sextupole are kept by adaptive; at k2=2000 their phase is above the bound
      local s = sextupole 's' { l=0.2, k2=coarse and 2000 or 0, nslice={0.6, 0.4}, method=4 }
      local q = sbend 'q' { l=2, angle=0.1, k1=0.3, method=method, fringe=0 }
      local seq = last and sequence { l=2.2, refer='entry', q, s } or sequence { l=2.2, refer='entry', s, q }
      local n
      io.stderr:write('case ', key, '\n') -- separates the warnings of the commands
      local _, m = track { sequence=seq, beam=b, X0=damap {nv=6, mo=1}, adaptive=adaptive, save=false,
                           atslice=\e,m -> do if e.name == 'q' then n = m.nsl end end }
      printf("%s_n = %d\n%s_R21 = %.17g\n%s_R43 = %.17g\n", key, n, key, m[1].px:get'100000', key, m[1].py:get'001000')
    end
    for a,adaptive in pairs{ on=true, save='save' } do
      run('alone_'..a  , adaptive, false, 4)
      run('last_'..a   , adaptive, true , 4, true)
      run('command_'..a, adaptive, true)
      run('first_'..a  , adaptive, true , 4)
    end
    run('without', false, false, 4)
    """


    def main() -> None:
        print(_madng.mad_version())
        run = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(run["stdout"])
        # Sector bend with gradient, on the axis: R21 = −ω sin(ωl), ω² = k₁ + h², and R43 = κ sinh(κl),
        # κ² = k₁. The sextupole acts on the axis as a drift: R21 and R43 are those of the bend on either side.
        wx, wy = math.sqrt(K1 + (ANGLE / L) ** 2), math.sqrt(K1)
        r21, r43 = -wx * math.sin(wx * L), wy * math.sinh(wy * L)

        def cases(key, label):
            label = f"{label}, nslice={o[f'{key}_n']:.0f}"
            return [
                (f"{label}, R21 [1/m]", o[f"{key}_R21"], r21, "−ω sin(ωl)"),
                (f"{label}, R43 [1/m]", o[f"{key}_R43"], r43, "κ sinh(κl)"),
            ]

        print("Control cases:")
        controls = []
        for a, text in (("on", "adaptive=true"), ("save", "adaptive='save'")):
            controls += cases(f"alone_{a}", f"{text}, sextupole off")
            controls += cases(f"last_{a}", f"{text}, sextupole behind the bend")
            controls += cases(f"command_{a}", f"{text}, method of the command")
        if _madng.report(controls, rtol=1e-6, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Bend with method=4 behind the sextupole that has warned:")
        defect = _madng.report(
            cases("first_on", "adaptive=true") + cases("first_save", "adaptive='save'"),
            rtol=1e-6,
            atol=0,
        )
        print(
            f"adaptive=false, sextupole off, nslice={o['without_n']:.0f}, R21 [1/m]: {o['without_R21']:.4g}"
        )
        # Text on stderr of the run with the sextupole in front of the bend, adaptive=true.
        text = run["stderr"].split("case first_on\n")[1].split("case ")[0]
        named = [e for e, tag in (("sextupole", "sextupole 's'"), ("bend", "sbend 'q'")) if tag in text]
        print(f"Elements named in the warnings of this command: {', '.join(named) or 'none'}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

