---
title: "MAP-13: gphys.beamsize with knobs aborts on sqrt(0) when the monochromatic size vanishes"
hide:
  - toc
---

# MAP-13 — `gphys.beamsize` with knobs aborts on `sqrt(0)` when the monochromatic size vanishes

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_gphys.mad#L3082-L3097`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L3082-L3097)<br>[`mad_tpsa_fun.c#L315-L321`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa_fun.c#L315-L321)<br>[`madl_gphys.mad#L3066-L3080`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L3066-L3080)<br>[`madl_gphys.mad#L3120-L3123`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L3120-L3123)<br>[`madl_gphys.mad#L3126-L3156`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L3126-L3156)<br>[`mad_mod_gphys.rst#L145-L147`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L145-L147) |

`gphys.beamsize` on a GTPSA with parameters (knobs) aborts with `invalid domain
sqrt(+0.0000E+00)` when the monochromatic rms size, the one at energy deviation pt = 0, vanishes for
every knob value. The sum of squares is then a zero series, whose square root is rejected, although
the size is 0 and the same call without knobs returns it. For a beam without vertical emittance, a
full pt width of 2×10⁻³ and the coordinate 3y + 0.1(1 + k/2)pt with knob k, the two sizes are 0 and
5.774×10⁻⁵(1 + k/2). The default call for all orders also aborts for a coordinate without linear
transverse terms, because its size at order 1 is zero.

Run `python MAP-13.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-13.py"

    [Download MAP-13.py](MAP-13.py)

    ```python
    """MAP-13: `gphys.beamsize` with knobs aborts on `sqrt(0)` when the monochromatic size vanishes

    `gphys.beamsize` on a GTPSA with parameters (knobs) aborts with `invalid domain sqrt(+0.0000E+00)`
    when the monochromatic rms size, the one at energy deviation pt = 0, vanishes for every knob value.
    The sum of squares is then a zero series, whose square root is rejected, although the size is 0 and
    the same call without knobs returns it. For a beam without vertical emittance, a full pt width of
    2×10⁻³ and the coordinate 3y + 0.1(1 + k/2)pt with knob k, the two sizes are 0 and 5.774×10⁻⁵(1 +
    k/2). The default call for all orders also aborts for a coordinate without linear transverse terms,
    because its size at order 1 is zero.

    The script calls `beamsize` without and with one knob for the flat beam, for the same coordinate with
    a finite vertical size, and for (5 − 2k)(pt + 8xy) at order 1, at order 2 and at all orders. The
    expected sizes are the exact moments of independent Gaussian coordinates and a uniform pt. The calls
    without a knob and those with a nonzero monochromatic size are the control cases.
    """

    import math
    import sys

    import _madng

    WIDTH = 2e-3  # full width of the uniform pt distribution
    SX, SY = 3e-4, 1e-5  # rms of x and of y (y is 0 in the flat beam)

    SCRIPT = r"""
    local damap in MAD
    local beamsize in MAD.gphys
    local printf in MAD.utility
    local num = \v -> type(v) == 'number'
    local function out (k, x, sig, mo)
      local ok, geo, tot = pcall(beamsize, x, sig, mo)
      printf("%s_ok = %d\n", k, ok and 1 or 0)
      if not ok then return end
      if not mo then geo, tot = geo[2], tot[2] end
      for n,v in pairs{geo=geo, tot=tot} do
        printf("%s_%s0 = %.17g\n", k, n, num(v) and v or v:get0())
        printf("%s_%s1 = %.17g\n", k, n, num(v) and 0 or v:get'0000001')
      end
    end
    local round, flat = {3e-4,3e-5,1e-5,1e-6,2e-3}, {3e-4,3e-5,0,0,2e-3}
    for np=0,1 do
      local m = damap{nv=6, mo=2, np=np, po=np}
      local k = np == 1 and m[7] or 0
      local y = 3*m.y + 0.1*(1 + 0.5*k)*m.pt
      local c = (5 - 2*k)*m.pt + (40 - 16*k)*(m.x*m.y)
      local tag = np == 1 and 'knob' or 'none'
      out(tag..'_round', y, round, 1)
      out(tag..'_flat' , y, flat , 1)
      out(tag..'_c1'   , c, round, 1)
      out(tag..'_c2'   , c, round, 2)
      out(tag..'_call' , c, round)
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        run = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(run["stdout"])
        w = WIDTH / math.sqrt(12)  # rms of pt
        # y = 3y + 0.1(1 + k/2)pt: sizes 3 sy and hypot(3 sy, 0.1 w (1 + k/2)).
        geo, disp = 3 * SY, 0.1 * w
        tot = math.hypot(geo, disp)
        # (5 - 2k)(pt + 8xy): independent x, y give <(8xy)^2> = (8 sx sy)^2 at order 2, nothing at order 1.
        pair = 8 * SX * SY
        exact = "moments of the beam"
        completes = "a size of 0 is valid"
        print("Control cases:")
        controls = _madng.report(
            [
                ("round beam, no knob, size at pt=0", o["none_round_geo0"], geo, exact),
                ("round beam, no knob, total size", o["none_round_tot0"], tot, exact),
                ("round beam, knob, size at pt=0", o["knob_round_geo0"], geo, exact),
                ("round beam, knob, total size", o["knob_round_tot0"], tot, exact),
                (
                    "round beam, knob, total size, k term",
                    o["knob_round_tot1"],
                    disp**2 / 2 / tot,
                    exact,
                ),
                ("flat beam, no knob, size at pt=0", o["none_flat_geo0"], 0, exact),
                ("flat beam, no knob, total size", o["none_flat_tot0"], disp, exact),
                ("(5−2k)(pt+8xy), no knob, order 1, size at pt=0", o["none_c1_geo0"], 0, exact),
                ("(5−2k)(pt+8xy), no knob, order 1, total size", o["none_c1_tot0"], 5 * w, exact),
                ("(5−2k)(pt+8xy), no knob, all orders completes", o["none_call_ok"], 1, completes),
                ("(5−2k)(pt+8xy), knob, order 2, size at pt=0", o["knob_c2_geo0"], 5 * pair, exact),
                ("(5−2k)(pt+8xy), knob, order 2, k term", o["knob_c2_geo1"], -2 * pair, exact),
            ],
            rtol=1e-12,
            atol=1e-18,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("One knob and a vanishing size at pt=0 (1 = completes, 0 = aborts):")
        defect = _madng.report(
            [
                ("flat beam, order 1", o["knob_flat_ok"], 1, completes),
                ("(5−2k)(pt+8xy), order 1", o["knob_c1_ok"], 1, completes),
                ("(5−2k)(pt+8xy), all orders", o["knob_call_ok"], 1, completes),
            ],
            rtol=0,
            atol=0,
        )
        print(f"expected total size of the flat beam: {disp:.4g} + {disp / 2:.4g} k")
        messages = [line for line in run["stderr"].splitlines() if line.startswith("error:")]
        if messages:
            print(f"first message: {messages[0]}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

