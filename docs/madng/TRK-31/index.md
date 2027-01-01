---
title: "TRK-31: frngmax=1 drops the quadrupole-fringe quarter of the pole-face gradient wedge"
hide:
  - toc
---

# TRK-31 — `frngmax=1` drops the quadrupole-fringe quarter of the pole-face gradient wedge

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_dynmap.mad#L2347-L2367`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2347-L2367)<br>[`mad_dynmap.cpp#L1695-L1714`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1695-L1714)<br>[`madl_dynmap.mad#L2773-L2776`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2773-L2776)<br>[`mad_dynmap.cpp#L2129-L2132`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L2129-L2132)<br>[`mad_phy_differences.rst#L146`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_differences.rst#L146)<br>[`mad_phy_dynmap.rst#L120`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L120)<br>[`mad_phy_dynmap.rst#L129`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L129) |

With the multipole fringe enabled (`fringe.mult`), the pole-face wedge of a gradient
bend shifts a quarter-share of its second-order kick to the quadrupole fringe. When `frngmax=1`,
that quadrupole fringe is not computed, leaving the wedge kick wrong in both the Lua and compiled
maps. For a quadrupole gradient k₁ = 0.3 m⁻² behind a 30° pole face, the x² and y² coefficients of
the horizontal momentum `px` are 0.2309 and −0.1299 m⁻² instead of +0.1732 and −0.1732 m⁻². The
expected magnitude is k₁ tan e (e the face angle), which `frngmax=2` and a magnet without fringe
fields reproduce.

Run `python TRK-31.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-31.py"

    [Download TRK-31.py](TRK-31.py)

    ```python
    """TRK-31: `frngmax=1` drops the quadrupole-fringe quarter of the pole-face gradient wedge

    With the multipole fringe enabled (`fringe.mult`), the pole-face wedge of a gradient bend shifts a
    quarter-share of its second-order kick to the quadrupole fringe. When `frngmax=1`, that quadrupole
    fringe is not computed, leaving the wedge kick wrong in both the Lua and compiled maps. For a
    quadrupole gradient k₁ = 0.3 m⁻² behind a 30° pole face, the x² and y² coefficients of the
    horizontal momentum `px` are 0.2309 and −0.1299 m⁻² instead of +0.1732 and −0.1732 m⁻². The
    expected magnitude is k₁ tan e (e the face angle), which `frngmax=2` and a magnet without fringe
    fields reproduce.

    The script reads the second-order coefficients `px[x²]`, `px[y²]` and `py[x y]` of an isolated 30°
    entry pole face with `k1 = 0.3` m⁻² and zero dipole field, in both the Lua and C++ maps, and
    compares them against the exact hard-edge wedge law k₁ tan e. The same face without fringe fields
    and with `frngmax=2` are the control cases.
    """

    import math
    import sys

    import _madng

    K1, E1 = 0.3, math.pi / 6  # gradient [1/m²] and entry pole-face angle [rad]

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local sbend in MAD.element
    local fringe in MAD.element.flags
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    for flow,cmap in pairs{ lua=false, cpp=true } do
      -- the entry face alone: gradient without dipole field, no body, no exit fringe
      for name,f in pairs{ none={fringe.none}, max2={fringe.mult, 2}, max1={fringe.mult, 1} } do
        local e = sbend 'mag' { at=0, l=1, lrad=1, angle=0.2, k0=0, k1=0.3, e1=math.pi/6,
                                fringe=f[1], frngmax=f[2], kill_body=true, kill_exi_fringe=true }
        local _, m = track { sequence=sequence { l=1, refer='entry', e }, beam=b,
                             X0=damap { nv=6, mo=2 }, cmap=cmap, save=false }
        printf("%s_%s_xx = %.17g\n%s_%s_yy = %.17g\n%s_%s_xy = %.17g\n", name, flow, m[1].px:get'200000',
               name, flow, m[1].px:get'002000', name, flow, m[1].py:get'101000')
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # Gradient in the wedge between the pole face, tilted by e, and the plane of the body: at height x
        # the field k₁x acts over the length x tan e, so px += k₁ tan(e) x², and by Maxwell's equations
        # px −= k₁ tan(e) y² and py −= 2 k₁ tan(e) x y. The multipole fringe changes none of the three.
        kt = K1 * math.tan(E1)
        law = {"xx": ("px[x²]", kt), "yy": ("px[y²]", -kt), "xy": ("py[x y]", -2 * kt)}

        def face(name, label):
            return [
                (f"face, {label}, {text}, {c}", o[f"{name}_{flow}_{key}"], ref, "k₁ tan e")
                for flow, text in (("lua", "Lua"), ("cpp", "C++"))
                for key, (c, ref) in law.items()
            ]

        print("Control cases:")
        controls = face("none", "no fringe") + face("max2", "fringe.mult, frngmax=2")
        if _madng.report(controls, rtol=0, atol=1e-13):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Tilted face with frngmax=1:")
        defect = _madng.report(face("max1", "fringe.mult, frngmax=1"), rtol=0, atol=1e-13)
        print(f"k₁ tan(e)/4 = {kt / 4:.4g}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also whole `sbend`</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

