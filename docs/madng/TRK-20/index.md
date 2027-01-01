---
title: "TRK-20: track closes the misalignment of a curved genmap in the straight frame"
hide:
  - toc
---

# TRK-20 — `track` closes the misalignment of a curved `genmap` in the straight frame

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L3441-L3452`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3441-L3452)<br>[`madl_etrck.mad#L3460-L3472`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3460-L3472)<br>[`madl_dynmap.mad#L477-L502`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L477-L502)<br>[`mad_dynmap.cpp#L336-L369`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L336-L369)<br>[`madl_etrck.mad#L1429-L1431`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1429-L1431)<br>[`madl_esurv.mad#L433-L437`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_esurv.mad#L433-L437)<br>[`madl_esurv.mad#L602-L603`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_esurv.mad#L602-L603)<br>[`mad_phy_geomap.rst#L54`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_geomap.rst#L54)<br>[`mad_gen_elements.rst#L744`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L744) |

When a `genmap` with a nonzero `angle` is shifted horizontally (`dx`), `survey` closes
the misalignment at the exit of the arc, whereas `track` closes it as if the element were straight.
For a 100 GeV/c proton entering on the displaced axis of a 2 m, 0.2 rad `genmap` with `dx = 1` mm,
the exit horizontal position `x` is 1.000 mm instead of 0.9801 mm and the longitudinal coordinate
`t` is 0 instead of −0.1987 mm. Rigid-frame geometry gives `x = dx cos α` and
`t = −dx sin α / β₀` (α the bend angle, β₀ the reference velocity over c), which the underlying
`sbend` reproduces. Aligned curved maps and straight maps with `dx` are correct.

Run `python TRK-20.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-20.py"

    [Download TRK-20.py](TRK-20.py)

    ```python
    """TRK-20: `track` closes the misalignment of a curved `genmap` in the straight frame

    When a `genmap` with a nonzero `angle` is shifted horizontally (`dx`), `survey` closes the
    misalignment at the exit of the arc, whereas `track` closes it as if the element were straight. For
    a 100 GeV/c proton entering on the displaced axis of a 2 m, 0.2 rad `genmap` with `dx = 1` mm, the
    exit horizontal position `x` is 1.000 mm instead of 0.9801 mm and the longitudinal coordinate `t`
    is 0 instead of −0.1987 mm. Rigid-frame geometry gives `x = dx cos α` and `t = −dx sin α / β₀` (α
    the bend angle, β₀ the reference velocity over c), which the underlying `sbend` reproduces. Aligned
    curved maps and straight maps with `dx` are correct.

    The script tracks a particle entering on the displaced axis of a 2 m `genmap` holding the order-2
    map of an `sbend` of angle 0.2 rad with `dx = 1` mm, and compares exit `x` and `t` against the
    rigid-frame closure of an arc. The survey of the curved `genmap`, the underlying `sbend`, an
    aligned curved `genmap` and a straight `genmap` with `dx = 1` mm are the control cases.
    """

    import math
    import sys

    import _madng

    L, ANGLE, DX = 2.0, 0.2, 1e-3  # length [m], bend angle [rad], horizontal shift [m]

    SCRIPT = r"""
    local beam, sequence, survey, track in MAD
    local E = MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', pc=100 }
    printf("beta = %.17g\n", b.beta)
    for shape,angle in pairs{ straight=0, curved=0.2 } do
      -- order-2 map of the element, used by the genmap in its place
      local _, ref = track { sequence=sequence { l=2, refer='entry', E.sbend { at=0, l=2, angle=angle } },
                             beam=b, X0={}, mapdef=2, fringe=false, save=false }
      for name,dx in pairs{ none=0, dx=1e-3 } do
        local al = dx == 0 and {} or { dx=dx }
        local els = { sbend  = E.sbend  'e' { at=0, l=2, angle=angle, misalign=al },
                      genmap = E.genmap 'e' { at=0, l=2, angle=angle, misalign=al, damap=ref[1] } }
        for kind,e in pairs(els) do
          local seq = sequence { l=2, refer='entry', e }
          local key = shape..'_'..name..'_'..kind
          local sv = survey { sequence=seq }
          printf("%s_X = %.17g\n", key, sv.x[#sv])
          local _, m = track { sequence=seq, beam=b, X0={ x=dx }, fringe=false, save=false }
          printf("%s_x = %.17g\n%s_t = %.17g\n", key, m[1].x, key, m[1].t)
        end
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        beta = o["beta"]
        # A ray entering on the displaced axis leaves the displaced exit at R_y(+α) (dx, 0, 0) in the
        # nominal exit frame: x = dx cos α and longitudinal offset dz = −dx sin α, so t = −dx sin α / β₀.
        rho = L / ANGLE

        def cases(kind, shape, name):
            angle = ANGLE if shape == "curved" else 0.0
            dx = DX if name == "dx" else 0.0
            key = f"{shape}_{name}_{kind}"
            label = f"{shape} {kind}, {'aligned' if name == 'none' else 'dx = 1 mm'}"
            return [
                (f"{label}, particle x [m]", o[f"{key}_x"], dx * math.cos(angle), "dx cos α"),
                (
                    f"{label}, particle t [m]",
                    o[f"{key}_t"],
                    -dx * math.sin(angle) / beta if dx and angle else 0.0,
                    "−dx sin α / β₀",
                ),
            ]

        print("Control cases:")
        controls = [
            (
                "curved genmap, dx = 1 mm, survey X [m]",
                o["curved_dx_genmap_X"],
                -rho * (1 - math.cos(ANGLE)),
                "exit of the arc",
            ),
            *cases("sbend", "curved", "dx"),
            *cases("genmap", "curved", "none"),
            *cases("genmap", "straight", "dx"),
        ]
        if _madng.report(controls, rtol=0, atol=1e-14):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Misaligned curved genmap (angle = 0.2 rad, dx = 1 mm):")
        _madng.verdict(_madng.report(cases("genmap", "curved", "dx"), rtol=0, atol=1e-14))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">`genmap` with `dx`, particles</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Found<br><small class="bb-scope">`genmap` with `dx`, particles</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also `linmap`, `dz`, `dtheta`, `dpsi` and both damap flows</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

