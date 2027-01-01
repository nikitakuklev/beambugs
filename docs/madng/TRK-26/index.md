---
title: "TRK-26: The backward dipole fringe stops after four iterations and misses the inverse at strong pole-face angles"
hide:
  - toc
---

# TRK-26 — The backward dipole fringe stops after four iterations and misses the inverse at strong pole-face angles

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [`madl_dynmap.mad#L2557-L2569`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2557-L2569)<br>[`madl_dynmap.mad#L2593-L2612`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2593-L2612)<br>[`mad_dynmap.cpp#L1925-L1939`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1925-L1939)<br>[`mad_dynmap.cpp#L1974-L1992`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1974-L1992)<br>[`mad_val_dircharge.rst#L36`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_dircharge.rst#L36)<br>[`mad_phy_dynmap.rst#L126`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L126) |

The inverse of the dipole fringe field, used in backward tracking, solves for the
vertical momentum `py` with four fixed-point iterations and no convergence test. At strong
pole-face angles and large amplitudes this is insufficient, so backward tracking does not undo
forward tracking. For a 1 m, 1 rad `sbend` with a 1 rad pole face, vertical offset y = 30 mm and
`py` = 120 mrad, a round trip leaves `py` off by 4.096×10⁻⁹ and its y³ coefficient off by
1.122×10⁻³. At 45° with y = 30 mm and `py` = 30 mrad, the `py` error is 1.563×10⁻¹³, and at 0.1 rad
it is exact to rounding. Forward tracking is correct.

Run `python TRK-26.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-26.py"

    [Download TRK-26.py](TRK-26.py)

    ```python
    """TRK-26: The backward dipole fringe stops after four iterations and misses the inverse at strong pole-face angles

    The inverse of the dipole fringe field, used in backward tracking, solves for the vertical momentum
    `py` with four fixed-point iterations and no convergence test. At strong pole-face angles and large
    amplitudes this is insufficient, so backward tracking does not undo forward tracking. For a 1 m, 1
    rad `sbend` with a 1 rad pole face, vertical offset y = 30 mm and `py` = 120 mrad, a round trip
    leaves `py` off by 4.096×10⁻⁹ and its y³ coefficient off by 1.122×10⁻³. At 45° with y = 30 mm and
    `py` = 30 mrad, the `py` error is 1.563×10⁻¹³, and at 0.1 rad it is exact to rounding. Forward
    tracking is correct.

    The script tracks the isolated entry fringe forward and backward and compares it with the map of its
    generating function, whose inverse it solves to convergence. It then tracks a damap forward and
    backward through a bend, which must give the identity, for a hard and a soft edge. The forward
    fringe, a weak pole face and `fringe=false` are the control cases, and the last lines show that the
    inverse stopped after four evaluations reproduces the values of MAD-NG.
    """

    import math
    import sys

    import _madng

    K0 = 1.0  # dipole field over the rigidity [1/m]
    # px, y [m] and py in the frame of an isolated pole face; px = sin(angle of the orbit to its normal).
    FACES = {
        "small": (math.sin(0.1), 0.01, 0.01),
        "deg45": (math.sin(math.pi / 4), 0.03, 0.03),
        "rad1": (math.sin(1.0), 0.03, 0.12),
    }
    LABEL = {
        "small": "e1=0.1 rad, 10 mm, 10 mrad",
        "deg45": "e1=45°, 30 mm, 30 mrad",
        "rad1": "e1=1 rad, 30 mm, 120 mrad",
    }

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local sbend in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    printf("beta = %.17g\n", b.beta)
    local function out (k, z) for _,c in ipairs{'x','y','py','t'} do
      printf("%s_%s = %.17g\n", k, c, type(z[c]) == 'number' and z[c] or z[c]:get0()) end end
    -- (1) the entry fringe alone: no body, no exit fringe, no pole-face rotation
    for name,a in pairs{ small={0.1,0.01,0.01}, deg45={math.pi/4,0.03,0.03}, rad1={1,0.03,0.12} } do
      local s = sequence { l=1, refer='entry', sbend { at=0, l=1, lrad=1, angle=1, kill_body=true, kill_exi_fringe=true } }
      for dname,dir in pairs{ fwd=1, bwd=-1 } do for fname,mo in pairs{ particle=false, cpp=1 } do
        local _, m = track { sequence=s, beam=b, X0={px=math.sin(a[1]), y=a[2], py=a[3]}, dir=dir, mapdef=mo, save=false }
        out(name..'_'..dname..'_'..fname, m[1])
      end end
    end
    -- (2) a bend of 1 m and 1 rad tracked forward, then backward; hard: hgap=0, soft: hgap=50 mm, fint=0.5
    for name,a in pairs{ small={0.1,0.01,0.01}, deg45={math.pi/4,0.03,0.03}, rad1={1,0.03,0.12} } do
      for ename,gap in pairs{ hard=0, soft=0.05 } do for fname,fringe in pairs{ on=true, off=false } do
        local s = sequence { l=1, refer='entry', sbend { at=0, l=1, angle=1, e1=a[1], hgap=gap, fint=0.5,
                                                         kill_exi_fringe=true } }
        for flow,cmap in pairs{ lua=false, cpp=true } do
          local X = damap { nv=6, mo=3 } :set0 { 0, 0, a[2], a[3], 0, 0 }
          local _, f = track { sequence=s, beam=b, X0=X   , fringe=fringe, cmap=cmap, save=false }
          local _, r = track { sequence=s, beam=b, X0=f[1], fringe=fringe, cmap=cmap, dir=-1, save=false }
          local d, k = r[1].py - X.py, 'trip_'..name..'_'..ename..'_'..fname..'_'..flow
          printf("%s_c = %.17g\n%s_y3 = %.17g\n", k, d:get0(), k, d:get'003000')
        end
      end end
    end
    """


    def angle_function(px, py, beta):
        """u and its derivatives in px, py, pt at pt = 0 for the hard-edge fringe of a dipole.

        The generating function is k₀ u y²/2 with u = x'/(1 + y'²), x' = px/pz, y' = py/pz, that is
        u = px pz/w², w² = 1 − px² and pz² = w² − py².
        """
        w2 = 1 - px * px
        pz = math.sqrt(w2 - py * py)
        u = px * pz / w2
        return (
            u,
            pz / w2 - px * px / (pz * w2) + 2 * px * px * pz / w2**2,
            -px * py / (pz * w2),
            (px / (pz * w2) - 2 * px * pz / w2**2) / beta,
        )


    def forward(px, y, py, beta):
        u, ux, uy, ut = angle_function(px, py, beta)
        yn = 2 * y / (1 + math.sqrt(1 - 2 * K0 * uy * y))
        return {"x": K0 * ux * yn**2 / 2, "y": yn, "py": py - K0 * u * yn, "t": K0 * ut * yn**2 / 2}


    def backward(px, y, py, beta, evaluations):
        """Inverse of forward: the fixed point py₀ = py + k₀ u(px, py₀) y, then x, y and t with the
        derivatives at the last argument of u. 40 evaluations converge to rounding."""
        p = py
        for _ in range(evaluations):
            at, p = p, py + K0 * angle_function(px, p, beta)[0] * y
        _, ux, uy, ut = angle_function(px, at, beta)
        return {
            "x": -K0 * ux * y * y / 2,
            "y": y - K0 * uy * y * y / 2,
            "py": p,
            "t": -K0 * ut * y * y / 2,
        }


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        beta = o["beta"]
        ways = {"fwd": "forward", "bwd": "backward"}

        def face(name, way, ref, how):
            return [
                (
                    f"face, {LABEL[name]}, {ways[way]}, {text} py",
                    o[f"{name}_{way}_{flow}_py"],
                    ref["py"],
                    how,
                )
                for flow, text in (("particle", "particle"), ("cpp", "C++ damap"))
            ]

        def trip(name, edge, state):
            return [
                (
                    f"bend, {LABEL[name]}, {edge} edge, fringe {state}, forward then backward, {text} {c}",
                    o[f"trip_{name}_{edge}_{state}_{flow}_{key}"],
                    0.0,
                    "identity",
                )
                for flow, text in (("lua", "Lua"), ("cpp", "C++"))
                for key, c in (("c", "Δpy"), ("y3", "Δpy[y³]"))
            ]

        print("Control cases:")
        controls = []
        for name, start in FACES.items():
            controls += face(name, "fwd", forward(*start, beta), "generating function")
        controls += trip("rad1", "hard", "off")
        controls += face("small", "bwd", backward(*FACES["small"], beta, 40), "converged inverse")
        controls += trip("small", "hard", "on") + trip("small", "soft", "on")
        if _madng.report(controls, rtol=0, atol=3e-14):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Backward dipole fringe:")
        defect = []
        for name in ("deg45", "rad1"):
            defect += face(name, "bwd", backward(*FACES[name], beta, 40), "converged inverse")
        for name in ("deg45", "rad1"):
            defect += trip(name, "hard", "on")
        defect = _madng.report(defect + trip("rad1", "soft", "on"), rtol=0, atol=3e-14)
        print("The same inverse stopped after four evaluations:")
        four = []
        for name in ("deg45", "rad1"):
            four += face(name, "bwd", backward(*FACES[name], beta, 4), "four evaluations")
        _madng.report(four, rtol=0, atol=3e-14)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">round trips at 1 rad, hard and soft edge</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">isolated hard edge against the exact inverse; round trips in realistic regimes</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

