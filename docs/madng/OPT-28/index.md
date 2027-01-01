---
title: "OPT-28: twiss computes alfap, etap and gammatr with one β₀ for the whole turn, biasing them when changenrj changes the reference energy in part of a ring"
hide:
  - toc
---

# OPT-28 — `twiss` computes `alfap`, `etap` and `gammatr` with one β₀ for the whole turn, biasing them when `changenrj` changes the reference energy in part of a ring

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_twiss.mad#L199-L205`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L199-L205)<br>[`mad_dynmap.cpp#L451-L458`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L451-L458)<br>[`madl_dynmap.mad#L411-L425`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L411-L425)<br>[`mad_cmd_twiss.rst#L379-L394`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L379-L394) |

`twiss` obtains the momentum compaction αₚ, phase slip and transition γ_tr (`alfap`,
`etap`, `gammatr`) from the closed-orbit path length β(L/β₀ − Δt), with L the ring length, β and β₀
the orbit and reference speeds in units of c, and Δt the change of `t` over a turn. When `changenrj`
patches change the reference energy in part of the ring, `t` accumulates there with the local β₀,
but the formula uses one β₀ for the whole turn. For protons of 1.3 GeV total energy in a 96 m ring
whose straights have a reference 0.3 GeV higher, αₚ is 0.2614 instead of 0.2473 from matrix optics,
and γ_tr is 1.956 instead of 2.011. The tunes are correct.

Run `python OPT-28.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-28.py"

    [Download OPT-28.py](OPT-28.py)

    ```python
    """OPT-28: `twiss` computes `alfap`, `etap` and `gammatr` with one β₀ for the whole turn, biasing them when `changenrj` changes the reference energy in part of a ring

    `twiss` obtains the momentum compaction αₚ, phase slip and transition γ_tr (`alfap`, `etap`,
    `gammatr`) from the closed-orbit path length β(L/β₀ − Δt), with L the ring length, β and β₀ the
    orbit and reference speeds in units of c, and Δt the change of `t` over a turn. When `changenrj`
    patches change the reference energy in part of the ring, `t` accumulates there with the local β₀,
    but the formula uses one β₀ for the whole turn. For protons of 1.3 GeV total energy in a 96 m ring
    whose straights have a reference 0.3 GeV higher, αₚ is 0.2614 instead of 0.2473 from matrix optics,
    and γ_tr is 1.956 instead of 2.011. The tunes are correct.

    The script runs `twiss` for protons of 1.3 GeV total energy in a 96 m ring of six FODO cells with
    bends, whose 12 straights lie between two `changenrj` patches of opposite signs. The patches move no
    particle and enclose no magnet, so the expected values are those of the ring without change, from
    3×3 transfer matrices. The controls are the ring without change, and the tunes and the length of the
    closed orbit with the patches.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    CELLS, CELL = 6, 16.0  # number and length of the cells [m]
    LQ, K1, LB = 0.6, 0.25, 3.0  # quadrupole length [m] and strength [m⁻²], bend length [m]
    ANGLE = math.pi / CELLS  # two sector bends per cell
    ENERGY, CHANGES = 1.3, {"none": 0.0, "up": 0.3, "down": -0.3}  # [GeV]

    SCRIPT = r"""
    local sequence, beam, twiss, track in MAD
    local quadrupole, sbend, changenrj in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=1.3 }
    printf("mass = %.17g\n", bm.mass)
    for key,de in pairs{ none=0, up=.3, down=-.3 } do
      local s = { l=96, refer='entry', beam=bm }
      for i=0,5 do for j=0,1 do -- two half cells: quadrupole, bend, straight between two patches
        local at = 16*i+8*j
        s[#s+1] = quadrupole { at=at   , l=.6, k1=j == 0 and .25 or -.25 }
        s[#s+1] = sbend      { at=at+1 , l=3, angle=math.pi/6 }
        s[#s+1] = changenrj  { at=at+4.5, dnrj= de }
        s[#s+1] = changenrj  { at=at+7.5, dnrj=-de }
      end end
      local seq = sequence (s)
      local tw = twiss { sequence=seq, info=0 }
      for _,k in ipairs{'alfap', 'etap', 'gammatr', 'q1', 'q2'} do printf("%s_%s = %.17g\n", key, k, tw[k]) end
      local _, m = track { sequence=seq, totalpath=true, save=false, info=0 } -- t = -cT
      printf("%s_length = %.17g\n", key, -m[1].t*bm.beta)
    end
    """


    def drift(length: float) -> np.ndarray:
        return np.array([[1, length, 0], [0, 1, 0], [0, 0, 1]])


    def quad(k: float) -> np.ndarray:
        w = math.sqrt(abs(k))
        c, s = (math.cos, math.sin) if k > 0 else (math.cosh, math.sinh)
        x = w * LQ
        return np.array([[c(x), s(x) / w, 0], [-math.copysign(w, k) * s(x), c(x), 0], [0, 0, 1]])


    def compaction() -> float:
        """αₚ = (1/C) ∮ D/ρ ds from 3×3 matrices of (x, x′, δ)."""
        rho, c, s = LB / ANGLE, math.cos(ANGLE), math.sin(ANGLE)
        bend = np.array([[c, rho * s, rho * (1 - c)], [-s / rho, c, s], [0, 0, 1]])
        half = [drift(1 - LQ), bend, drift(CELL / 2 - 1 - LB)]
        parts = [quad(K1), *half, quad(-K1), *half]
        m = np.eye(3)
        for p in parts:
            m = p @ m
        d = np.append(np.linalg.solve(np.eye(2) - m[:2, :2], m[:2, 2]), 1)
        total = 0.0
        for p in parts:
            if p is bend:  # ∫ D/ρ ds over the bend from D, D′ at its entrance
                total += d[0] * s + d[1] * rho * (1 - c) + rho * (ANGLE - s)
            d = p @ d
        return total / CELL


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        alfap = compaction()
        etap, gammatr = alfap - (o["mass"] / ENERGY) ** 2, alfap**-0.5
        want = {
            "alfap": (alfap, "(1/C) ∮ D/ρ ds, matrix optics"),
            "etap": (etap, "αₚ − 1/γ²"),
            "gammatr": (gammatr, "αₚ^(−1/2)"),
        }

        def cases(key: str) -> list[tuple[str, float, float, str]]:
            return [
                (f"change {CHANGES[key]:+.1f} GeV, {k}", o[f"{key}_{k}"], value, why)
                for k, (value, why) in want.items()
            ]

        controls = cases("none")
        for key in ("up", "down"):
            name = f"change {CHANGES[key]:+.1f} GeV"
            controls += [
                (f"{name}, length of the closed orbit [m]", o[f"{key}_length"], CELLS * CELL, "ring"),
                (f"{name}, q1", o[f"{key}_q1"], o["none_q1"], "ring without change"),
                (f"{name}, q2", o[f"{key}_q2"], o["none_q2"], "ring without change"),
            ]
        print("Control cases:")
        if _madng.report(controls, rtol=1e-10, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Reference energy changed in 12 straights of 3 m:")
        _madng.verdict(_madng.report(cases("up") + cases("down"), rtol=1e-10, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">ring with the reference changed in one half, magnets included</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">ring with the reference changed in the straights only, up and down</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

