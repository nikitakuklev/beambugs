---
title: "OPT-01: twiss with totalpath=true counts L/β₀ twice in the path length of alfap, etap and gammatr"
hide:
  - toc
---

# OPT-01 — `twiss` with `totalpath=true` counts L/β₀ twice in the path length of `alfap`, `etap` and `gammatr`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_twiss.mad#L194-L205`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L194-L205)<br>[`madl_twiss.mad#L846`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L846)<br>[`madl_track.mad#L644-L647`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L644-L647)<br>[`mad_dynmap.cpp#L441-L458`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L441-L458)<br>[`mad_cmd_twiss.rst#L241-L244`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L241-L244)<br>[`mad_phy_intro.rst#L55`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_intro.rst#L55)<br>[`mad_cmd_twiss.rst#L379-L402`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L379-L402) |

With `totalpath=true`, `twiss` returns wrong momentum compaction αₚ, phase slip η and
transition γ_tr (`alfap`, `etap`, `gammatr`). It takes the closed-orbit path length as
β(L/β₀ − Δt), with L the ring length, β and β₀ the closed-orbit and reference velocities over c and
Δt the change of `t` over a turn; this holds for the default relative time, but with
`totalpath=true`, `t` already includes the flight time, and the path length comes out near 2L. For
protons of 3 GeV total energy in a 72 m ring of six FODO cells with bends, αₚ is 0.1938 instead of
0.2898 from linear matrix optics, and γ_tr 2.272 instead of 1.858. The tunes and the default
`totalpath=false` are correct.

Run `python OPT-01.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-01.py"

    [Download OPT-01.py](OPT-01.py)

    ```python
    """OPT-01: `twiss` with `totalpath=true` counts L/β₀ twice in the path length of `alfap`, `etap` and `gammatr`

    With `totalpath=true`, `twiss` returns wrong momentum compaction αₚ, phase slip η and transition
    γ_tr (`alfap`, `etap`, `gammatr`). It takes the closed-orbit path length as β(L/β₀ − Δt), with L the
    ring length, β and β₀ the closed-orbit and reference velocities over c and Δt the change of `t` over
    a turn; this holds for the default relative time, but with `totalpath=true`, `t` already includes
    the flight time, and the path length comes out near 2L. For protons of 3 GeV total energy in a 72 m
    ring of six FODO cells with bends, αₚ is 0.1938 instead of 0.2898 from linear matrix optics, and
    γ_tr 2.272 instead of 1.858. The tunes and the default `totalpath=false` are correct.

    The script runs `twiss` with `totalpath=false` and `totalpath=true` on a ring of six FODO cells with
    sector bends (3 GeV protons) and compares `alfap`, `etap` and `gammatr` with linear matrix optics
    computed here: the periodic dispersion D from 3×3 drift, quadrupole and sector-bend matrices, and
    αₚ = (1/C) ∮ D/ρ ds. The default `totalpath=false` is the control case and must agree.
    """

    import math
    import sys

    import _madng
    import numpy as np

    # Cells, cell length, bend and quadrupole lengths [m], quadrupole k1 [m⁻²]; two bends per cell.
    NC, LC, LB, LQ, K1 = 6, 12.0, 3.0, 0.6, 0.35
    ANG = 2 * math.pi / (2 * NC)

    SCRIPT = r"""
    local sequence, beam, twiss in MAD
    local quadrupole, sbend in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local bm = beam { particle='proton', energy=3 }
    out('gamma0', bm.gamma)
    local NC, LC, LB, LQ, K1 = 6, 12, 3, 0.6, 0.35
    local ANG = 2*math.pi/(2*NC)
    local els = {}
    for i=0,NC-1 do
      local s0 = i*LC
      els[#els+1] = quadrupole ('qf'..i) { at=s0,          l=LQ, k1= K1 }
      els[#els+1] = sbend      ('b1'..i) { at=s0+1.5,      l=LB, angle=ANG }
      els[#els+1] = quadrupole ('qd'..i) { at=s0+LC/2,     l=LQ, k1=-K1 }
      els[#els+1] = sbend      ('b2'..i) { at=s0+LC/2+1.5, l=LB, angle=ANG }
    end
    local seq = sequence 'ring' { l=NC*LC, refer='entry', table.unpack(els) }
    for _,tp in ipairs{false, true} do
      local tw = twiss { sequence=seq, beam=bm, totalpath=tp }
      local k = 'tp'..tostring(tp)
      out(k..'_alfap', tw.alfap) out(k..'_etap', tw.etap) out(k..'_gammatr', tw.gammatr)
    end
    """


    def drift(ln: float) -> np.ndarray:
        return np.array([[1, ln, 0], [0, 1, 0], [0, 0, 1.0]])


    def quad(ln: float, k: float) -> np.ndarray:
        w = math.sqrt(abs(k))
        if k > 0:
            c, s = math.cos(w * ln), math.sin(w * ln)
            return np.array([[c, s / w, 0], [-w * s, c, 0], [0, 0, 1.0]])
        c, s = math.cosh(w * ln), math.sinh(w * ln)
        return np.array([[c, s / w, 0], [w * s, c, 0], [0, 0, 1.0]])


    def sbend(ln: float, ang: float) -> np.ndarray:
        rho, c, s = ln / ang, math.cos(ang), math.sin(ang)
        return np.array([[c, rho * s, rho * (1 - c)], [-s / rho, c, s], [0, 0, 1.0]])


    def momentum_compaction() -> float:
        """αₚ = (1/C) ∮ D/ρ ds from the periodic dispersion (x, x', δ) of one cell (all cells are equal)."""
        # (kind, length, k1 or bend angle) of one cell from its start, element entries as in SCRIPT.
        gap1, gap2 = 1.5 - LQ, LC / 2 - 1.5 - LB
        half = [("q", LQ, K1), ("d", gap1, 0.0), ("b", LB, ANG), ("d", gap2, 0.0)]
        cell = half + [("q", LQ, -K1), *half[1:]]
        build = {"q": quad, "b": sbend, "d": lambda ln, _: drift(ln)}
        mats = [build[kind](ln, p) for kind, ln, p in cell]
        m = np.eye(3)
        for mi in mats:
            m = mi @ m
        v = np.append(np.linalg.solve(np.eye(2) - m[:2, :2], m[:2, 2]), 1.0)  # periodic (D, D', 1)
        integral = 0.0
        for (kind, ln, th), mi in zip(cell, mats):
            if kind == "b":
                # D(s) = D₀ cos(s/ρ) + D₀' ρ sin(s/ρ) + ρ(1 − cos(s/ρ)); ∫ D/ρ ds over the bend angle θ.
                rho = ln / th
                integral += (
                    v[0] * math.sin(th) + v[1] * rho * (1 - math.cos(th)) + ln - rho * math.sin(th)
                )
            v = mi @ v
        return integral / LC


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        alfap = momentum_compaction()
        etap = alfap - 1 / o["gamma0"] ** 2  # αₚ = 1/γ₀² + η on the reference orbit
        gammatr = 1 / math.sqrt(alfap)
        print(f"gamma0 = {o['gamma0']:.17g}, ring length = {NC * LC:g} m")

        def cases(tp: str) -> list[tuple[str, float, float, str]]:
            return [
                (f"totalpath={tp}, alfap", o[f"tp{tp}_alfap"], alfap, "(1/C) ∮ D/ρ ds, matrix optics"),
                (f"totalpath={tp}, etap", o[f"tp{tp}_etap"], etap, "αₚ − 1/γ₀²"),
                (f"totalpath={tp}, gammatr", o[f"tp{tp}_gammatr"], gammatr, "αₚ^(−1/2)"),
            ]

        print("Control case:")
        if _madng.report(cases("false"), rtol=1e-9, atol=0):
            sys.exit("The control case disagrees with its expected value; the comparison is invalid.")
        print("Total path:")
        _madng.verdict(_madng.report(cases("true"), rtol=1e-9, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

