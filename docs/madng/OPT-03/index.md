---
title: "OPT-03: Mixed-beam twiss uses the command beam in dpder and radiation integrals"
hide:
  - toc
---

# OPT-03 — Mixed-beam `twiss` uses the command beam in `dpder` and radiation integrals

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`madl_gphys.mad#L1394-L1413`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1394-L1413)<br>[`madl_gphys.mad#L1439-L1447`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1439-L1447)<br>[`madl_track.mad#L247-L257`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L247-L257)<br>[`madl_gphys.mad#L1473-L1508`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1473-L1508)<br>[`madl_gphys.mad#L2794-L2833`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2794-L2833)<br>[`madl_gphys.mad#L2959-L2966`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2959-L2966)<br>[`madl_twiss.mad#L494-L500`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L494-L500)<br>[`madl_twiss.mad#L143`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L143)<br>[`madl_twiss.mad#L313`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L313)<br>[`madl_twiss.mad#L433`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L433)<br>[`madl_twiss.mad#L805`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L805)<br>[`madl_track.mad#L721`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L721)<br>[`mad_cmd_twiss.rst#L108`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L108)<br>[`mad_cmd_twiss.rst#L158-L161`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L158-L161)<br>[`mad_mod_gphys.rst#L165-L167`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L165-L167)<br>[`mad_phy_differences.rst#L111-L112`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_differences.rst#L111-L112)<br>[`mad_cmd_twiss.rst#L403-L408`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L403-L408) |

When an `X0` object in `twiss` carries its own `beam`, `dpder=true` and `radint=true`
use the command beam's velocity β₀ instead of the object's β. `tw2dp` converts every row and
chromaticity to relative momentum deviation δ with β₀, and `syn2bet` scales incoming bend
dispersion with the same command beam. In a 60 m ring with 15 GeV command protons (β₀ = 0.9980) and
1.5 GeV object protons (β = 0.7802), the object's `dq1` is −1.971 instead of −1.541 from
off-momentum tracking (ratio β₀/β = 1.279), `synch_1` is 19.02 m instead of 15.22 m from matrix
optics, and `synch_5` is 0.3762 m⁻¹ instead of 0.2456 m⁻¹. Default per-`pt` outputs, tunes,
`alfap`, `synch_2` and `synch_3` are correct.

Run `python OPT-03.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-03.py"

    [Download OPT-03.py](OPT-03.py)

    ```python
    """OPT-03: Mixed-beam `twiss` uses the command beam in `dpder` and radiation integrals

    When an `X0` object in `twiss` carries its own `beam`, `dpder=true` and `radint=true` use the
    command beam's velocity β₀ instead of the object's β. `tw2dp` converts every row and chromaticity
    to relative momentum deviation δ with β₀, and `syn2bet` scales incoming bend dispersion with the
    same command beam. In a 60 m ring with 15 GeV command protons (β₀ = 0.9980) and 1.5 GeV object
    protons (β = 0.7802), the object's `dq1` is −1.971 instead of −1.541 from off-momentum tracking
    (ratio β₀/β = 1.279), `synch_1` is 19.02 m instead of 15.22 m from matrix optics, and `synch_5` is
    0.3762 m⁻¹ instead of 0.2456 m⁻¹. Default per-`pt` outputs, tunes, `alfap`, `synch_2` and
    `synch_3` are correct.

    The script runs `twiss` with `dpder=true` and `radint=true` on a six-cell 60 m ring containing
    command-beam (15 GeV) and per-object (1.5 GeV) protons, comparing chromaticities, dispersion at
    `qd0`, and radiation integrals I₁, I₄ and I₅ against linear matrix optics and central
    finite-difference tunes tracked at δ = ±10⁻⁵. A single-beam run at 1.5 GeV, the command-beam
    object in the mixed run, and `alfap`, `synch_2` and `synch_3` serve as controls and must agree.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    # 6 cells of 10 m: thin quads k1l = ±0.3 m⁻¹, two 3 m sector bends of 2π/12 rad.
    NC, KQ, LB, ANG = 6, 0.3, 3.0, 2 * math.pi / 12
    H = ANG / LB
    FD_STEP = 1e-5

    SCRIPT = r"""
    local sequence, beam, twiss, cofind, track, damap in MAD
    local multipole, sbend in MAD.element
    local dp2pt in MAD.gphys
    local printf in MAD.utility
    local pi in math
    local function out (k, v) printf("%s = %.17g\n", k, v) end

    local els = {}
    for i=0,5 do
      els[#els+1] = multipole('qf'..i) { at=10*i,   knl={0,  0.3} }
      els[#els+1] = sbend    ('ba'..i) { at=10*i+1, l=3, angle=2*pi/12 }
      els[#els+1] = multipole('qd'..i) { at=10*i+5, knl={0, -0.3} }
      els[#els+1] = sbend    ('bb'..i) { at=10*i+6, l=3, angle=2*pi/12 }
    end
    local seq = sequence 'ring' { l=60, refer='entry', table.unpack(els) }
    local A = beam { particle='proton', energy=15  }
    local B = beam { particle='proton', energy=1.5 }
    out('betaA', A.beta)
    out('betaB', B.beta)

    local function dump (tag, tw, id)
      for _, k in ipairs{'dq1', 'dq2', 'synch_1', 'synch_2', 'synch_3', 'synch_4', 'synch_5', 'alfap'} do
        local v = tw[k]
        if type(v) == 'table' then v = v[id] end
        out(tag..'_'..k, v)
      end
      local names = tw:getcol'name'
      for i=1,#tw do
        if names[i] == 'qd0' and tw.id[i] == id then out(tag..'_dx_qd0', tw.dx[i]) ; break end
      end
    end

    dump('singleB', twiss { sequence=seq, beam=B, mapdef=2, radint=true, dpder=true, info=0 }, 1)
    local tw = twiss { sequence=seq, beam=A, X0={{x=0}, {x=0, beam=B}}, mapdef=2, radint=true, dpder=true, info=0 }
    dump('mixedA', tw, 1)
    dump('mixedB', tw, 2)

    -- Independent off-momentum one-turn matrices at delta = +-1e-5 for beam B (no twiss)
    local h = 1e-5
    for _, s in ipairs{1, -1} do
      local pt = dp2pt(s*h, B.beta)
      local _, co = cofind { sequence=seq, beam=B, X0={pt=pt}, info=0 }
      local d = damap { nv=6, mo=1 } ; d:setvar(co[1]:get0())
      local _, tr = track { sequence=seq, beam=B, X0=d, save=false, info=0 }
      local M = tr[1]:get1()
      local p = s > 0 and 'p' or 'm'
      out('fd_'..p..'_tr1', M:get(1,1) + M:get(2,2))
      out('fd_'..p..'_m12', M:get(1,2))
      out('fd_'..p..'_tr2', M:get(3,3) + M:get(4,4))
      out('fd_'..p..'_m34', M:get(3,4))
    end
    """


    def drift(ln: float) -> np.ndarray:
        return np.array([[1.0, ln, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])


    def thin_quad(k1l: float) -> np.ndarray:
        return np.array([[1.0, 0.0, 0.0], [-k1l, 1.0, 0.0], [0.0, 0.0, 1.0]])


    def sbend(ln: float) -> np.ndarray:
        c, s = math.cos(H * ln), math.sin(H * ln)
        return np.array([[c, s / H, (1.0 - c) / H], [-H * s, c, s], [0.0, 0.0, 1.0]])


    def matrix_optics() -> dict[str, float]:
        """Periodic D(δ) at qd0 and synchrotron integrals I1, I4, I5 from 3×3 matrix optics."""
        cell = [
            ("q", thin_quad(KQ)),
            ("d", drift(1.0)),
            ("b", sbend(LB)),
            ("d", drift(1.0)),
            ("qd", thin_quad(-KQ)),
            ("d", drift(1.0)),
            ("b", sbend(LB)),
            ("d", drift(1.0)),
        ]
        m_cell = np.eye(3)
        for _, mat in cell:
            m_cell = mat @ m_cell
        m2 = m_cell[:2, :2]
        d0 = np.linalg.solve(np.eye(2) - m2, m_cell[:2, 2])
        c = 0.5 * (m2[0, 0] + m2[1, 1])
        s = math.copysign(math.sqrt(1.0 - c * c), m2[0, 1])
        bx = m2[0, 1] / s
        ax = (m2[0, 0] - m2[1, 1]) / (2.0 * s)

        d = np.array([d0[0], d0[1], 1.0])
        tw = np.array([[bx, -ax], [-ax, (1.0 + ax * ax) / bx]])
        dx_qd0 = 0.0
        i1 = i4 = i5 = 0.0
        n_steps = 2000
        ds = LB / n_steps
        for kind, mat in cell:
            if kind == "b":
                # Exact analytic I1 over a homogeneous sector bend; Simpson's rule for I5 = ∫ |h|³ H ds.
                i1_b = d[0] * math.sin(ANG) + d[1] * (1.0 - math.cos(ANG)) / H + LB - math.sin(ANG) / H
                i1 += i1_b
                i4 += H * H * i1_b
                vals = []
                for j in range(n_steps + 1):
                    ms = sbend(j * ds)
                    dj = ms @ d
                    tj = ms[:2, :2] @ tw @ ms[:2, :2].T
                    be, al, ga = tj[0, 0], -tj[0, 1], tj[1, 1]
                    vals.append(
                        abs(H) ** 3 * (ga * dj[0] ** 2 + 2 * al * dj[0] * dj[1] + be * dj[1] ** 2)
                    )
                i5 += (
                    ds / 3.0 * (vals[0] + vals[-1] + 4.0 * sum(vals[1:-1:2]) + 2.0 * sum(vals[2:-1:2]))
                )
            d = mat @ d
            tw = mat[:2, :2] @ tw @ mat[:2, :2].T
            if kind == "qd":
                dx_qd0 = float(d[0])
        return {
            "dx_qd0": dx_qd0,
            "synch_1": NC * i1,
            "synch_2": 2 * NC * H * H * LB,
            "synch_3": 2 * NC * abs(H) ** 3 * LB,
            "synch_4": NC * i4,
            "synch_5": NC * i5,
            "alfap": NC * i1 / (10.0 * NC),
        }


    def frac_tune(trace: float, m12: float) -> float:
        c = 0.5 * trace
        return math.atan2(math.copysign(math.sqrt(1.0 - c * c), m12), c) / (2.0 * math.pi) % 1.0


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        opt = matrix_optics()
        dq1_fd = (frac_tune(o["fd_p_tr1"], o["fd_p_m12"]) - frac_tune(o["fd_m_tr1"], o["fd_m_m12"])) / (
            2.0 * FD_STEP
        )
        dq2_fd = (frac_tune(o["fd_p_tr2"], o["fd_p_m34"]) - frac_tune(o["fd_m_tr2"], o["fd_m_m34"])) / (
            2.0 * FD_STEP
        )
        print(f"beta0 (15 GeV) = {o['betaA']:.17g}, beta (1.5 GeV) = {o['betaB']:.17g}")

        def cases(tag: str) -> list[tuple[str, float, float, str]]:
            return [
                (f"{tag}, dq1", o[f"{tag}_dq1"], dq1_fd, "off-momentum tracking dQ1/dδ"),
                (f"{tag}, dq2", o[f"{tag}_dq2"], dq2_fd, "off-momentum tracking dQ2/dδ"),
                (f"{tag}, dx(qd0)", o[f"{tag}_dx_qd0"], opt["dx_qd0"], "matrix optics D(δ)"),
                (f"{tag}, synch_1", o[f"{tag}_synch_1"], opt["synch_1"], "matrix optics I1"),
                (f"{tag}, synch_4", o[f"{tag}_synch_4"], opt["synch_4"], "matrix optics I4"),
                (f"{tag}, synch_5", o[f"{tag}_synch_5"], opt["synch_5"], "matrix optics I5"),
            ]

        print("Control cases:")
        unaffected = [
            ("mixedB, alfap", o["mixedB_alfap"], opt["alfap"], "matrix optics I1/C"),
            ("mixedB, synch_2", o["mixedB_synch_2"], opt["synch_2"], "matrix optics I2"),
            ("mixedB, synch_3", o["mixedB_synch_3"], opt["synch_3"], "matrix optics I3"),
        ]
        bad_ctrl = (
            _madng.report(cases("singleB"), rtol=1e-7, atol=0)
            or _madng.report(cases("mixedA"), rtol=1e-7, atol=0)
            or _madng.report(unaffected, rtol=1e-7, atol=0)
        )
        if bad_ctrl:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print("Mixed-beam object B (1.5 GeV under 15 GeV command beam):")
        _madng.verdict(_madng.report(cases("mixedB"), rtol=1e-7, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

