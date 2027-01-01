---
title: "OPT-02: twiss with costp=true drops per-object O1 and rfdf"
hide:
  - toc
---

# OPT-02 — `twiss` with `costp=true` drops per-object `O1` and `rfdf`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_twiss.mad#L548-L556`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L548-L556)<br>[`madl_track.mad#L756-L762`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L756-L762)<br>[`madl_cofind.mad#L153-L161`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_cofind.mad#L153-L161)<br>[`madl_twiss.mad#L755-L772`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L755-L772)<br>[`mad_cmd_twiss.rst#L108`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L108)<br>[`mad_cmd_twiss.rst#L296-L299`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L296-L299)<br>[`mad_cmd_twiss.rst#L313-L316`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L313-L316)<br>[`mad_cmd_cofind.rst#L254-L257`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_cofind.rst#L254-L257) |

With `costp=true`, `twiss` drops per-object `O1` translations and `rfdf` relative
RF-frequency shifts in its finite-difference orbit search. The search table omits both attributes,
so `cofind` finds the unshifted orbit while `twiss` still applies `O1` or `rfdf` afterward. On a
12 m cell (5 GeV protons) with per-object `O1` (`x` = 3×10⁻⁶ m, `py` = −2×10⁻⁶), one-turn Δx is
7.642×10⁻⁶ m instead of 3×10⁻⁶ m and start `x` is −3×10⁻⁶ m instead of 2.474×10⁻⁶ m from linear
closure. On a 120 m RF ring with `rfdf` = 2×10⁻⁵, start `x` is 2.073×10⁻¹⁵ m instead of
−6.615×10⁻⁴ m from `cofind`, leaving Δx = −8.147×10⁻⁶ m. Command-level `O1`, default damap `twiss`
and `cofind` are correct.

Run `python OPT-02.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-02.py"

    [Download OPT-02.py](OPT-02.py)

    ```python
    """OPT-02: `twiss` with `costp=true` drops per-object `O1` and `rfdf`

    With `costp=true`, `twiss` drops per-object `O1` translations and `rfdf` relative RF-frequency
    shifts in its finite-difference orbit search. The search table omits both attributes, so `cofind`
    finds the unshifted orbit while `twiss` still applies `O1` or `rfdf` afterward. On a 12 m cell
    (5 GeV protons) with per-object `O1` (`x` = 3×10⁻⁶ m, `py` = −2×10⁻⁶), one-turn Δx is
    7.642×10⁻⁶ m instead of 3×10⁻⁶ m and start `x` is −3×10⁻⁶ m instead of 2.474×10⁻⁶ m from linear
    closure. On a 120 m RF ring with `rfdf` = 2×10⁻⁵, start `x` is 2.073×10⁻¹⁵ m instead of
    −6.615×10⁻⁴ m from `cofind`, leaving Δx = −8.147×10⁻⁶ m. Command-level `O1`, default damap `twiss`
    and `cofind` are correct.

    The script runs `twiss` with `costp=false` and `costp=true` on a 12 m cell with per-object `O1`
    and on a 120 m RF ring with per-object `rfdf`, comparing starting coordinates and one-turn
    differences against linear matrix closure `(R − I)⁻¹ O1`, exact closure `X₁ − X₀ = O1`, and
    `cofind` directly. Default damap `twiss` and command-level `O1` with `costp=true` serve as
    controls and must agree.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    # 12 m cell parameters [m, m⁻², rad] and per-object O1 = {x, px, y, py}.
    LC, LQ, K1, LB, ANG = 12.0, 0.4, 0.5, 2.5, 0.05
    O1_VEC = np.array([3e-6, 0.0, 0.0, -2e-6])

    SCRIPT = r"""
    local sequence, beam, twiss, cofind in MAD
    local quadrupole, sbend, rfcavity in MAD.element
    local printf in MAD.utility
    local pi in math
    local function out (k, v) printf("%s = %.17g\n", k, v) end

    local bm = beam { particle='proton', energy=5 }

    -- Part 1: 12 m cell with per-object O1
    local cell = sequence 'cell' { l=12, refer='entry',
      quadrupole 'qf' { at=0, l=0.4, k1= 0.5  },
      sbend      'b1' { at=2, l=2.5, angle=0.05 },
      quadrupole 'qd' { at=6, l=0.4, k1=-0.5  },
      sbend      'b2' { at=8, l=2.5, angle=0.05 },
    }
    local O1 = { x=3e-6, px=0, y=0, py=-2e-6, t=0, pt=0 }
    local function dump_o1 (tag, tw)
      out(tag..'_x0',  tw.x[1])
      out(tag..'_py0', tw.py[1])
      out(tag..'_dx',  tw.x[#tw]  - tw.x[1])
      out(tag..'_dpy', tw.py[#tw] - tw.py[1])
    end
    dump_o1('o1_damap', twiss { sequence=cell, beam=bm, X0={{x=0, O1=O1}}, info=0 })
    dump_o1('o1_cmd',   twiss { sequence=cell, beam=bm, O1=O1, costp=true, info=0 })
    dump_o1('o1_costp', twiss { sequence=cell, beam=bm, X0={{x=0, O1=O1}}, costp=true, info=0 })

    -- Part 2: 120 m RF ring (10 cells) with per-object rfdf
    local els = {}
    for i=0,9 do
      els[#els+1] = quadrupole('qf'..i) { at=12*i,   l=0.4, k1= 0.5 }
      els[#els+1] = sbend     ('b1'..i) { at=12*i+2, l=2.5, angle=2*pi/20 }
      els[#els+1] = quadrupole('qd'..i) { at=12*i+6, l=0.4, k1=-0.5 }
      els[#els+1] = sbend     ('b2'..i) { at=12*i+8, l=2.5, angle=2*pi/20 }
    end
    els[#els+1] = rfcavity 'cav' { at=119, volt=2, harmon=20, lag=0.5 }
    local ring = sequence 'ring' { l=120, refer='entry', table.unpack(els) }
    local rfdf = 2e-5
    for _, c in ipairs{false, true} do
      local tw = twiss { sequence=ring, beam=bm, X0={{x=0, rfdf=rfdf}}, costp=c or nil, info=0 }
      local tag = c and 'rf_costp' or 'rf_damap'
      out(tag..'_x0',  tw.x[1])
      out(tag..'_pt0', tw.pt[1])
      out(tag..'_dx',  tw.x[#tw]  - tw.x[1])
      out(tag..'_dpt', tw.pt[#tw] - tw.pt[1])
    end
    local _, mf = cofind { sequence=ring, beam=bm, X0={{x=0, rfdf=rfdf}}, mapdef=false, info=0 }
    out('rf_cofind_x0',  mf[1].x)
    out('rf_cofind_pt0', mf[1].pt)
    """


    def drift4(ln: float) -> np.ndarray:
        m = np.eye(4)
        m[0, 1] = m[2, 3] = ln
        return m


    def quad4(ln: float, k: float) -> np.ndarray:
        m = np.eye(4)
        w = math.sqrt(abs(k))
        for i, ki in ((0, k), (2, -k)):
            c, s = (math.cos, math.sin) if ki > 0 else (math.cosh, math.sinh)
            m[i : i + 2, i : i + 2] = [
                [c(w * ln), s(w * ln) / w],
                [-math.copysign(1, ki) * w * s(w * ln), c(w * ln)],
            ]
        return m


    def sbend4(ln: float, ang: float) -> np.ndarray:
        m = drift4(ln)
        rho, c, s = ln / ang, math.cos(ang), math.sin(ang)
        m[0:2, 0:2] = [[c, rho * s], [-s / rho, c]]
        return m


    def linear_o1_start() -> np.ndarray:
        """Solve (R − I) z0 = O1 for the 4×4 linear transfer matrix R of the 12 m cell."""
        pieces = [
            quad4(LQ, K1),
            drift4(2.0 - LQ),
            sbend4(LB, ANG),
            drift4(6.0 - 2.0 - LB),
            quad4(LQ, -K1),
            drift4(8.0 - 6.0 - LQ),
            sbend4(LB, ANG),
            drift4(LC - 8.0 - LB),
        ]
        r = np.eye(4)
        for mi in pieces:
            r = mi @ r
        return np.linalg.solve(r - np.eye(4), O1_VEC)


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        z0_lin = linear_o1_start()

        print("Control cases:")
        o1_ctrl = [
            ("O1 damap, x0", o["o1_damap_x0"], float(z0_lin[0]), "(R − I)⁻¹ O1 linear closure"),
            ("O1 damap, py0", o["o1_damap_py0"], float(z0_lin[3]), "(R − I)⁻¹ O1 linear closure"),
            ("O1 damap, Δx", o["o1_damap_dx"], float(O1_VEC[0]), "exact closure O1.x"),
            ("O1 damap, Δpy", o["o1_damap_dpy"], float(O1_VEC[3]), "exact closure O1.py"),
            ("O1 command+costp, x0", o["o1_cmd_x0"], float(z0_lin[0]), "(R − I)⁻¹ O1 linear closure"),
            ("O1 command+costp, Δx", o["o1_cmd_dx"], float(O1_VEC[0]), "exact closure O1.x"),
            ("O1 command+costp, Δpy", o["o1_cmd_dpy"], float(O1_VEC[3]), "exact closure O1.py"),
        ]
        rf_ctrl = [
            ("rfdf damap, x0", o["rf_damap_x0"], o["rf_cofind_x0"], "cofind(mapdef=false)"),
            ("rfdf damap, pt0", o["rf_damap_pt0"], o["rf_cofind_pt0"], "cofind(mapdef=false)"),
            ("rfdf damap, Δx", o["rf_damap_dx"], 0.0, "closed orbit"),
            ("rfdf damap, Δpt", o["rf_damap_dpt"], 0.0, "closed orbit"),
        ]
        # Nonlinear bend terms separate linear z0 from exact z0 by ~1.5e-6 relative.
        bad_o1_ctrl = _madng.report(o1_ctrl, rtol=1e-5, atol=1e-12)
        bad_rf_ctrl = _madng.report(rf_ctrl, rtol=1e-9, atol=1e-12)
        if bad_o1_ctrl or bad_rf_ctrl:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print("Per-object O1 and rfdf with costp=true:")
        defect_cases = [
            ("O1 costp=true, x0", o["o1_costp_x0"], float(z0_lin[0]), "(R − I)⁻¹ O1 linear closure"),
            ("O1 costp=true, py0", o["o1_costp_py0"], float(z0_lin[3]), "(R − I)⁻¹ O1 linear closure"),
            ("O1 costp=true, Δx", o["o1_costp_dx"], float(O1_VEC[0]), "exact closure O1.x"),
            ("O1 costp=true, Δpy", o["o1_costp_dpy"], float(O1_VEC[3]), "exact closure O1.py"),
            ("rfdf costp=true, x0", o["rf_costp_x0"], o["rf_cofind_x0"], "cofind(mapdef=false)"),
            ("rfdf costp=true, pt0", o["rf_costp_pt0"], o["rf_cofind_pt0"], "cofind(mapdef=false)"),
            ("rfdf costp=true, Δx", o["rf_costp_dx"], 0.0, "closed orbit"),
            ("rfdf costp=true, Δpt", o["rf_costp_dpt"], 0.0, "closed orbit"),
        ]
        _madng.verdict(_madng.report(defect_cases, rtol=1e-5, atol=1e-12))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">per-object O1</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">per-object O1 and rfdf</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">per-object rfdf</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

