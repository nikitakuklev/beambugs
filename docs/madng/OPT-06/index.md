---
title: "OPT-06: twiss{radint=true} integrates the full parent bend, ignoring thick sub-element shielding"
hide:
  - toc
---

# OPT-06 — `twiss{radint=true}` integrates the full parent bend, ignoring thick sub-element shielding

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_gphys.mad#L2794-L2831`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2794-L2831)<br>[`madl_twiss.mad#L475-L501`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L475-L501)<br>[`madl_etrck.mad#L1079-L1095`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1079-L1095)<br>[`mad_gen_elements.rst#L885`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L885)<br>[`mad_cmd_twiss.rst#L139`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L139) |

When a bend contains a thick sub-element, `twiss` with `radint=true` integrates the
parent bend over its full length instead of excluding the shielded span. The manual states that a
thick sub-element shields its parent's field along its length, and `survey` follows this rule. For 3
GeV positrons in a 2 m bend of curvature 0.1 m⁻¹ whose central metre is a drift, the synchrotron
radiation integrals `synch_2` and `synch_3` are 0.02 m⁻¹ and 0.002 m⁻² instead of 0.01 m⁻¹ and 0.001
m⁻², from the curvature and active bending length. Radiated energy, proportional to `synch_2`, comes
out twice too large for this bend. Writing the same field as three separate elements gives the
correct integrals.

Run `python OPT-06.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-06.py"

    [Download OPT-06.py](OPT-06.py)

    ```python
    """OPT-06: `twiss{radint=true}` integrates the full parent bend, ignoring thick sub-element shielding

    When a bend contains a thick sub-element, `twiss` with `radint=true` integrates the parent bend over
    its full length instead of excluding the shielded span. The manual states that a thick sub-element
    shields its parent's field along its length, and `survey` follows this rule. For 3 GeV positrons in
    a 2 m bend of curvature 0.1 m⁻¹ whose central metre is a drift, the synchrotron radiation integrals
    `synch_2` and `synch_3` are 0.02 m⁻¹ and 0.002 m⁻² instead of 0.01 m⁻¹ and 0.001 m⁻², from the
    curvature and active bending length. Radiated energy, proportional to `synch_2`, comes out twice too
    large for this bend. Writing the same field as three separate elements gives the correct integrals.

    The script runs `twiss{radint=true}` for 3 GeV positrons on a 4 m line whose 2 m sector bend holds a
    1 m drift sub-element. The expected integrals come from Gauss quadrature of matrix optics over the
    two bending pieces. The controls are the same field written as three separate elements, the bend
    without sub-element, and the survey angle of the line, which follows the real field.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    # Bend at 1 m: length [m], angle [rad] over the full length; drift sub-element over [0.5, 1.5] m.
    LB, ANGLE, L1, LSUB = 2.0, 0.2, 0.5, 1.0
    START = {"beta11": 5.0, "alfa11": -0.5, "dx": 0.2, "dpx": 0.05}  # dx, dpx per pt

    SCRIPT = r"""
    local sequence, beam, beta0, twiss, survey in MAD
    local drift, sbend in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='positron', energy=3 }
    printf("beta0 = %.17g\n", bm.beta)
    local function run (key, elements)
      local seq = sequence { l=4, refer='entry', beam=bm, elements }
      local X0 = beta0 { beta11=5, alfa11=-.5, beta22=7, dx=.2, dpx=.05 }
      local tw = twiss { sequence=seq, X0=X0, radint=true, info=0 }
      for _,i in ipairs{1,2,3,5} do printf("%s_I%d = %.17g\n", key, i, tw['synch_'..i]) end
      local _, sv = survey { sequence=seq }
      printf("%s_theta = %.17g\n", key, sv.A[1])
    end
    run('plain' , { sbend 'b'  { at=1  , l=2 , angle=.2 } })
    run('split' , { sbend 'b1' { at=1  , l=.5, angle=.05 }, drift 'd' { at=1.5, l=1 },
                    sbend 'b2' { at=2.5, l=.5, angle=.05 } })
    run('nested', { sbend 'b'  { at=1  , l=2 , angle=.2, drift 'd' { sat=.25, l=1 } } })
    """


    def sector(h: float, length: float) -> np.ndarray:
        """(x, x', δ) matrix of a sector bend of curvature h, or of a drift for h = 0."""
        if h == 0:
            return np.array([[1, length, 0], [0, 1, 0], [0, 0, 1]])
        c, s = math.cos(h * length), math.sin(h * length)
        return np.array([[c, s / h, (1 - c) / h], [-h * s, c, s], [0, 0, 1]])


    def integrals(pieces: list[tuple[float, float]], beta0: float) -> dict[str, float]:
        """I1 = ∮hD ds, I2 = ∮h² ds, I3 = ∮|h|³ ds, I5 = ∮|h|³(γD² + 2αDD' + βD'²) ds, D per δ."""
        b, a = START["beta11"], START["alfa11"]
        sigma = np.array([[b, -a], [-a, (1 + a * a) / b]])
        disp = np.array([START["dx"] * beta0, START["dpx"] * beta0, 1.0])  # d/dδ = β₀ d/dpt at pt = 0
        out = dict.fromkeys(("I1", "I2", "I3", "I5"), 0.0)
        nodes, weights = np.polynomial.legendre.leggauss(16)
        for h, length in pieces:
            for x, w in zip(nodes, weights, strict=True):
                m, ds = sector(h, length * (x + 1) / 2), w * length / 2
                sg, (d, dp, _) = m[:2, :2] @ sigma @ m[:2, :2].T, m @ disp
                curly_h = sg[1, 1] * d * d - 2 * sg[0, 1] * d * dp + sg[0, 0] * dp * dp
                out["I1"] += h * d * ds
                out["I2"] += h * h * ds
                out["I3"] += abs(h) ** 3 * ds
                out["I5"] += abs(h) ** 3 * curly_h * ds
            m = sector(h, length)
            sigma, disp = m[:2, :2] @ sigma @ m[:2, :2].T, m @ disp
        return out


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        h = ANGLE / LB
        full = integrals([(0, 1), (h, LB)], o["beta0"])
        real = integrals([(0, 1), (h, L1), (0, LSUB), (h, LB - L1 - LSUB)], o["beta0"])
        quad, active = "quadrature of matrix optics", "h × bending length, survey sign"
        print("Control cases:")
        controls = [(f"plain bend, {k}", o[f"plain_{k}"], v, quad) for k, v in full.items()]
        controls += [(f"three elements, {k}", o[f"split_{k}"], v, quad) for k, v in real.items()]
        controls.append(("bend with drift, survey angle", o["nested_theta"], -h * (LB - LSUB), active))
        if _madng.report(controls, rtol=1e-10, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Drift as a sub-element of the bend:")
        cases = [(f"bend with drift, {k}", o[f"nested_{k}"], v, quad) for k, v in real.items()]
        _madng.verdict(_madng.report(cases, rtol=1e-10, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">I2 and I3 of a bend with a drift sub-element</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">I1 to I5 of a bend with a drift sub-element; bend and thin quadrupole inside a bend, bend inside a drift</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

