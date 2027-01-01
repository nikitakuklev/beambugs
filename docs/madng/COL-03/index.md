---
title: "COL-03: aper_n1 drops a partially unlimited aperture"
hide:
  - toc
---

# COL-03 — `aper_n1` drops a partially unlimited aperture

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [apextent and apernozero, src/madl_aper.mad:258–273](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper.mad#L258-L273)<br>[M.apercheck, src/madl_aper.mad:275–282](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper.mad#L275-L282)<br>[pipe, src/madl_aper_n1.mad:96–136](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper_n1.mad#L96-L136)<br>[slice loop of aper_n1, src/madl_aper_n1.mad:367–375](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper_n1.mad#L367-L375)<br>[aperture parameters, refman/source/mad_gen_elements.rst:949](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L949)<br>[aper_n1 table, refman/source/mad_cmd_apern1.rst:82](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_apern1.rst#L82)<br>[aper_n1 pipe kinds, refman/source/mad_cmd_apern1.rst:93](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_apern1.rst#L93)<br>[aper_n1 introduction, refman/source/mad_cmd_apern1.rst:5](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_apern1.rst#L5) |

`aper_n1` gives the aperture margin n₁, the largest primary halo in units of the rms beam size that fits in the aperture of each element slice. It silently skips a rectangle, ellipse, rectcircle, rectellipse, racetrack or octagon with a zero or missing extent, which `track` treats as unlimited in that direction. In a 450 GeV proton FODO cell, a one-sided horizontal jaw `{kind='rectangle', 2e-3, 0}` stops particles at |x| = 2 mm in `track`, yet `aper_n1` writes no row for it and names a quadrupole as the bottleneck with n₁ = 45.76. The jaw's margin, from its half-gap a = 2 mm, the horizontal beam size σₓ = 0.2224 mm and the default halo polygon, is 6a/(7.3σₓ) = 7.391.

Run `python COL-03.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-03.py"

    [Download COL-03.py](COL-03.py)

    ```python
    """COL-03: `aper_n1` drops a partially unlimited aperture

    `aper_n1` gives the aperture margin n₁, the largest primary halo in units of the rms beam size that
    fits in the aperture of each element slice. It silently skips a rectangle, ellipse, rectcircle,
    rectellipse, racetrack or octagon with a zero or missing extent, which `track` treats as unlimited
    in that direction. In a 450 GeV proton FODO cell, a one-sided horizontal jaw `{kind='rectangle',
    2e-3, 0}` stops particles at |x| = 2 mm in `track`, yet `aper_n1` writes no row for it and names a
    quadrupole as the bottleneck with n₁ = 45.76. The jaw's margin, from its half-gap a = 2 mm, the
    horizontal beam size σₓ = 0.2224 mm and the default halo polygon, is 6a/(7.3σₓ) = 7.391.

    The script runs `aper_n1` without tolerances on a FODO cell whose quadrupoles have 20 mm circular
    apertures and whose marker `jaw` has the aperture `{kind='rectangle', 2e-3, 0}`, and reads the rows
    of the jaw and the minimum n₁. The expected margin is that of a vertical slab |x| ≤ a, from the beam
    size computed with thick-lens matrices and the 7.3σ horizontal cut of the halo polygon. The controls
    are `track` through the jaw, which stops |x| > 2 mm and nothing in y, and `aper_n1` with a 10 m half
    height in place of the zero, which reproduces the expected margin.
    """

    from __future__ import annotations

    import math

    import _madng

    M_P = 0.93827208816  # proton mass [GeV], CODATA 2018 as in MAD-NG
    ENERGY, EXN = 450.0, 3.75e-6  # total energy [GeV], normalised emittance [m]
    K1, LQ, LCELL, S_JAW, HALF_GAP = 0.3, 1.0, 10.0, 7.5, 2e-3  # qf at s = 0, qd at s = 5
    HALO_PRIMARY, HALO_CUT = 6.0, 7.3  # default halo {6, 8.4, 7.3, 7.3}: primary, h cut [σ]

    SCRIPT = f"""
    local sequence, beam, track, aper_n1 in MAD
    local quadrupole, marker in MAD.element
    local printf in MAD.utility
    local bm = beam {{particle='proton', energy={ENERGY!r}, exn={EXN!r}, eyn={EXN!r}}}
    local function n1 (key, ap)
      local seq = sequence {{l={LCELL!r}, refer='entry',
        quadrupole 'qf' {{at=0, l={LQ!r}, k1={K1!r}, aperture={{kind='circle', 0.02}}}},
        quadrupole 'qd' {{at=5, l={LQ!r}, k1={-K1!r}, aperture={{kind='circle', 0.02}}}},
        marker 'jaw' {{at={S_JAW!r}, aperture=ap}}}}
      local t = aper_n1 {{sequence=seq, beam=bm, cor=0, bbeat=1, dp=0, dparx=0, dpary=0}}
      local rows, n1jaw, name = 0, -1, t:getcol'name' -- t.name is the name of the table
      for i=1,#t do if name[i] == 'jaw' then rows, n1jaw = rows+1, t.n1[i] end end
      printf("%s_rows = %d\\n%s_n1 = %.17g\\n%s_n1min = %.17g\\n%s_min_at_jaw = %d\\n",
             key, rows, key, n1jaw, key, t.n1min, key, t.n1name == 'jaw' and 1 or 0)
    end
    n1('zero', {{kind='rectangle', {HALF_GAP!r}, 0}})
    n1('finite', {{kind='rectangle', {HALF_GAP!r}, 10}})
    local _, m = track {{sequence=sequence {{l=1, marker 'jaw' {{at=0.5,
                          aperture={{kind='rectangle', {HALF_GAP!r}, 0}}}}}},
                        beam=bm, X0={{ {{x=1.99e-3}}, {{x=2.01e-3}}, {{y=0.5}} }}, save=false}}
    for i=1,m.tpar do printf("lost_%d = %d\\n", m[i].id, m[i].status == 'lost' and 1 or 0) end
    """


    def matmul(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
        return [[sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


    def quad(k: float, length: float) -> list[list[float]]:
        """Linear map of (x, px) through a thick quadrupole of normalised gradient k (> 0 focusing)."""
        w = math.sqrt(abs(k))
        if k > 0:
            c, s = math.cos(w * length), math.sin(w * length)
            return [[c, s / w], [-w * s, c]]
        c, s = math.cosh(w * length), math.sinh(w * length)
        return [[c, s / w], [w * s, c]]


    def drift(length: float) -> list[list[float]]:
        return [[1.0, length], [0.0, 1.0]]


    def beta_x_at_jaw() -> float:
        """Periodic horizontal beta function at the jaw: one-turn matrix M from s = S_JAW, β = M12/sin μ."""
        one_turn = [[1.0, 0.0], [0.0, 1.0]]
        for m in (
            drift(LCELL - S_JAW),
            quad(K1, LQ),
            drift(5 - LQ),
            quad(-K1, LQ),
            drift(S_JAW - 5 - LQ),
        ):
            one_turn = matmul(m, one_turn)
        cos_mu = (one_turn[0][0] + one_turn[1][1]) / 2
        sin_mu = math.copysign(math.sqrt(1 - cos_mu**2), one_turn[0][1])
        return one_turn[0][1] / sin_mu


    def main() -> None:
        print(_madng.mad_version())
        emittance = EXN * M_P / math.sqrt(ENERGY**2 - M_P**2)  # geometric emittance exn/(βγ)
        sigma_x = math.sqrt(emittance * beta_x_at_jaw())
        # Without tolerances the halo polygon, scaled by t σ, reaches |x| = HALO_CUT t σx at its widest
        # apexes, so it first touches the slab |x| <= a at t = a/(HALO_CUT σx); n1 = HALO_PRIMARY t.
        n1_jaw = HALO_PRIMARY * HALF_GAP / (HALO_CUT * sigma_x)
        print(f"Horizontal beam size at the jaw σx = {sigma_x:.6g} m")
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        slab = "6a/(7.3 σx), slab |x| ≤ a"
        print("Controls:")
        control_off = _madng.report(
            [
                ("track, x = 1.99 mm lost (1) or kept (0)", got["lost_1"], 0, "|x| < a"),
                ("track, x = 2.01 mm lost (1) or kept (0)", got["lost_2"], 1, "|x| > a"),
                ("track, y = 0.5 m lost (1) or kept (0)", got["lost_3"], 0, "y unlimited"),
                ("aper_n1, jaw {2e-3, 10}: rows of the jaw", got["finite_rows"], 1, "one slice"),
                ("aper_n1, jaw {2e-3, 10}: n1 of the jaw", got["finite_n1"], n1_jaw, slab),
            ],
            rtol=1e-12,
            atol=0,
        )
        print("Jaw {2e-3, 0}:")
        defect_off = _madng.report(
            [
                ("aper_n1, jaw {2e-3, 0}: rows of the jaw", got["zero_rows"], 1, "one slice"),
                ("aper_n1, jaw {2e-3, 0}: minimum n1 of the cell", got["zero_n1min"], n1_jaw, slab),
                ("aper_n1, jaw {2e-3, 0}: minimum at jaw", got["zero_min_at_jaw"], 1, "smallest n1"),
            ],
            rtol=1e-12,
            atol=0,
        )
        _madng.verdict(defect_off and not control_off)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

