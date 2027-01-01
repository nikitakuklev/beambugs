---
title: "COL-02: sigtol linearisation depends on the damap order"
hide:
  - toc
---

# COL-02 — `sigtol` linearisation depends on the damap order

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [on-centre shortcut in M.ExEy_GxGy_gauss, src/madl_bbeam.mad:262–270](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_bbeam.mad#L262-L270)<br>[sigtol classification, src/madl_bbeam.mad:272–283](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_bbeam.mad#L272-L283)<br>[twiss default mapdef=2, src/madl_twiss.mad:1261](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L1261)<br>[sigtol, refman/source/mad_gen_elements.rst:626–627](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L626-L627)<br>[beam-beam maps, refman/source/mad_phy_dynmap.rst:101](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L101)<br>[testBeamBeamRelativeSizeTolerance, tests/utests/track.mad:5780–5796](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/tests/utests/track.mad#L5780-L5796)<br>[testBeamBeamAttr, tests/utests/trackcross.mad:2154–2191](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/tests/utests/trackcross.mad#L2154-L2191) |

Particles and damaps of order three or more see an opposing bunch of rms widths σₓ, σᵧ as round, of width (σₓ + σᵧ)/2, when |σₓ − σᵧ|/max(σₓ, σᵧ) is below the `sigtol` tolerance of a `beambeam` element. Damaps of order one or two on the bunch centre, as in default `twiss`, receive the elliptic linear kick instead, so the linear optics depend on the map order. For 45.6 GeV positrons against 10¹¹ electrons with σₓ = 1.100 mm, σᵧ = 1.000 mm and `sigtol` = 0.1, default `twiss` gives beam-beam tune shifts 4.507 % smaller horizontally and 4.953 % larger vertically than map order three. With the default `sigtol` of 10⁻¹² the difference is below 10⁻¹².

Run `python COL-02.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-02.py"

    [Download COL-02.py](COL-02.py)

    ```python
    """COL-02: `sigtol` linearisation depends on the damap order

    Particles and damaps of order three or more see an opposing bunch of rms widths σₓ, σᵧ as round, of
    width (σₓ + σᵧ)/2, when |σₓ − σᵧ|/max(σₓ, σᵧ) is below the `sigtol` tolerance of a `beambeam`
    element. Damaps of order one or two on the bunch centre, as in default `twiss`, receive the elliptic
    linear kick instead, so the linear optics depend on the map order. For 45.6 GeV positrons against
    10¹¹ electrons with σₓ = 1.100 mm, σᵧ = 1.000 mm and `sigtol` = 0.1, default `twiss` gives beam-beam
    tune shifts 4.507 % smaller horizontally and 4.953 % larger vertically than map order three. With
    the default `sigtol` of 10⁻¹² the difference is below 10⁻¹².

    The script tracks damaps of orders 1 to 3 through one `beambeam` element whose bunch `sigtol` = 0.1
    classifies as round, on the bunch centre and 10⁻¹² m off it, and runs `twiss` with map orders 2 (the
    default) and 3 on a FODO cell that contains the element. The expected linear kick is that of a round
    bunch of the mean width, and the expected tunes come from the thick-lens matrices of the cell with
    that thin lens. The order-3 map, the off-centre order-2 map and the order-3 `twiss` are the controls.
    """

    from __future__ import annotations

    import math

    import _madng

    # MAD-NG uses CODATA 2018: elementary charge [C], vacuum permittivity [F/m], electron mass [GeV].
    QE, EPS0, M_E = 1.602176634e-19, 8.8541878128e-12, 0.51099895000e-3
    ENERGY, NPART, SIGX, SIGY, SIGTOL = 45.6, 1e11, 1.1e-3, 1.0e-3, 0.1
    # (map order, horizontal offset xma of the bunch [m]); the bunch centre is the orbit unless xma != 0
    MAPS = ((1, 0.0), (2, 0.0), (3, 0.0), (2, 1e-12))
    K1, LQ, LCELL, S_BB = 0.1, 1.0, 20.0, 15.5  # qf at s = 0, qd at s = 10, lens at s = 15.5

    SCRIPT = f"""
    local beam, track, twiss, sequence, damap in MAD
    local beambeam, quadrupole in MAD.element
    local printf in MAD.utility
    local bm = beam {{particle='positron', energy={ENERGY!r}}}
    local function bb (at, xma)
      return beambeam {{at=at, xma=xma, sigx={SIGX!r}, sigy={SIGY!r}, sigtol={SIGTOL!r}, npart={NPART!r},
                        charge=-1, enabled=true}}
    end
    for i, c in ipairs{{ {", ".join(f"{{{mo}, {xma!r}}}" for mo, xma in MAPS)} }} do
      local _, m = track {{sequence=sequence {{l=1, bb(0.5, c[2])}}, beam=bm, X0=damap{{nv=6, mo=c[1]}},
                           save=false}}
      printf("gx%d = %.17g\\ngy%d = %.17g\\n", i, m[1].px:get('100000'), i, m[1].py:get('001000'))
    end
    local cell = sequence {{l={LCELL!r}, refer='entry',
      quadrupole 'qf' {{at=0, l={LQ!r}, k1={K1!r}}}, quadrupole 'qd' {{at=10, l={LQ!r}, k1={-K1!r}}},
      bb({S_BB!r}, 0)}}
    for _, mo in ipairs{{2, 3}} do
      local t = twiss {{sequence=cell, beam=bm, mapdef=mo}}
      printf("q1_%d = %.17g\\nq2_%d = %.17g\\n", mo, t.q1, mo, t.q2)
    end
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


    def tune(k1: float, g: float) -> float:
        """Fractional tune of the cell, focusing k1 at s = 0, -k1 at s = 10, thin kick Δp = g z at S_BB."""
        one_turn = [[1.0, 0.0], [0.0, 1.0]]
        for m in (
            quad(k1, LQ),
            drift(10 - LQ),
            quad(-k1, LQ),
            drift(S_BB - 10 - LQ),
            [[1.0, 0.0], [g, 1.0]],
            drift(LCELL - S_BB),
        ):
            one_turn = matmul(m, one_turn)
        return math.acos((one_turn[0][0] + one_turn[1][1]) / 2) / (2 * math.pi)


    def main() -> None:
        print(_madng.mad_version())
        pc = math.sqrt(ENERGY**2 - M_E**2)
        beta = pc / ENERGY
        # Head-on kick of opposite charges: Δp = −1e-9 qe N (1 + β²)/(2β pc[GeV]) E, E per unit line
        # charge with the factor 1/(2π ε0).
        kick = -1e-9 * QE * NPART * (1 + beta**2) / (2 * beta * pc) / (2 * math.pi * EPS0)
        # Round bunch of width σ = (σx + σy)/2: E = z (1 − e^(−r²/2σ²))/r², linear coefficient 1/(2σ²).
        g_round = kick * 2 / (SIGX + SIGY) ** 2
        # Elliptic bunch: linear coefficients 1/(σx (σx + σy)) and 1/(σy (σx + σy)).
        g_ellx, g_elly = kick / (SIGX * (SIGX + SIGY)), kick / (SIGY * (SIGX + SIGY))
        print(
            f"|σx − σy|/max(σx, σy) = {abs(SIGX - SIGY) / max(SIGX, SIGY):.4g} < sigtol = {SIGTOL}: "
            f"round bunch of width {(SIGX + SIGY) / 2:.4g} m"
        )
        print(f"Elliptic linear kicks, for comparison: ∂Δpx/∂x = {g_ellx:.4g}, ∂Δpy/∂y = {g_elly:.4g}")
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # The vertical plane sees the opposite gradients.
        k1s = {"q1": K1, "q2": -K1}

        def maps(rows: list[int]) -> list[tuple[str, float, float, str]]:
            cases = []
            for i in rows:
                mo, xma = MAPS[i - 1]
                where = "on the bunch centre" if xma == 0 else f"{xma:g} m off the bunch centre"
                for plane, key in (("∂Δpx/∂x", "gx"), ("∂Δpy/∂y", "gy")):
                    cases.append(
                        (
                            f"order-{mo} map {where}, {plane} [m⁻¹]",
                            got[f"{key}{i}"],
                            g_round,
                            "round bunch of the mean width",
                        )
                    )
            return cases

        def tunes(mo: int) -> list[tuple[str, float, float, str]]:
            name = "twiss mapdef=2 (default)" if mo == 2 else f"twiss mapdef={mo}"
            cases = []
            for q, k1 in k1s.items():
                observed, expected, bare = got[f"{q}_{mo}"], tune(k1, g_round), tune(k1, 0.0)
                shift = (observed - bare) / (expected - bare) - 1
                cases.append(
                    (
                        f"{name}, {q}, beam-beam tune shift off by {shift:+.4%}",
                        observed,
                        expected,
                        "thick-lens cell matrices with the round lens",
                    )
                )
            return cases

        print("Controls:")
        control_off = _madng.report(maps([3, 4]) + tunes(3), rtol=1e-9, atol=0)
        print("Order-1 and order-2 maps on the bunch centre:")
        defect_off = _madng.report(maps([1, 2]) + tunes(2), rtol=1e-9, atol=0)
        _madng.verdict(defect_off and not control_off)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

