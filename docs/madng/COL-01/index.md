---
title: "COL-01: Near-round beam-beam damaps have wrong nonlinear coefficients"
hide:
  - toc
---

# COL-01 — Near-round beam-beam damaps have wrong nonlinear coefficients

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [M.ExEy_GxGy_gauss, src/madl_bbeam.mad:250–299](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_bbeam.mad#L250-L299)<br>[ExEy_gauss_ellip, src/madl_bbeam.mad:143–172](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_bbeam.mad#L143-L172)<br>[M.bbeam_kick, src/madl_dynmap.mad:1791–1845](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1791-L1845)<br>[ExEy_gauss_limit, src/madl_bbeam.mad:76–141](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_bbeam.mad#L76-L141)<br>[sigtol, refman/source/mad_gen_elements.rst:626–627](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L626-L627)<br>[beam-beam maps, refman/source/mad_phy_dynmap.rst:101](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L101) |

A damap of order three or more tracked head-on through a `beambeam` element gets wrong nonlinear kick coefficients when the opposing bunch is nearly round: rms widths σₓ = σᵧ(1 + ε) with ε just above the round-beam tolerance `sigtol`. The elliptic Bassetti–Erskine formula cancels catastrophically in these Taylor terms; the exact coefficients, in closed form from the integral of the Gaussian bunch field, vary smoothly with ε. For σᵧ = 16.70 µm and ε = 10⁻⁶, the x⁵ coefficient of the horizontal kick Δpₓ is −130.5 times its exact value, and at ε = 10⁻⁸ the x³ coefficient is zero. Particle kicks, round bunches and on-centre maps of order two or less are correct.

Run `python COL-01.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-01.py"

    [Download COL-01.py](COL-01.py)

    ```python
    """COL-01: Near-round beam-beam damaps have wrong nonlinear coefficients

    A damap of order three or more tracked head-on through a `beambeam` element gets wrong nonlinear
    kick coefficients when the opposing bunch is nearly round: rms widths σₓ = σᵧ(1 + ε) with ε just
    above the round-beam tolerance `sigtol`. The elliptic Bassetti–Erskine formula cancels
    catastrophically in these Taylor terms; the exact coefficients, in closed form from the integral of
    the Gaussian bunch field, vary smoothly with ε. For σᵧ = 16.70 µm and ε = 10⁻⁶, the x⁵ coefficient
    of the horizontal kick Δpₓ is −130.5 times its exact value, and at ε = 10⁻⁸ the x³ coefficient is
    zero. Particle kicks, round bunches and on-centre maps of order two or less are correct.

    The script tracks an order-5 damap head-on through one `beambeam` element for 6.8 TeV protons with
    σᵧ = 16.70 µm and σₓ = σᵧ(1 + ε), and reads the x, x³, xy² and x⁵ coefficients of Δpₓ. The
    expected coefficients are the closed-form Taylor coefficients of the Gaussian bunch field at the
    bunch centre, times the beam-beam kick factor. A round bunch (ε = 0) and a clearly elliptic one
    (ε = 10⁻²) are the controls; ε = 10⁻⁸ and 10⁻⁶ show the defect.
    """

    from __future__ import annotations

    import math

    import _madng

    # MAD-NG uses CODATA 2018: elementary charge [C], vacuum permittivity [F/m], proton mass [GeV].
    QE, EPS0, M_P = 1.602176634e-19, 8.8541878128e-12, 0.93827208816
    ENERGY, NPART, SIGY = 6800.0, 1.15e11, 1.67e-5
    EPSILONS = (0.0, 1e-2, 1e-8, 1e-6)  # controls first
    # GTPSA monomial (exponents of x, px, y, py, t, pt) -> name and unit of its Δpx coefficient
    MONOMIALS = {
        "100000": ("x", "m⁻¹"),
        "300000": ("x³", "m⁻³"),
        "102000": ("xy²", "m⁻³"),
        "500000": ("x⁵", "m⁻⁵"),
    }

    SCRIPT = f"""
    local beam, track, sequence, damap in MAD
    local beambeam in MAD.element
    local printf in MAD.utility
    local bm = beam {{particle='proton', energy={ENERGY!r}}}
    local sigy = {SIGY!r}
    for i, eps in ipairs{{ {", ".join(repr(e) for e in EPSILONS)} }} do
      local seq = sequence {{l=1, beambeam {{at=0.5, sigx=sigy*(1+eps), sigy=sigy, npart={NPART!r},
                                             enabled=true}}}}
      local _, m = track {{sequence=seq, beam=bm, X0=damap{{nv=6, mo=5}}, save=false}}
      for _, k in ipairs{{ {", ".join(repr(k) for k in MONOMIALS)} }} do
        printf("c%d_%s = %.17g\\n", i, k, m[1].px:get(k))
      end
    end
    """


    def field_coefficients(a: float, b: float) -> dict[str, float]:
        """Taylor coefficients of Ex(x, y) at the centre of a Gaussian bunch of rms widths a, b [m].

        Per unit line charge, Ex = x/(2π ε0) ∫_0^∞ exp(−x²/(2a²+q) − y²/(2b²+q)) (2a²+q)^(−3/2)
        (2b²+q)^(−1/2) dq. Expanding the exponential, the coefficient of x^(2m+1) y^(2k) is
        ∂_α^m ∂_β^k I00 / (m! k! (3/2)_m (1/2)_k) / (2π ε0), with I00 = 2/(√α (√α + √β)) at α = 2a²,
        β = 2b². For a = b these reduce to the round-beam series x (1 − e^(−r²/2a²))/r²:
        1/(2a²), −1/(8a⁴), −1/(8a⁴), 1/(48a⁶).
        """
        k = 1 / (2 * math.pi * EPS0)
        return {
            "100000": k / (a * (a + b)),
            "300000": -k * (2 * a + b) / (6 * a**3 * (a + b) ** 2),
            "102000": -k / (2 * a * b * (a + b) ** 2),
            "500000": k * (8 * a * a + 9 * a * b + 3 * b * b) / (120 * a**5 * (a + b) ** 3),
        }


    def main() -> None:
        print(_madng.mad_version())
        pc = math.sqrt(ENERGY**2 - M_P**2)
        beta = pc / ENERGY
        # Head-on kick of like charges: Δpx = 1e-9 qe N (1 + β²)/(2β pc[GeV]) Ex.
        kick = 1e-9 * QE * NPART * (1 + beta**2) / (2 * beta * pc)
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        cases = []
        for i, eps in enumerate(EPSILONS, start=1):
            exact = field_coefficients(SIGY * (1 + eps), SIGY)
            for key, (name, unit) in MONOMIALS.items():
                observed, expected = got[f"c{i}_{key}"], kick * exact[key]
                label = f"ε = {eps:g}, {name} coefficient of Δpx [{unit}]"
                label += f", relative error {observed / expected - 1:+.2g}"
                cases.append((label, observed, expected, "Gaussian-field closed form × kick factor"))
        n = len(MONOMIALS)
        print("Controls, round and clearly elliptic bunch:")
        control_off = _madng.report(cases[: 2 * n], rtol=1e-8, atol=0)
        print("Near-round bunch:")
        defect_off = _madng.report(cases[2 * n :], rtol=1e-8, atol=0)
        _madng.verdict(defect_off and not control_off)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

