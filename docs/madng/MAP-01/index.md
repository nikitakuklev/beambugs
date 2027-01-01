---
title: "MAP-01: nf:haml terms of order pt² and higher take tune derivatives as Taylor coefficients"
hide:
  - toc
---

# MAP-01 — `nf:haml` terms of order pt² and higher take tune derivatives as Taylor coefficients

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`madl_gphys.mad#L2309`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2309)<br>[`madl_mono.mad#L117`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mono.mad#L117)<br>[`mad_mod_gphys.rst#L94-L98`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L94-L98)<br>[`madl_gphys.mad#L1565-L1577`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1565-L1577)<br>[`madl_gphys.mad#L1785`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1785)<br>[`madl_gphys.mad#L1837-L1867`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1837-L1867)<br>[`madl_gphys.mad#L1878`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1878)<br>[`madl_gphys.mad#L778-L781`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L778-L781)<br>[`madl_twiss.mad#L455-L461`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L455-L461)<br>[`mad_mod_gphys.rst#L112-L114`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L112-L114) |

`nf:haml` returns wrong ptᵏ coefficients, k ≥ 2, of the resonant Hamiltonian terms
when the normal form keeps the energy deviation pt as a parameter, as for a ring without RF
cavities, and the tunes depend on pt² or higher. It expands the phase advance in pt with the stored
tune derivatives ∂ᵏq/∂ptᵏ as coefficients, without dividing them by k!. For a one-turn map with
horizontal tune 0.2718 + 2.3pt − 1.9pt² + 37pt³ and a sextupole kick K₂ = 0.85 at the observation
point, the pt² and pt³ coefficients of h₃₀₀₀ are −0.4841+0.3171i and 24.24−30.88i, while the exact
values, confirmed by fits over fixed-pt maps, are 0. The pt⁰ and pt¹ coefficients, `gnfu` and the
chromaticities are correct.

Run `python MAP-01.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-01.py"

    [Download MAP-01.py](MAP-01.py)

    ```python
    """MAP-01: `nf:haml` terms of order pt² and higher take tune derivatives as Taylor coefficients

    `nf:haml` returns wrong ptᵏ coefficients, k ≥ 2, of the resonant Hamiltonian terms when the normal
    form keeps the energy deviation pt as a parameter, as for a ring without RF cavities, and the tunes
    depend on pt² or higher. It expands the phase advance in pt with the stored tune derivatives
    ∂ᵏq/∂ptᵏ as coefficients, without dividing them by k!. For a one-turn map with horizontal tune
    0.2718 + 2.3pt − 1.9pt² + 37pt³ and a sextupole kick K₂ = 0.85 at the observation point, the pt² and
    pt³ coefficients of h₃₀₀₀ are −0.4841+0.3171i and 24.24−30.88i, while the exact values, confirmed by
    fits over fixed-pt maps, are 0. The pt⁰ and pt¹ coefficients, `gnfu` and the chromaticities are
    correct.

    The script builds a one-turn damap of order 6 from pt-dependent rotations, with β = 1 and α = 0 at
    every pt, followed by a thin sextupole and octupole kick at the observation point, and evaluates the
    pt⁰ to pt³ coefficients of the term h₃₀₀₀ with `nf:haml`. Since the normalized coordinates do not
    depend on pt, the exact term is −K₂/48 at every pt and its pt¹ to pt³ coefficients vanish. The
    controls are the pt⁰ and pt¹ coefficients and `nf:dq1(2)`, the documented second derivative of the
    tune, 2 × (−1.9).
    """

    import sys

    import _madng

    K2 = 0.85  # sextupole integrated strength [m⁻²]
    Q2 = -1.9  # pt² coefficient of the horizontal tune

    SCRIPT = r"""
    local damap, gphys in MAD
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local twopi, K2, K3 = 2*math.pi, 0.85, 12
    local m = damap { nv=6, mo=6 }
    local x, px, y, py, t, pt = m.x:copy(), m.px:copy(), m.y:copy(), m.py:copy(), m.t:copy(), m.pt:copy()
    -- rotations by mu(pt) = 2 pi Q(pt), beta = 1 and alpha = 0 at every pt; t gains dmu/dpt * J (symplectic)
    local mux  = twopi*(0.2718 + 2.3*pt - 1.9*pt^2 + 37*pt^3)
    local muy  = twopi*(0.1597 - 1.1*pt + 0.6*pt^2)
    local dmux = twopi*(2.3 - 3.8*pt + 111*pt^2)
    local dmuy = twopi*(-1.1 + 1.2*pt)
    local cx, sx, cy, sy = mux:cos(), mux:sin(), muy:cos(), muy:sin()
    local xr, pxr = cx*x + sx*px, -sx*x + cx*px
    local yr, pyr = cy*y + sy*py, -sy*y + cy*py
    -- thin sextupole (K2) and octupole (K3, x only) kick after the rotation, at the observation point
    m.x, m.px = xr, pxr - K2/2*(xr^2 - yr^2) - K3/6*xr^3
    m.y, m.py = yr, pyr + K2*xr*yr
    m.t = t + dmux*(x^2 + px^2)/2 + dmuy*(y^2 + py^2)/2
    m.status = 'Mset'
    local nf = gphys.normal(m)
    out('rank', nf.rk) out('dq1_2', nf:dq1(2))
    local nfa = nf:analyse('all')
    for k=0,3 do
      local h = nfa:haml('30000'..k)
      out('h'..k..'.re', h.re) out('h'..k..'.im', h.im)
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        if o["rank"] != 4:
            sys.exit(f"normal form of rank {o['rank']:g}; rank 4 (pt as a parameter) expected")
        # β = 1, α = 0 at every pt: the normalized coordinates equal (x, px) whatever pt, and the
        # Hamiltonian term of a kick at the observation point is −V, V = K₂/6 (x³ − 3xy²) + K₃/24 x⁴.
        # With x = (ζ + ζ*)/2, ζ = x ∓ i px, the ζ³ coefficient of −V is h₃₀₀₀ = −K₂/48 at every pt.
        h0 = -K2 / 48
        for k in range(4):
            print(f"haml'30000{k}' = {o[f'h{k}.re']:.10g} {o[f'h{k}.im']:+.10g}i")
        print("Control cases:")
        controls = _madng.report(
            [
                ("nf:dq1(2)", o["dq1_2"], 2 * Q2, "d²Q/dpt² = 2 × (−1.9), documented derivative"),
                ("haml'300000' real part", o["h0.re"], h0, "−K₂/48"),
                ("haml'300000' imaginary part", o["h0.im"], 0, "−K₂/48 is real"),
                ("haml'300001' real part", o["h1.re"], 0, "h₃₀₀₀ independent of pt"),
                ("haml'300001' imaginary part", o["h1.im"], 0, "h₃₀₀₀ independent of pt"),
            ],
            rtol=1e-12,
            atol=1e-12,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Coefficients of pt² and pt³:")
        defect = _madng.report(
            [
                (f"haml'30000{k}' {part} part", o[f"h{k}.{key}"], 0, "h₃₀₀₀ independent of pt")
                for k in (2, 3)
                for part, key in (("real", "re"), ("imaginary", "im"))
            ],
            rtol=0,
            atol=1e-10,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

