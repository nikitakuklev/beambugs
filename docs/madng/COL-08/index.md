---
title: "COL-08: The '+' radiation modes (damping+, quantum+, photon+) erase the pole-face focusing of a wiggler"
hide:
  - toc
---

# COL-08 — The `'+'` radiation modes (`damping+`, `quantum+`, `photon+`) erase the pole-face focusing of a `wiggler`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [inter of track_wiggler, src/madl_etrck.mad:3060–3092](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3060-L3092)<br>[srad_save, src/madl_synrad.mad:729–743](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L729-L743)<br>[M.srad_dampp, src/madl_synrad.mad:747–792](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L747-L792)<br>[track, src/madl_track.mad:628–633](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L628-L633)<br>[wiggler element, refman/source/mad_gen_elements.rst:592–598](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L592-L598)<br>[trailing '+', refman/source/mad_phy_radiation.rst:35](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L35) |

A `wiggler` tracked with a radiation mode ending in `'+'` (`'damping+'`, `'quantum+'` or `'photon+'`) loses the focusing of its internal pole faces. These modes track each slice twice; at an internal pole boundary the second pass restores coordinates saved before the pole face, discarding its edge kick. For 3 GeV electrons in a 2 m, 40-pole, 1.5 T wiggler, the vertical focusing term M₄₃ of the transfer matrix is 7.830 × 10⁻¹³ m⁻¹ instead of −0.04136 m⁻¹, the value given by the edge kicks of the pole faces. The focusing is right without radiation, in the single-pass modes without `'+'`, and when the same poles are written as separate `rbend` magnets.

Run `python COL-08.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-08.py"

    [Download COL-08.py](COL-08.py)

    ```python
    """COL-08: The `'+'` radiation modes (`damping+`, `quantum+`, `photon+`) erase the pole-face focusing of a `wiggler`

    A `wiggler` tracked with a radiation mode ending in `'+'` (`'damping+'`, `'quantum+'` or
    `'photon+'`) loses the focusing of its internal pole faces. These modes track each slice twice; at
    an internal pole boundary the second pass restores coordinates saved before the pole face,
    discarding its edge kick. For 3 GeV electrons in a 2 m, 40-pole, 1.5 T wiggler, the vertical
    focusing term M₄₃ of the transfer matrix is 7.830 × 10⁻¹³ m⁻¹ instead of −0.04136 m⁻¹, the value
    given by the edge kicks of the pole faces. The focusing is right without radiation, in the
    single-pass modes without `'+'`, and when the same poles are written as separate `rbend` magnets.

    The script reads M₄₃ from order-1 damaps tracked with the Lua and the C++ maps, and pᵧ/y from an
    electron started at y = 0.1 mm, for every radiation mode. The expected value is the product of the
    drifts and of the edge kicks −Δk₀·x′ at the 41 pole faces, with x′ the slope of the orbit at the
    face. The controls are the runs without radiation, the single-pass modes, and the same 40 poles
    written as separate `rbend` magnets and tracked with `'damping+'`.
    """

    from __future__ import annotations

    import itertools
    import sys

    import _madng

    # Electron energy [GeV], wiggler length [m], poles, kick of a full pole [rad]: k₀ = 0.15 m⁻¹ at a
    # magnetic rigidity of 10.01 T·m, so 1.5 T. RAMP: weights of the two end poles, the default `wpole`.
    ENERGY, LENGTH, NPOLE, HKICK, RAMP = 3.0, 2.0, 40, 7.5e-3, (0.25, 0.75)
    SINGLE, DOUBLE = ("none", "damping", "quantum", "photon"), ("damping+", "quantum+", "photon+")

    SCRIPT = f"""
    local beam, sequence, track in MAD
    local wiggler, rbend in MAD.element
    local printf in MAD.utility
    local L, NP, HK, ramp = {LENGTH!r}, {NPOLE}, {HKICK!r}, {{ {RAMP[0]!r}, {RAMP[1]!r} }}
    local bm = beam {{ particle='electron', energy={ENERGY!r} }}
    local wig = sequence {{ l=L, refer='entry', wiggler 'w' {{ at=0, l=L, npole=NP, hkick=HK, wpole=ramp }} }}
    local line = {{ l=L, refer='entry' }}
    for j=1,NP do -- the same poles as separate straight magnets
      local w = (ramp[j] or ramp[NP+1-j] or 1)*(-1)^(j-1)
      line[j] = rbend ('b'..j) {{ at=(j-1)*L/NP, l=L/NP, k0=-w*HK*NP/L }}
    end
    local chain = sequence (line)
    local function map (key, seq, cmap, rad)
      local _, m = track {{ sequence=seq, beam=bm, mapdef=1, cmap=cmap, radiate=rad, save=false }}
      printf("%s = %.17g\\n", key, m[1].py:get'001000')
    end
    for _,cmap in ipairs{{false, true}} do
      local flow = cmap and 'cpp' or 'lua'
      map(flow..'_none', wig, cmap, false)
      map(flow..'_damping', wig, cmap, 'damping')
      map(flow..'_dampingP', wig, cmap, 'damping+')
      map(flow..'_chainP', chain, cmap, 'damping+')
    end
    for _,rad in ipairs{{'none', 'damping', 'quantum', 'photon', 'damping+', 'quantum+', 'photon+'}} do
      MAD.gmath.randseed(12345)
      local _, m = track {{ sequence=wig, beam=bm, radiate=rad ~= 'none' and rad, save=false,
                           X0={{ {{y=1e-4}} }} }}
      printf("par_%s = %.17g\\n", rad:gsub('+', 'P'), m[1].py/1e-4)
    end
    """


    def edge_focusing() -> float:
        """pᵧ after the wiggler for y = 1, pᵧ = 0: thin edge kicks and drifts, paraxial.

        At a hard edge ∂Bᵧ/∂s gives Bₛ = y ∂Bᵧ/∂s, whose force on the slope x′ is the kick
        −(k_after − k_before) x′ y. Inside a pole x″ = −k₀. For weak poles this sums to −∫k₀² ds.
        """
        pole = LENGTH / NPOLE
        weights = [1.0] * NPOLE
        for j, w in enumerate(RAMP):
            weights[j] = weights[-1 - j] = w
        k0 = [0.0] + [(-1) ** j * w * HKICK / pole for j, w in enumerate(weights)] + [0.0]
        slope, y, py = 0.0, 1.0, 0.0
        for before, after in itertools.pairwise(k0):
            py -= (after - before) * slope * y
            slope -= after * pole
            y += pole * py
        return py


    def main() -> None:
        print(_madng.mad_version())
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        want, why = edge_focusing(), "edge kicks of the 41 pole faces"
        print("Controls:")
        controls = [
            (f"{name}, M43 [m⁻¹]", got[key], want, why)
            for name, key in (
                ("Lua damap, no radiation", "lua_none"),
                ("C++ damap, no radiation", "cpp_none"),
                ("Lua damap, 'damping'", "lua_damping"),
                ("C++ damap, 'damping'", "cpp_damping"),
                ("Lua damap, 40 rbends, 'damping+'", "lua_chainP"),
                ("C++ damap, 40 rbends, 'damping+'", "cpp_chainP"),
            )
        ]
        controls += [(f"electron, '{m}', py/y [m⁻¹]", got[f"par_{m}"], want, why) for m in SINGLE]
        if _madng.report(controls, rtol=1e-3, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Wiggler with the double-pass modes:")
        cases = [
            ("Lua damap, 'damping+', M43 [m⁻¹]", got["lua_dampingP"], want, why),
            ("C++ damap, 'damping+', M43 [m⁻¹]", got["cpp_dampingP"], want, why),
        ]
        cases += [
            (f"electron, '{m}', py/y [m⁻¹]", got[f"par_{m.replace('+', 'P')}"], want, why)
            for m in DOUBLE
        ]
        _madng.verdict(_madng.report(cases, rtol=1e-3, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

