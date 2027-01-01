---
title: "COL-04: RF multipole and crab cavity radiation ignore the RF phase and momentum normalization"
hide:
  - toc
---

# COL-04 — RF multipole and crab cavity radiation ignore the RF phase and momentum normalization

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [track_rfcavgen, src/madl_etrck.mad:3282–3302](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3282-L3302)<br>[track_crabcavity, src/madl_etrck.mad:3360–3364](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3360-L3364)<br>[rfcav_kickn, src/madl_dynmap.mad:1620–1662](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1620-L1662)<br>[srad_kick, src/madl_synrad.mad:468–485](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L468-L485)<br>[bxby_d, src/mad_synrad.cpp:108–124](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_synrad.cpp#L108-L124)<br>[srad_damp, src/mad_synrad.cpp:322–340](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_synrad.cpp#L322-L340)<br>[RFMultipole and crabcavity, refman/source/mad_gen_elements.rst:552–572](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L552-L572)<br>[Radiation models, refman/source/mad_phy_radiation.rst:5–10](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L5-L10)<br>[radiating elements, refman/source/mad_phy_radiation.rst:53](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L53) |

With synchrotron radiation enabled, `rfmultipole`, `crabcavity` and `rfcavity` elements carrying multipole strengths `knl` or `ksl` evaluate the radiating field directly from those physical strengths, omitting both the RF phase factor and division by the reference momentum P₀c. Because the tracking map applies both factors, radiation happens at zero deflection and is overestimated by (P₀c [GeV])² at peak phase. For a 5 GeV positron in a 2 MV, 400 MHz thin crab cavity of radiation length 0.5 m, the relative energy change Δpₜ is −1.408 × 10⁻⁸ at zero crossing (expected 0) and at peak kick (expected −5.632 × 10⁻¹⁰, 25.00 times smaller). Particle tracking and compiled damaps give the same error.

Run `python COL-04.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-04.py"

    [Download COL-04.py](COL-04.py)

    ```python
    """COL-04: RF multipole and crab cavity radiation ignore the RF phase and momentum normalization

    With synchrotron radiation enabled, `rfmultipole`, `crabcavity` and `rfcavity` elements carrying
    multipole strengths `knl` or `ksl` evaluate the radiating field directly from those physical
    strengths, omitting both the RF phase factor and division by the reference momentum P₀c. Because
    the tracking map applies both factors, radiation happens at zero deflection and is overestimated by
    (P₀c [GeV])² at peak phase. For a 5 GeV positron in a 2 MV, 400 MHz thin crab cavity of radiation
    length 0.5 m, the relative energy change Δpₜ is −1.408 × 10⁻⁸ at zero crossing (expected 0) and at
    peak kick (expected −5.632 × 10⁻¹⁰, 25.00 times smaller). Particle tracking and compiled damaps
    give the same error.

    The script tracks an on-axis 5 GeV positron through thin `crabcavity` and `rfmultipole` elements at
    zero-crossing and peak phases with `radiate='damping'` (particles and compiled order-1 damaps), and
    reads the kick Δpₓ and radiation loss Δpₜ. The expected Δpₜ is the Liénard loss
    −(2/3) rₑ β² γ³ θ² / l_rad for the actual deflection angle θ. A static `multipole` of the same peak
    deflection and the crab cavity's own Δpₓ kicks are the controls.
    """

    from __future__ import annotations

    import math

    import _madng

    # CODATA 2018 constants as in MAD-NG: elementary charge [C], vacuum permittivity [F/m], electron mass [GeV].
    QE, EPS0, M_E = 1.602176634e-19, 8.8541878128e-12, 0.51099895000e-3
    ENERGY, VOLT_MV, FREQ_MHZ, LRAD = 5.0, 2.0, 400.0, 0.5

    SCRIPT = f"""
    local beam, track, sequence, damap in MAD
    local crabcavity, rfmultipole, multipole in MAD.element
    local is_number in MAD.typeid
    local printf in MAD.utility
    local v0 = \\a -> is_number(a) and a or a:get0()

    local bm = beam {{particle='positron', energy={ENERGY!r}}}
    local pc = bm.pc
    local theta = ({VOLT_MV!r}*1e-3) / pc

    local function run (key, elm, as_map, rad)
      local seq = sequence {{l=1, refer='entry', elm}}
      local x0 = as_map and damap{{nv=6, mo=1}} or {{x=0}}
      local _, m = track {{sequence=seq, beam=bm, X0=x0, radiate=rad, cmap=as_map,
                           aper=false, save=false}}
      printf("%s_px = %.17g\\n%s_pt = %.17g\\n", key, v0(m[1].px), key, v0(m[1].pt))
      if as_map then printf("%s_cmap = %d\\n", key, m.cmap == 't' and 1 or 0) end
    end

    run('static',  multipole   {{at=0.5, lrad={LRAD!r}, knl={{-theta}}}}, false, 'damping')
    run('crab0n',  crabcavity  {{at=0.5, lrad={LRAD!r}, volt={VOLT_MV!r}, freq={FREQ_MHZ!r}, lag=0}}, false, false)
    run('crab25n', crabcavity  {{at=0.5, lrad={LRAD!r}, volt={VOLT_MV!r}, freq={FREQ_MHZ!r}, lag=0.25}}, false, false)
    run('crab0',   crabcavity  {{at=0.5, lrad={LRAD!r}, volt={VOLT_MV!r}, freq={FREQ_MHZ!r}, lag=0}}, false, 'damping')
    run('crab25',  crabcavity  {{at=0.5, lrad={LRAD!r}, volt={VOLT_MV!r}, freq={FREQ_MHZ!r}, lag=0.25}}, false, 'damping')
    run('crab25c', crabcavity  {{at=0.5, lrad={LRAD!r}, volt={VOLT_MV!r}, freq={FREQ_MHZ!r}, lag=0.25}}, true, 'damping')
    run('rfm25',   rfmultipole {{at=0.5, lrad={LRAD!r}, knl={{{VOLT_MV * 1e-3!r}}}, freq={FREQ_MHZ!r}, lag=0.25}}, false, 'damping')
    run('rfm0',    rfmultipole {{at=0.5, lrad={LRAD!r}, knl={{{VOLT_MV * 1e-3!r}}}, freq={FREQ_MHZ!r}, lag=0}}, false, 'damping')
    """


    def main() -> None:
        print(_madng.mad_version())
        pc = math.sqrt(ENERGY**2 - M_E**2)
        beta = pc / ENERGY
        gamma = ENERGY / M_E
        r_e = 1e-9 * QE / (4 * math.pi * EPS0 * M_E)  # classical electron radius [m]
        theta = (VOLT_MV * 1e-3) / pc  # peak deflection qV/(P0 c) [rad]
        # Liénard loss over radiation length l_rad: Δpt = -(2/3) r_e β² γ³ θ² / l_rad.
        dpt_peak = -(2 / 3) * r_e * beta**2 * gamma**3 * theta**2 / LRAD

        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        print(f"Peak deflection θ = V/(P0c) = {theta:.6g} rad, P0c² = {pc**2:.6g} GeV²")
        print("Controls:")
        # The exit half-slice sees px = θ, giving a +θ²/4 ≈ 4e-8 path-length factor over the small-angle formula.
        control_off = _madng.report(
            [
                ("static multipole, Δpx [rad]", got["static_px"], theta, "−knl[1] = V/(P0c)"),
                (
                    "static multipole, Δpt",
                    got["static_pt"],
                    dpt_peak,
                    "Liénard −(2/3) rₑ β² γ³ θ²/l_rad",
                ),
                ("crab lag=0 (no rad), Δpx [rad]", got["crab0n_px"], 0.0, "zero-crossing phase"),
                ("crab lag=0.25 (no rad), Δpx [rad]", got["crab25n_px"], theta, "peak phase V/(P0c)"),
                (
                    "crab lag=0.25 (no rad), Δpt",
                    got["crab25n_pt"],
                    0.0,
                    "on-axis Panofsky–Wenzel kick is zero",
                ),
                ("crab lag=0.25 C++ damap, cmap active", got["crab25c_cmap"], 1.0, "compiled C++ flow"),
            ],
            rtol=1e-6,
            atol=1e-18,
        )
        print("RF radiation losses:")
        defect_off = _madng.report(
            [
                ("crab lag=0 (particle), Δpt", got["crab0_pt"], 0.0, "zero field at reference phase"),
                ("crab lag=0.25 (particle), Δpt", got["crab25_pt"], dpt_peak, "Liénard at peak kick"),
                ("crab lag=0.25 (C++ damap), Δpt", got["crab25c_pt"], dpt_peak, "Liénard at peak kick"),
                ("rfmultipole lag=0.25 (particle), Δpt", got["rfm25_pt"], 0.0, "zero-crossing phase"),
                ("rfmultipole lag=0 (particle), Δpt", got["rfm0_pt"], dpt_peak, "Liénard at peak kick"),
            ],
            rtol=1e-6,
            atol=1e-18,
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

