---
title: "TRK-01: Thick sub-elements of RF cavities add l/β₀ to t in the default C++ damap flow"
hide:
  - toc
---

# TRK-01 — Thick sub-elements of RF cavities add `l/β₀` to `t` in the default C++ damap flow

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`madl_track.mad#L358-L392`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L358-L392)<br>[`madl_track.mad#L889-L914`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L889-L914)<br>[`madl_etrck.mad#L3278`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3278)<br>[`madl_etrck.mad#L3339-L3351`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3339-L3351)<br>[`madl_etrck.mad#L1083-L1110`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1083-L1110)<br>[`mad_dynmap.cpp#L2313-L2333`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L2313-L2333)<br>[`mad_dynmap.cpp#L1574-L1585`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1574-L1585)<br>[`mad_dynmap.cpp#L441-L458`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L441-L458)<br>[`madl_dynmap.mad#L2223-L2266`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2223-L2266)<br>[`madl_track.mad#L409`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L409)<br>[`mad_gen_elements.rst#L885`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L885)<br>[`mad_phy_dynmap.rst#L23`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L23)<br>[`mad_phy_dynmap.rst#L85`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L85) |

When a damap passes through an `rfcavity`, `crabcavity` or `rfmultipole` that contains
a thick sub-element, the default C++ maps (`cmap=true`) run the sub-element in relative time while
the cavity body runs in total time. The sub-element then adds l/β₀ to the longitudinal coordinate
`t` (l its length, β₀ the reference velocity over c), and the rest of the body sees a shifted RF
phase. For 1 GeV/c protons through a 1.5 m, 120 MHz cavity holding a 0.45 m drift, the exit `t` is
0.6171 m too large at zero voltage, and at 3 MV the change of the energy deviation `pt` is
+1.127×10⁻³ instead of −2.644×10⁻⁴, which particle tracking, `cmap=false` and an independent
integration give. Thin sub-elements are unaffected.

Run `python TRK-01.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-01.py"

    [Download TRK-01.py](TRK-01.py)

    ```python
    """TRK-01: Thick sub-elements of RF cavities add `l/β₀` to `t` in the default C++ damap flow

    When a damap passes through an `rfcavity`, `crabcavity` or `rfmultipole` that contains a thick
    sub-element, the default C++ maps (`cmap=true`) run the sub-element in relative time while the
    cavity body runs in total time. The sub-element then adds l/β₀ to the longitudinal coordinate `t` (l
    its length, β₀ the reference velocity over c), and the rest of the body sees a shifted RF phase. For
    1 GeV/c protons through a 1.5 m, 120 MHz cavity holding a 0.45 m drift, the exit `t` is 0.6171 m too
    large at zero voltage, and at 3 MV the change of the energy deviation `pt` is +1.127×10⁻³ instead of
    −2.644×10⁻⁴, which particle tracking, `cmap=false` and an independent integration give. Thin
    sub-elements are unaffected.

    The script tracks a particle and an order-1 damap, with `cmap=false` and `cmap=true`, through a
    1.5 m, 120 MHz cavity whose drift sub-element shields the field over [0.45, 0.90] m, at 0 and 3 MV.
    At zero voltage the expected exit `t` is the exact drift formula; at 3 MV the expected change of
    `pt` comes from a DOP853 integration of the longitudinal equations of motion. The particle (Lua
    maps) and the `cmap=false` damap are the control cases and must agree.
    """

    import math
    import sys

    import _madng
    from scipy.integrate import solve_ivp

    CLIGHT = 299792458.0
    # Cavity length [m], sub-element `sat` (fraction of L) and length [m], frequency [MHz], lag [turns].
    L, SAT, LSUB, FREQ, LAG = 1.5, 0.3, 0.45, 120.0, 0.37
    T0, PT0 = 0.02, 1.5e-3  # initial t [m] and pt

    SCRIPT = r"""
    local sequence, beam, track in MAD
    local drift, rfcavity in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local bm = beam { particle='proton', pc=1 }
    out('beta0', bm.beta)
    local X0 = { x=0, px=0, y=0, py=0, t=0.02, pt=1.5e-3 }
    for _,volt in ipairs{0, 3} do
      local seq = sequence { l=1.5, refer='entry',
        rfcavity 'cav' { at=0, l=1.5, freq=120, lag=0.37, volt=volt, nslice=16,
                         drift 'sub' { sat=0.3, l=0.45 } } }
      local _, p = track { sequence=seq, beam=bm, X0=X0, save=false }
      out('v'..volt..'_particle_t', p[1].t) out('v'..volt..'_particle_pt', p[1].pt)
      for _,cmap in ipairs{false, true} do
        local _, m = track { sequence=seq, beam=bm, X0=X0, mapdef=1, cmap=cmap, save=false }
        local k = 'v'..volt..'_cmap'..tostring(cmap)
        out(k..'_t', m[1].t:get(1)) out(k..'_pt', m[1].pt:get(1))
      end
    end
    """


    def drift_t(beta0: float) -> float:
        # Exact drift on axis: t += L/β₀ − L(1/β₀ + pt)/pz, pz = sqrt(1 + 2pt/β₀ + pt²).
        pz = math.sqrt(1 + 2 * PT0 / beta0 + PT0 * PT0)
        return T0 + L / beta0 - L * (1 / beta0 + PT0) / pz


    def cavity_pt(beta0: float, volt_gv: float, pc: float = 1.0) -> float:
        """Exit pt of the on-axis particle, integrated in relative time t outside the shielded interval.

        The body field V/L kicks dpt/ds = (qV/(P₀c L)) sin(2π lag − ω t + ω (s − L/2)/β₀), ω = 2πf/c: the
        total-path phase inside the body, referred to the cavity centre (manual, RF cavity map). The
        sub-element [SAT·L, SAT·L + LSUB] is a field-free drift. Proton charge +1.
        """
        w, phi, k = 2 * math.pi * FREQ * 1e6 / CLIGHT, 2 * math.pi * LAG, volt_gv / (pc * L)
        s1, s2 = SAT * L, SAT * L + LSUB

        def rhs(s, y):
            t, pt = y
            pz = math.sqrt(1 + 2 * pt / beta0 + pt * pt)
            dpt = 0.0 if s1 <= s < s2 else k * math.sin(phi - w * t + w * (s - L / 2) / beta0)
            return [1 / beta0 - (1 / beta0 + pt) / pz, dpt]

        y = [T0, PT0]
        for a, b in ((0, s1), (s1, s2), (s2, L)):
            y = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-13, atol=1e-16).y[:, -1]
        return float(y[1])


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        beta0 = o["beta0"]
        t_drift = drift_t(beta0)
        dpt_ode = cavity_pt(beta0, 3e-3) - PT0
        drift, ode = "exact drift t₀ + L/β₀ − L(1/β₀ + pt)/pz", "DOP853, no field over the sub-element"
        print(f"beta0 = {beta0:.17g}, l_sub/beta0 = {LSUB / beta0:.10g} m")
        print("Control cases:")
        controls = _madng.report(
            [
                ("0 MV, damap cmap=false, exit t", o["v0_cmapfalse_t"], t_drift, drift),
                ("3 MV, particle, change of pt", o["v3_particle_pt"] - PT0, dpt_ode, ode),
                ("3 MV, damap cmap=false, change of pt", o["v3_cmapfalse_pt"] - PT0, dpt_ode, ode),
            ],
            rtol=0,
            atol=1e-9,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Default C++ damap flow:")
        defect = _madng.report(
            [
                ("0 MV, damap cmap=true, exit t", o["v0_cmaptrue_t"], t_drift, drift),
                ("3 MV, damap cmap=true, change of pt", o["v3_cmaptrue_pt"] - PT0, dpt_ode, ode),
            ],
            rtol=0,
            atol=1e-9,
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

