---
title: "TRK-25: Backward tracking takes the rfdf phase of a thick cavity at the wrong face"
hide:
  - toc
---

# TRK-25 — Backward tracking takes the `rfdf` phase of a thick cavity at the wrong face

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L3280`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3280)<br>[`madl_sequence.mad#L1848-L1859`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1848-L1859)<br>[`madl_dynmap.mad#L1543-L1545`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1543-L1545)<br>[`mad_dynmap.cpp#L1457-L1459`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1457-L1459)<br>[`madl_dynmap.mad#L1583-L1585`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1583-L1585)<br>[`mad_dynmap.cpp#L1485-L1487`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1485-L1487)<br>[`madl_dynmap.mad#L2981-L2983`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2981-L2983)<br>[`mad_phy_dynmap.rst#L85`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L85)<br>[`mad_val_dircharge.rst#L36`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_dircharge.rst#L36) |

When a thick RF cavity is tracked backward, the relative frequency shift `rfdf` of a
particle is converted to a phase at the exit face of the cavity instead of the entrance face. The
phase is then wrong by ω·rfdf·l/β₀ (ω the angular RF frequency over c, l the cavity length, β₀ the
reference velocity over c), and backward tracking does not undo forward tracking. For 3 GeV protons
through a 0.4 m, 6 MV, 352 MHz cavity with `rfdf=1e-3`, the change of the energy deviation `pt` is
−6.519×10⁻⁴ instead of −6.482×10⁻⁴, the result of an integration of the longitudinal motion. Thin
cavities, forward tracking and `rfdf=0` are correct.

Run `python TRK-25.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-25.py"

    [Download TRK-25.py](TRK-25.py)

    ```python
    """TRK-25: Backward tracking takes the `rfdf` phase of a thick cavity at the wrong face

    When a thick RF cavity is tracked backward, the relative frequency shift `rfdf` of a particle is
    converted to a phase at the exit face of the cavity instead of the entrance face. The phase is then
    wrong by ω·rfdf·l/β₀ (ω the angular RF frequency over c, l the cavity length, β₀ the reference
    velocity over c), and backward tracking does not undo forward tracking. For 3 GeV protons through a
    0.4 m, 6 MV, 352 MHz cavity with `rfdf=1e-3`, the change of the energy deviation `pt` is −6.519×10⁻⁴
    instead of −6.482×10⁻⁴, the result of an integration of the longitudinal motion. Thin cavities,
    forward tracking and `rfdf=0` are correct.

    The script tracks a particle and a damap forward and backward through a line with one cavity, thin
    or 0.4 m long, for three values of `rfdf`. The expected change of `pt` comes from a DOP853
    integration of the longitudinal motion with the absolute RF phase, from the same start in both
    directions. The thin cavity, forward tracking and `rfdf=0` are the control cases.
    """

    import math
    import sys

    import _madng
    from scipy.integrate import solve_ivp

    CLIGHT = 299792458.0
    # Sequence length [m], cavity centre and length [m], voltage [MV], frequency [MHz], lag [turns].
    LSEQ, CENTRE, LCAV, VOLT, FREQ, LAG = 4.0, 2.0, 0.4, 6.0, 352.0, 0.08
    T0, PT0 = 3e-3, 2e-3  # start t [m] and pt, forward and backward

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local rfcavity in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    printf("beta = %.17g\npc = %.17g\n", b.beta, b.pc)
    for lname,l in pairs{ thin=0, thick=0.4 } do
      local seq = sequence { l=4, refer='centre', rfcavity 'c' { at=2, l=l, volt=6, freq=352, lag=0.08, method=8,
                                                         nslice=10 } }
      for dname,dir in pairs{ fwd=1, bwd=-1 } do for i,df in ipairs{ 0, 1e-4, 1e-3 } do
        local X0 = { t=3e-3, pt=2e-3, rfdf=df }
        -- s0 is the position of the start: 0 forward, the end of the sequence backward
        local run = \mo, cmap -> track { sequence=seq, beam=b, X0=X0, dir=dir, s0=dir < 0 and 4 or 0,
                                         mapdef=mo, cmap=cmap, save=false }
        local _, p = run(false)
        local _, m = run(1, true)
        local key = lname..'_'..dname..'_'..i
        printf("%s_particle = %.17g\n%s_cpp = %.17g\n", key, p[1].pt, key, m[1].pt:get0())
      end end
    end
    """


    def exit_pt(beta: float, pc: float, length: float, rfdf: float, sign: int) -> float:
        """pt at the end of the line, forward (sign 1) or backward (−1), from the longitudinal motion.

        dt/ds = 1/β₀ − (1/β₀ + pt)/pz and dpt/ds = (qV/(P₀c l)) sin φ, with the phase of the manual:
        φ = 2π lag − ω s_c/β₀ + ω(1 + rfdf)(s/β₀ − t), ω = 2πf/c. The field has the frequency f(1 + rfdf) from
        s = 0, and the reference particle sees 2π lag at the centre s_c for rfdf = 0.
        """
        w, kick = 2 * math.pi * FREQ * 1e6 / CLIGHT, VOLT * 1e-3 / pc

        def slip(pt):
            return 1 / beta - (1 / beta + pt) / math.sqrt(1 + 2 * pt / beta + pt * pt)

        def phase(s, t):
            return 2 * math.pi * LAG - w * CENTRE / beta + w * (1 + rfdf) * (s / beta - t)

        s_in, s_out = CENTRE - sign * length / 2, CENTRE + sign * length / 2
        t = T0 + slip(PT0) * (s_in - (0 if sign == 1 else LSEQ))
        if length == 0:
            return PT0 + sign * kick * math.sin(phase(CENTRE, t))
        end = solve_ivp(
            lambda s, z: [slip(z[1]), kick / length * math.sin(phase(s, z[0]))],
            (s_in, s_out),
            [t, PT0],
            method="DOP853",
            rtol=1e-13,
            atol=1e-17,
        ).y[:, -1]
        return float(end[1])


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        ode = {"thin": "kick at the centre", "thick": "longitudinal motion, DOP853"}

        def cases(shape, way, i):
            rfdf, length = (0, 1e-4, 1e-3)[i - 1], LCAV if shape == "thick" else 0.0
            ref = exit_pt(o["beta"], o["pc"], length, rfdf, 1 if way == "fwd" else -1)
            label = f"{shape} cavity, {'forward' if way == 'fwd' else 'backward'}, rfdf={rfdf:g}"
            # The change of pt over the line, so that the printed digits show the kick.
            return [
                (
                    f"{label}, change of pt, {text}",
                    o[f"{shape}_{way}_{i}_{flow}"] - PT0,
                    ref - PT0,
                    ode[shape],
                )
                for flow, text in (("particle", "particle"), ("cpp", "C++ damap"))
            ]

        print("Control cases:")
        controls = [c for way in ("fwd", "bwd") for i in (1, 3) for c in cases("thin", way, i)]
        controls += [c for i in (1, 2, 3) for c in cases("thick", "fwd", i)] + cases("thick", "bwd", 1)
        if _madng.report(controls, rtol=0, atol=1e-13):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        # ω rfdf l/β₀: phase between the two faces of the cavity for the frequency shift f rfdf.
        dphi = 2 * math.pi * FREQ * 1e6 / CLIGHT * 1e-3 * LCAV / o["beta"]
        print(
            f"Thick cavity backward (at rfdf=1e-3 the phase ω rfdf l/β₀ between its faces is {dphi:.3e} rad):"
        )
        _madng.verdict(
            _madng.report(cases("thick", "bwd", 2) + cases("thick", "bwd", 3), rtol=0, atol=1e-13)
        )


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

