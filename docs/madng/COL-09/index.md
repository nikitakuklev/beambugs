---
title: "COL-09: Single-pass radiation applies the entry half-kick of each wiggler pole with the previous pole's field"
hide:
  - toc
---

# COL-09 — Single-pass radiation applies the entry half-kick of each `wiggler` pole with the previous pole's field

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [inter of track_wiggler, src/madl_etrck.mad:3060–3092](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3060-L3092)<br>[track, src/madl_track.mad:634–639](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L634-L639)<br>[M.srad_damp, src/madl_synrad.mad:798–830](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L798-L830)<br>[computed from the field seen by the particle, refman/source/mad_phy_radiation.rst:10](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L10)<br>[backward tracking, refman/source/mad_phy_radiation.rst:25](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L25)<br>[wpole weights, refman/source/mad_gen_elements.rst:606–607](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L606-L607) |

With single-pass radiation (`radiate='damping'`, `'quantum'` or `'photon'`), a `wiggler` loses energy in half-kicks at both ends of each slice. At the boundary between two poles, both half-kicks use the field of the pole just passed, although the second belongs to the next pole. The errors cancel in the total loss when both end ramps are equal, as by default, but not otherwise. For 3 GeV electrons in a four-pole, 1.5 T wiggler with pole weights `wpole` = {0.25, 0.5, 0.75, 1}, the loss in units of a full pole is 1.406 with one slice per pole and 1.758 with four, instead of 1.875, the sum of the squared weights. The double-pass `'+'` modes give the right energy loss.

Run `python COL-09.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-09.py"

    [Download COL-09.py](COL-09.py)

    ```python
    """COL-09: Single-pass radiation applies the entry half-kick of each `wiggler` pole with the previous pole's field

    With single-pass radiation (`radiate='damping'`, `'quantum'` or `'photon'`), a `wiggler` loses
    energy in half-kicks at both ends of each slice. At the boundary between two poles, both half-kicks
    use the field of the pole just passed, although the second belongs to the next pole. The errors
    cancel in the total loss when both end ramps are equal, as by default, but not otherwise. For 3 GeV
    electrons in a four-pole, 1.5 T wiggler with pole weights `wpole` = {0.25, 0.5, 0.75, 1}, the loss
    in units of a full pole is 1.406 with one slice per pole and 1.758 with four, instead of 1.875, the
    sum of the squared weights. The double-pass `'+'` modes give the right energy loss.

    The script tracks an electron through the wiggler with one and four slices per pole and divides its
    energy loss by the Liénard loss of one full pole. The expected ratio is the sum of the squared pole
    weights. The controls are the same wiggler with `'damping+'` and `'quantum+'`, and a wiggler with
    equal end ramps. The loss with `'quantum'` is the mean over 50000 electrons with a fixed seed.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    # CODATA 2018 as in MAD-NG: classical electron radius [m] and electron mass [GeV].
    R_E, M_E = 2.8179403262e-15, 0.51099895000e-3
    # Electron energy [GeV], wiggler length [m], poles and kick of a full pole [rad]: 1.5 T at 3 GeV.
    ENERGY, LENGTH, NPOLE, HKICK = 3.0, 0.2, 4, 7.5e-3
    RAMPED, SYMMETRIC = (0.25, 0.5, 0.75, 1.0), (0.25, 1.0, 1.0, 0.25)

    SCRIPT = f"""
    local beam, sequence, track in MAD
    local wiggler in MAD.element
    local printf in MAD.utility
    local bm = beam {{ particle='electron', energy={ENERGY!r} }}
    local function loss (key, wpole, rad, nslice, npar)
      -- fringe=0: no pole-face focusing, the orbit stays in the plane and the loss depends on k0 alone
      local seq = sequence {{ l={LENGTH!r}, refer='entry', wiggler 'w' {{ at=0, l={LENGTH!r}, npole={NPOLE},
                             hkick={HKICK!r}, wpole=wpole, fringe=0 }} }}
      MAD.gmath.randseed(1)
      local X0 = {{}} ; for i=1,npar do X0[i] = {{x=0}} end
      local _, m = track {{ sequence=seq, beam=bm, X0=X0, radiate=rad, nslice=nslice, aper=false,
                           save=false }}
      local sum = 0 ; for i=1,m.npar do sum = sum - m[i].pt end
      printf("%s = %.17g\\n", key, sum/m.npar)
    end
    local ramped, symmetric = {{0.25, 0.5, 0.75, 1}}, {{0.25}}
    for _,n in ipairs{{1, 4}} do
      loss('single_'..n, ramped, 'damping', n, 1)
      loss('double_'..n, ramped, 'damping+', n, 1)
      loss('sym_'..n, symmetric, 'damping', n, 1)
    end
    loss('quantum', ramped, 'quantum', 1, 50000)
    loss('quantumP', ramped, 'quantum+', 1, 50000)
    """


    def full_pole_loss() -> float:
        """Liénard loss −Δpt = (2/3) r_e β² γ³ k₀² l of one pole of weight 1, k₀ = hkick/l."""
        gamma, pole = ENERGY / M_E, LENGTH / NPOLE
        return 2 / 3 * R_E * (1 - gamma**-2) * gamma**3 * HKICK**2 / pole


    def main() -> None:
        print(_madng.mad_version())
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        unit = full_pole_loss()
        print(f"Loss of one full pole: -Δpt = {unit:.6g}")
        ratio = {key: value / unit for key, value in got.items()}
        ramped, symmetric = (math.fsum(w * w for w in ws) for ws in (RAMPED, SYMMETRIC))
        why = "sum of the squared pole weights"
        print("Controls, loss in units of one full pole:")
        off = _madng.report(
            [
                ("'damping+', ramped wiggler, 1 slice per pole", ratio["double_1"], ramped, why),
                ("'damping+', ramped wiggler, 4 slices per pole", ratio["double_4"], ramped, why),
                ("'damping', same ramp at both ends, 1 slice", ratio["sym_1"], symmetric, why),
                ("'damping', same ramp at both ends, 4 slices", ratio["sym_4"], symmetric, why),
            ],
            rtol=1e-4,
            atol=0,
        )
        # Mean of 50000 electrons: statistical error about 2 % of the loss.
        off |= _madng.report(
            [("'quantum+', ramped wiggler, 1 slice", ratio["quantumP"], ramped, why)], rtol=0.1, atol=0
        )
        if off:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Ramped wiggler with the single-pass modes:")
        defect = _madng.report(
            [
                ("'damping', ramped wiggler, 1 slice per pole", ratio["single_1"], ramped, why),
                ("'damping', ramped wiggler, 4 slices per pole", ratio["single_4"], ramped, why),
            ],
            rtol=1e-4,
            atol=0,
        )
        defect |= _madng.report(
            [("'quantum', ramped wiggler, 1 slice", ratio["quantum"], ramped, why)], rtol=0.1, atol=0
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

