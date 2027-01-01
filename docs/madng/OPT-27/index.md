---
title: "OPT-27: twiss{dpder=true} converts rows after changenrj with the initial β₀ instead of the local reference speed"
hide:
  - toc
---

# OPT-27 — `twiss{dpder=true}` converts rows after `changenrj` with the initial β₀ instead of the local reference speed

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_gphys.mad#L1394-L1398`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1394-L1398)<br>[`madl_gphys.mad#L1409-L1412`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1409-L1412)<br>[`madl_track.mad#L215-L224`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L215-L224)<br>[`mad_mod_gphys.rst#L167`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L167)<br>[`mad_cmd_twiss.rst#L499`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L499) |

With `dpder=true`, `twiss` converts its table from derivatives per energy deviation
`pt` to derivatives per relative momentum deviation δ, using the particle speed β (in units of c).
After a `changenrj` patch, which changes the reference energy, β is computed from the new `pt` but
with the initial reference speed β₀. For protons accelerated from 1.2 to 1.3 GeV (total energy) by a
cavity followed by the patch, the rms bunch length `sigt` is 1.278 mm instead of 1.418 mm and the
dispersion `dx` is 0.7498 m instead of 0.8325 m from analytic scaling, both 9.932 % too small. The
table per `pt` is correct, as is the conversion on the same line without the patch.

Run `python OPT-27.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-27.py"

    [Download OPT-27.py](OPT-27.py)

    ```python
    """OPT-27: `twiss{dpder=true}` converts rows after `changenrj` with the initial β₀ instead of the local reference speed

    With `dpder=true`, `twiss` converts its table from derivatives per energy deviation `pt` to
    derivatives per relative momentum deviation δ, using the particle speed β (in units of c). After a
    `changenrj` patch, which changes the reference energy, β is computed from the new `pt` but with the
    initial reference speed β₀. For protons accelerated from 1.2 to 1.3 GeV (total energy) by a cavity
    followed by the patch, the rms bunch length `sigt` is 1.278 mm instead of 1.418 mm and the
    dispersion `dx` is 0.7498 m instead of 0.8325 m from analytic scaling, both 9.932 % too small. The
    table per `pt` is correct, as is the conversion on the same line without the patch.

    The script accelerates protons from 1.2 to 1.3 GeV in a thin cavity on crest and compares `twiss`
    with and without `dpder=true`, with the reference energy unchanged and with a `changenrj` patch that
    brings it to 1.3 GeV. The expected values are analytic, with the velocity of the particle at 1.3 GeV
    in both cases. The controls are the tables per `pt`, and the conversion with the reference energy
    unchanged.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    E0, GAIN = 1.2, 0.1  # total energy at the entrance and gain in the cavity [GeV]
    BETA11, BETA33, DX = 5.0, 2.0, 1.0  # initial optics [m]
    EX, ET = 1e-6, 2e-6  # emittances of the modes 1 and 3 [m]

    SCRIPT = r"""
    local sequence, beam, beta0, twiss in MAD
    local rfcavity, changenrj, marker in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=1.2, ex=1e-6, ey=1e-6, et=2e-6 }
    printf("mass = %.17g\n", bm.mass)
    for key,dnrj in pairs{ fixed=0, updated=.1 } do -- thin cavity on crest, then the reference energy
      local seq = sequence { l=1, refer='entry', beam=bm, rfcavity 'rf' { at=0, volt=100, freq=200, lag=.25 },
        changenrj 'c' { at=0, dnrj=dnrj }, marker 'm' { at=0 } }
      for tag,dpder in pairs{ pt=false, delta=true } do
        local tw = twiss { sequence=seq, X0=beta0 { rank=6, beta11=5, beta22=5, beta33=2, dx=1 },
                           beamsize=true, dpder=dpder, info=0 }
        for _,k in ipairs{'pt', 'dx', 'sigt', 'sigpt'} do
          printf("%s_%s_%s = %.17g\n", key, tag, k, tw.m[k])
        end
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        p0, p1 = (math.sqrt(e * e - o["mass"] ** 2) for e in (E0, E0 + GAIN))
        beta0, beta1 = p0 / E0, p1 / (E0 + GAIN)
        print(f"velocity of the closed orbit: {beta0:.6g} before, {beta1:.6g} after the cavity")
        # On crest the cavity adds the same energy to every particle: the energy spread, the times and
        # the positions are unchanged. t also depends on px through the entrance dispersion.
        sigma_t = math.sqrt(BETA33 * ET + DX**2 * EX / BETA11)
        sigma_pt = math.sqrt(ET / BETA33)

        def cases(key: str, tag: str, pref: float) -> list[tuple[str, float, float, str]]:
            # pt = ΔE/P_ref c, dpt/dδ = β of the orbit. Per δ: dx·β, sigma_t·β (length), sigma_pt/β.
            b = beta1 if tag == "delta" else 1.0
            name = f"{key} reference, per {'δ' if tag == 'delta' else 'pt'}"
            why = "analytic, β of the orbit" if tag == "delta" else "analytic"
            return [
                (f"{name}, dx [m]", o[f"{key}_{tag}_dx"], DX * pref / p0 * b, why),
                (f"{name}, sigt [m]", o[f"{key}_{tag}_sigt"], sigma_t * b, why),
                (f"{name}, sigpt", o[f"{key}_{tag}_sigpt"], sigma_pt * p0 / pref / b, why),
            ]

        print("Control cases:")
        controls = cases("fixed", "pt", p0) + cases("fixed", "delta", p0) + cases("updated", "pt", p1)
        controls.append(("updated reference, pt", o["updated_pt_pt"], 0, "E equal to the reference"))
        if _madng.report(controls, rtol=1e-10, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Rows after the change of the reference energy, dpder=true:")
        defect = _madng.report(cases("updated", "delta", p1), rtol=1e-10, atol=0)
        print(f"factor applied to sigt: {o['updated_delta_sigt'] / o['updated_pt_sigt']:.6g}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">sigt and dx in the 4D optics of a ring</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">sigt, sigpt, dx and beta33 in the 6D optics of an accelerating line</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

