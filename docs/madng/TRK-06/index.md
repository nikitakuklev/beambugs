---
title: "TRK-06: Thick elseparator tracks objects owning their own beam (including emitted photons) with the command beam"
hide:
  - toc
---

# TRK-06 — Thick `elseparator` tracks objects owning their own beam (including emitted photons) with the command beam

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_dynmap.mad#L1462-L1491`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1462-L1491)<br>[`madl_track.mad#L757-L762`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L757-L762)<br>[`madl_dynmap.mad#L1496-L1515`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1496-L1515)<br>[`madl_synrad.mad#L87-L107`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L87-L107)<br>[`madl_dynmap.mad#L377-L403`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L377-L403)<br>[`mad_cmd_track.rst#L98`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L98)<br>[`mad_val_targeted.rst#L95`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_targeted.rst#L95) |

When `track` carries an object that owns a beam, set as `beam` in `X0` or created for a
photon emitted with `radiate='photon'`, a thick `elseparator` deflects it with the charge, momentum
and velocity of the command beam. A positron or a photon tracked among 3 GeV electrons through a 1 m
separator of 5 MV/m gets the electron kick of −1.667 mrad. The exact map of the uniform field gives
+1.667 mrad for the positron and no kick for the photon, and `track` returns these values when it
tracks each of them alone. Photons emitted in a bend upstream are deflected in the same way. Thin
separators use the beam of the object and are correct.

Run `python TRK-06.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-06.py"

    [Download TRK-06.py](TRK-06.py)

    ```python
    """TRK-06: Thick `elseparator` tracks objects owning their own beam (including emitted photons) with the command beam

    When `track` carries an object that owns a beam, set as `beam` in `X0` or created for a photon
    emitted with `radiate='photon'`, a thick `elseparator` deflects it with the charge, momentum and
    velocity of the command beam. A positron or a photon tracked among 3 GeV electrons through a 1 m
    separator of 5 MV/m gets the electron kick of −1.667 mrad. The exact map of the uniform field gives
    +1.667 mrad for the positron and no kick for the photon, and `track` returns these values when it
    tracks each of them alone. Photons emitted in a bend upstream are deflected in the same way. Thin
    separators use the beam of the object and are correct.

    The script tracks an electron command beam with a positron or a photon that owns its beam, as
    particles and as damaps, through a 1 m, 5 MV/m vertical separator. It also emits photons in a
    horizontal bend and sends them through the separator. The expected kick is the closed form for a
    uniform field. The same objects tracked alone, a thin separator and the emitted photons with the
    field off are the control cases.
    """

    import math
    import sys

    import _madng

    EY, L = 5e-3, 1.0  # field [GV/m] and length [m] of the separator

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local sbend, elseparator in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, MAD.typeid.is_number(v) and v or v:get0()) end
    local ele = beam { particle='electron', energy=3 }
    local own = { positron = beam { particle='positron', energy=3 },
                  photon   = beam { particle='photon', energy=1e-6 } }
    out('pc', ele.pc) out('beta', ele.beta)
    local seps = { thick = elseparator 'sep' { at=0, l=1, ey=5 }, thin = elseparator 'sep' { at=0, eyl=5 } }
    for kind,sep in pairs(seps) do
      local seq = sequence { l=1, refer='entry', sep }
      local _, e = track { sequence=seq, beam=ele, X0={}, save=false }
      out(kind..'_electron', e[1].py)
      for name,b in pairs(own) do
        local _, s = track { sequence=seq, beam=b, X0={}, save=false }
        out(kind..'_'..name..'_alone', s[1].py)
        for flow,mo in pairs{ particle=false, damap=1 } do
          local _, m = track { sequence=seq, beam=ele, X0={ {y=0}, {y=0, beam=b} }, mapdef=mo, save=false }
          out(kind..'_'..name..'_'..flow, m[2].py)
        end
      end
    end
    -- photons emitted in a horizontal bend by an electron in its plane, then the separator off and on
    for state,ey in pairs{ off=0, on=5 } do
      MAD.gmath.randseed(37)
      local seq = sequence { l=3, refer='entry', sbend 'b' { at=0, l=2, angle=0.1, fringe=0 },
                             elseparator 'sep' { at=2, l=1, ey=ey } }
      local _, m = track { sequence=seq, beam=ele, X0={}, radiate='photon', save=false }
      local n, py = 0, 0
      for i=1,m.npar do
        if m[i].beam and m[i].beam.particle == 'photon' then
          n = n+1 ; if math.abs(m[i].py) > math.abs(py) then py = m[i].py end
        end
      end
      out('emitted_'..state..'_n', n) out('emitted_'..state..'_py', py)
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # From the origin with zero transverse momenta, pz is constant and the uniform field gives
        # py = sinh(q Ey L/(P₀c))/β₀ exactly (thick); the thin kick is q Ey L/(P₀c β₀).
        kick = EY * L / o["pc"]
        thick, thin = math.sinh(kick) / o["beta"], kick / o["beta"]
        exact, none = "sinh(q Ey L/P₀c)/β₀", "no charge"
        n = int(o["emitted_on_n"])
        if n == 0 or n != o["emitted_off_n"]:
            sys.exit("The bend emitted no photons, or a different number with the field on and off.")
        print(f"electron command beam of 3 GeV, {EY * 1e3:g} MV/m over {L:g} m, {n} emitted photons")
        print("Control cases, py:")
        controls = _madng.report(
            [
                ("command electron, thick", o["thick_electron"], -thick, exact),
                ("positron tracked alone, thick", o["thick_positron_alone"], thick, exact),
                ("photon tracked alone, thick", o["thick_photon_alone"], 0, none),
                (
                    "positron with its own beam, thin",
                    o["thin_positron_particle"],
                    thin,
                    "q Ey L/(P₀c β₀)",
                ),
                ("photon with its own beam, thin", o["thin_photon_particle"], 0, none),
                (
                    "emitted photons, field off, largest |py|",
                    o["emitted_off_py"],
                    0,
                    "emitted in the plane",
                ),
            ],
            rtol=1e-12,
            atol=1e-16,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Objects with their own beam in the thick separator, py:")
        defect = _madng.report(
            [
                ("positron, particle", o["thick_positron_particle"], thick, exact),
                ("positron, damap", o["thick_positron_damap"], thick, exact),
                ("photon, particle", o["thick_photon_particle"], 0, none),
                ("photon, damap", o["thick_photon_damap"], 0, none),
                ("emitted photons, field on, largest |py|", o["emitted_on_py"], 0, none),
            ],
            rtol=1e-12,
            atol=1e-16,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

