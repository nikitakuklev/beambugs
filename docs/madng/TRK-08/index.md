---
title: "TRK-08: slink after changenrj restores the initial reference beam without rebasing particle momenta"
hide:
  - toc
---

# TRK-08 — `slink` after `changenrj` restores the initial reference beam without rebasing particle momenta

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L1131-L1139`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1131-L1139)<br>[`madl_track.mad#L296-L317`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L296-L317)<br>[`madl_dynmap.mad#L405-L430`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L405-L430)<br>[`mad_gen_elements.rst#L811-L814`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L811-L814)<br>[`mad_val_symplectic.rst#L94`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_symplectic.rst#L94)<br>[`mad_gen_elements.rst#L750-L765`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L750-L765) |

An `slink` that follows a `changenrj` continues `track` in the next sequence with the
initial reference beam, but leaves the transverse momenta `px`, `py` and energy deviation `pt` of
particles and damaps scaled to the changed one. Their physical energy and momentum jump at the link,
where no force acts. For 1 GeV/c protons, `changenrj{dnrj=0.5}` and an `slink` to a 2 m drift turn
a particle energy of 1.371 GeV into 1.062 GeV and a horizontal momentum of 1 MeV/c into 0.6177
MeV/c, and the time of flight through the drift, times c, is 4.263 m instead of 2.743 m. Energy and
momentum are constant without fields, and the same elements in one sequence conserve them.

Run `python TRK-08.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-08.py"

    [Download TRK-08.py](TRK-08.py)

    ```python
    """TRK-08: `slink` after `changenrj` restores the initial reference beam without rebasing particle momenta

    An `slink` that follows a `changenrj` continues `track` in the next sequence with the initial
    reference beam, but leaves the transverse momenta `px`, `py` and energy deviation `pt` of particles
    and damaps scaled to the changed one. Their physical energy and momentum jump at the link, where no
    force acts. For 1 GeV/c protons, `changenrj{dnrj=0.5}` and an `slink` to a 2 m drift turn a
    particle energy of 1.371 GeV into 1.062 GeV and a horizontal momentum of 1 MeV/c into 0.6177 MeV/c,
    and the time of flight through the drift, times c, is 4.263 m instead of 2.743 m. Energy and
    momentum are constant without fields, and the same elements in one sequence conserve them.

    The script tracks a 1 GeV/c proton with px = 10⁻³ through `changenrj{dnrj=0.5}`, an `slink` and a 2
    m drift, as a particle and as a damap, with `totalpath=true` so that `t` does not depend on the
    reference beam. It converts the exit coordinates to energy, momentum, position and time of flight,
    which must follow free flight. The same elements in one sequence, and the link with `dnrj=0`, are
    the control cases.
    """

    import math
    import sys

    import _madng

    L, PC0, DNRJ, PX0 = 2.0, 1.0, 0.5, 1e-3  # drift [m], beam pc and dnrj [GeV], initial px

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local drift, changenrj, slink in MAD.element
    local printf in MAD.utility
    local val = \v -> MAD.typeid.is_number(v) and v or v:get0()
    local function out (k, v) printf("%s = %.17g\n", k, val(v)) end
    local b = beam { particle='proton', pc=1 }
    out('mass', b.mass)
    local tail = drift 'tail' { at=0, l=2 }
    for flow,mo in pairs{ particle=false, damap=1 } do -- damap: C++ maps
      for layout,dn in pairs{ inline=0.5, same=0, linked=0.5 } do
        local patch, seq = changenrj 'patch' { at=0, dnrj=dn }
        if layout == 'inline' then
          seq = sequence 'line' { l=2, refer='entry', patch, tail }
        else
          local target = sequence 'target' { l=2, refer='entry', tail }
          seq = sequence 'start' { l=0, refer='entry', patch, slink 'jump' { at=0, sequence=target } }
        end
        -- totalpath: t = -cT, the time of flight, does not depend on the reference beam
        local _, m = track { sequence=seq, beam=b, X0={px=1e-3}, totalpath=true, save=false,
                             mapdef=mo }
        local k, p, r = layout..'_'..flow..'_', m[1], m.beam
        out(k..'E', r.energy + val(p.pt)*r.pc) out(k..'Px', val(p.px)*r.pc)
        out(k..'x', p.x) out(k..'cT', -val(p.t))
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # No field anywhere: the energy E and Px of the particle are constant, whatever the reference
        # beam, and the 2 m drift gives x = L Px/Pz and cT = L E/(Pz c).
        m, px = o["mass"], PX0 * PC0
        energy = math.hypot(PC0, m)
        pz = math.sqrt(PC0**2 - px**2)
        ref = {
            "E": (energy, "GeV", "constant without field"),
            "Px": (px, "GeV/c", "constant without field"),
            "x": (L * px / pz, "m", "L Px/Pz"),
            "cT": (L * energy / pz, "m", "L E/(Pz c)"),
        }

        def cases(layout, label):
            return [
                (
                    f"{label}, {flow}, {q} [{ref[q][1]}]",
                    o[f"{layout}_{flow}_{q}"],
                    ref[q][0],
                    ref[q][2],
                )
                for flow in ("particle", "damap")
                for q in ref
            ]

        print("Control cases:")
        controls = _madng.report(
            cases("inline", "changenrj, same sequence") + cases("same", "dnrj=0, slink"),
            rtol=0,
            atol=1e-12,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("changenrj, then slink:")
        _madng.verdict(_madng.report(cases("linked", "changenrj, slink"), rtol=0, atol=1e-12))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

