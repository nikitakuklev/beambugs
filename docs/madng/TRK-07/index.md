---
title: "TRK-07: Thick RF cavities centre the phase of an object owning its own beam with the command beam's velocity"
hide:
  - toc
---

# TRK-07 — Thick RF cavities centre the phase of an object owning its own beam with the command beam's velocity

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_dynmap.mad#L2234-L2266`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2234-L2266)<br>[`madl_dynmap.mad#L2223-L2232`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2223-L2232)<br>[`madl_dynmap.mad#L1526-L1670`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1526-L1670)<br>[`mad_phy_dynmap.rst#L85`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L85)<br>[`mad_cmd_track.rst#L98`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L98)<br>[`mad_val_targeted.rst#L95`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_targeted.rst#L95) |

When `track` carries a particle or damap that owns a beam through a thick `rfcavity`,
`crabcavity` or `rfmultipole`, it centres the RF phase with the velocity of the command beam,
although the object has its own velocity. The phase is wrong by (ωL/2)(1/β₁ − 1/β₀), with ω the
angular frequency over the speed of light, L the length, and β₁ and β₀ the velocities of the
object's beam and of the command beam over the speed of light. For a 1 GeV/c proton in a 2 GeV/c
proton flow, a 1 m, 100 MHz cavity at zero phase gives the synchronous particle 0.1902 of the full
voltage instead of none. Thin elements and objects tracked alone are correct.

Run `python TRK-07.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-07.py"

    [Download TRK-07.py](TRK-07.py)

    ```python
    """TRK-07: Thick RF cavities centre the phase of an object owning its own beam with the command beam's velocity

    When `track` carries a particle or damap that owns a beam through a thick `rfcavity`, `crabcavity`
    or `rfmultipole`, it centres the RF phase with the velocity of the command beam, although the object
    has its own velocity. The phase is wrong by (ωL/2)(1/β₁ − 1/β₀), with ω the angular frequency over
    the speed of light, L the length, and β₁ and β₀ the velocities of the object's beam and of the
    command beam over the speed of light. For a 1 GeV/c proton in a 2 GeV/c proton flow, a 1 m, 100 MHz
    cavity at zero phase gives the synchronous particle 0.1902 of the full voltage instead of none. Thin
    elements and objects tracked alone are correct.

    The script tracks a 1 GeV/c proton that owns its beam inside a 2 GeV/c proton flow through a 1 m,
    100 MHz `rfcavity`, `crabcavity` and `rfmultipole` at zero phase, where the synchronous particle
    gets no net kick by symmetry. The kick is reported in units of qV/(P₀c), at 1 kV. The same object
    tracked alone and thin elements are the control cases, and the wrong kick is compared with the one
    for the phase centred with the command velocity.
    """

    import math
    import sys

    import _madng

    CLIGHT = 299792458.0
    L, FREQ, VOLT = (
        1.0,
        100.0,
        1e-3,
    )  # length [m], frequency [MHz], voltage [MV]: weak, one linear kick

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local rfcavity, crabcavity, rfmultipole in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, MAD.typeid.is_number(v) and v or v:get0()) end
    local cmd, own = beam { particle='proton', pc=2 }, beam { particle='proton', pc=1 }
    out('beta_cmd', cmd.beta) out('beta_own', own.beta)
    local V, f, lag = 1e-3, 100, 0
    for _,l in ipairs{ 0, 1 } do
      local els = {
        rfcavity    = rfcavity    'rf' { at=0, l=l, volt=V, freq=f, lag=lag },
        crabcavity  = crabcavity  'rf' { at=0, l=l, volt=V, freq=f, lag=lag },
        rfmultipole = rfmultipole 'rf' { at=0, l=l, knl={V*1e-3}, pnl={lag+0.25}, freq=f },
      }
      for kind,e in pairs(els) do
        local seq, c = sequence { l=1, refer='entry', e }, kind == 'rfcavity' and 'pt' or 'px'
        local key = kind..(l == 0 and '_thin_' or '_thick_')
        local _, m = track { sequence=seq, beam=own, X0={}, save=false }
        out(key..'alone', m[1][c]*own.pc/(V*1e-3))
        for flow,mo in pairs{ particle=false, damap=1 } do
          local _, m = track { sequence=seq, beam=cmd, X0={ {t=0}, {t=0, beam=own} }, mapdef=mo, save=false }
          out(key..flow, (MAD.typeid.is_number(m[2][c]) and m[2][c] or m[2][c]:get0())*own.pc/(V*1e-3))
        end
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # The reference particle of the own beam sees the phase 2π lag = 0 at the cavity centre, where
        # the field is odd in time: no net kick. With the phase shifted by the command velocity instead,
        # the kick is qV/(P₀c) (sin θ/θ) sin(ε), θ = ωL/(2β_own), ε = (ωL/2)(1/β_own − 1/β_cmd).
        half = math.pi * FREQ * 1e6 * L / CLIGHT
        theta = half / o["beta_own"]
        eps = half * (1 / o["beta_own"] - 1 / o["beta_cmd"])
        wrong = math.sin(theta) / theta * math.sin(eps)
        zero = "2π lag = 0 at the centre"
        print(
            f"beta_own = {o['beta_own']:.6f}, beta_cmd = {o['beta_cmd']:.6f}, phase error {eps:.4f} rad"
        )
        kinds = (("rfcavity", "pt"), ("crabcavity", "px"), ("rfmultipole", "px"))
        print("Control cases, kick in units of qV/(P₀c):")
        controls = _madng.report(
            [
                (f"{kind}, {label}, {c}", o[f"{kind}_{key}"], 0, zero)
                for kind, c in kinds
                for label, key in (
                    ("thick, tracked alone", "thick_alone"),
                    ("thin, own beam", "thin_particle"),
                )
            ],
            rtol=0,
            atol=1e-6,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Thick elements, object with its own beam, kick in units of qV/(P₀c):")
        defect = _madng.report(
            [
                (f"{kind}, {flow}, {c}", o[f"{kind}_thick_{flow}"], 0, zero)
                for kind, c in kinds
                for flow in ("particle", "damap")
            ],
            rtol=0,
            atol=1e-6,
        )
        print("Same kicks against the phase centred with the velocity of the command beam:")
        other = _madng.report(
            [
                (
                    f"{kind}, particle, {c}",
                    o[f"{kind}_thick_particle"],
                    wrong,
                    "(sin θ/θ) sin ε",
                )
                for kind, c in kinds
            ],
            rtol=0,
            atol=1e-6,
        )
        if defect and other:
            sys.exit("The kick is wrong but does not match the command velocity; a different fault.")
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

