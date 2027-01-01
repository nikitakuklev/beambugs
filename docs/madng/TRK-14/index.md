---
title: "TRK-14: Normalized RF multipole (knorm=true) kicks on an object owning its own beam scale with the command momentum"
hide:
  - toc
---

# TRK-14 — Normalized RF multipole (`knorm=true`) kicks on an object owning its own beam scale with the command momentum

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L3298-L3302`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3298-L3302)<br>[`madl_dynmap.mad#L1591-L1595`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1591-L1595)<br>[`madl_dynmap.mad#L1620-L1662`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1620-L1662)<br>[`madl_dynmap.mad#L377-L396`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L377-L396)<br>[`madl_madx.mad#L815`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L815)<br>[`mad_gen_elements.rst#L543-L544`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L543-L544)<br>[`mad_gen_elements.rst#L558`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L558)<br>[`mad_val_targeted.rst#L95`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_targeted.rst#L95) |

With `knorm=true`, the strengths of an `rfmultipole` are normalized to the reference
momentum, but a tracked object that owns a beam is kicked as if they were normalized to the momentum
of the command beam. The kick is wrong by the ratio of the two momenta. A 100 GeV/c proton at x = 1
mm in a 450 GeV/c flow, sent through an RF quadrupole of integrated strength k₁l = 0.01 m⁻¹, gets px
= −4.5×10⁻⁵ instead of −k₁lx = −10⁻⁵. A static `multipole` with the same `knl` gives the correct
kick, and so does the RF multipole when the proton is tracked alone. The flag is on by default for
`rfmultipole` in the MAD-X environment.

Run `python TRK-14.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-14.py"

    [Download TRK-14.py](TRK-14.py)

    ```python
    """TRK-14: Normalized RF multipole (`knorm=true`) kicks on an object owning its own beam scale with the command momentum

    With `knorm=true`, the strengths of an `rfmultipole` are normalized to the reference momentum, but a
    tracked object that owns a beam is kicked as if they were normalized to the momentum of the command
    beam. The kick is wrong by the ratio of the two momenta. A 100 GeV/c proton at x = 1 mm in a 450
    GeV/c flow, sent through an RF quadrupole of integrated strength k₁l = 0.01 m⁻¹, gets px = −4.5×10⁻⁵
    instead of −k₁lx = −10⁻⁵. A static `multipole` with the same `knl` gives the correct kick, and so
    does the RF multipole when the proton is tracked alone. The flag is on by default for `rfmultipole`
    in the MAD-X environment.

    The script tracks a 100 GeV/c proton that owns its beam inside a 450 GeV/c proton flow through a
    thin `rfmultipole` with a normalized quadrupole strength at zero phase, where it equals the static
    multipole. It uses `knorm=true` and the `rfmultipole` of the MAD-X environment. A static
    `multipole`, physical strengths, the proton tracked alone and the particle of the command beam are
    the control cases.
    """

    import sys

    import _madng

    K1L, X = 0.01, 1e-3  # integrated normalized gradient [1/m] and x [m]

    SCRIPT = r"""
    local beam, sequence, track, MADX in MAD
    local multipole, rfmultipole in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, MAD.typeid.is_number(v) and v or v:get0()) end
    local cmd, own = beam { particle='proton', pc=450 }, beam { particle='proton', pc=100 }
    local els = {
      multipole = multipole        'm' { at=0, knl={0, 0.01} },
      physical  = rfmultipole      'm' { at=0, knl={0, 0.01*own.pc}, pnl={0, 0}, freq=400 },
      knorm     = rfmultipole      'm' { at=0, knl={0, 0.01}, pnl={0, 0}, freq=400, knorm=true },
      madx      = MADX.rfmultipole 'm' { at=0, knl={0, 0.01}, pnl={0, 0}, freq=400 },
    }
    for name,e in pairs(els) do
      local seq = sequence { l=1, refer='entry', e }
      local _, m = track { sequence=seq, beam=own, X0={x=1e-3}, save=false }
      out(name..'_alone', m[1].px)
      for flow,mo in pairs{ particle=false, damap=1 } do
        local _, m = track { sequence=seq, beam=cmd, X0={ {x=1e-3}, {x=1e-3, beam=own} }, mapdef=mo, save=false }
        out(name..'_cmd_'..flow, m[1].px) out(name..'_own_'..flow, m[2].px)
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # At t = 0 and zero phases the RF multipole is the static multipole: px = −q k1l x, with k1l
        # normalized to the momentum of the object, whatever that momentum is.
        ref, how = -K1L * X, "−q k1l x"
        print("proton of 100 GeV/c with its own beam, command beam of 450 GeV/c")
        print("Control cases, px:")
        controls = _madng.report(
            [
                ("static multipole, own beam", o["multipole_own_particle"], ref, how),
                (
                    "rfmultipole, physical knl, own beam",
                    o["physical_own_particle"],
                    ref,
                    how,
                ),
                ("rfmultipole knorm=true, tracked alone", o["knorm_alone"], ref, how),
                ("rfmultipole knorm=true, command beam", o["knorm_cmd_particle"], ref, how),
            ],
            rtol=1e-12,
            atol=0,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Normalized RF multipole, object with its own beam, px:")
        defect = _madng.report(
            [
                ("rfmultipole knorm=true, particle", o["knorm_own_particle"], ref, how),
                ("rfmultipole knorm=true, damap", o["knorm_own_damap"], ref, how),
                ("MADX.rfmultipole, particle", o["madx_own_particle"], ref, how),
            ],
            rtol=1e-12,
            atol=0,
        )
        print(
            f"observed/expected = {o['knorm_own_particle'] / ref:.10g}, ratio of the momenta = {450 / 100:g}"
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

