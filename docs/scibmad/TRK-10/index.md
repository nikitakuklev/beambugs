---
title: "TRK-10: SaganCavity silently ignores EMFieldParams"
hide:
  - toc
---

# TRK-10 — `SaganCavity` silently ignores `EMFieldParams`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-05 on BeamTracking release [v0.10.4](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.10.4) (`6a11a33`) |
| Source | [ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:29–39](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L29-L39)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:139–318](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L139-L318)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:357–366](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L357-L366)<br>[ext/BeamTrackingBeamlinesExt/rungekutta.jl:16–21](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/rungekutta.jl#L16-L21)<br>[ext/BeamTrackingBeamlinesExt/rungekutta.jl:70](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/rungekutta.jl#L70)<br>[src/misc.jl:147–169](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/misc.jl#L147-L169)<br>[src/element.jl:12](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/element.jl#L12)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:263](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L263)<br>[ext/BeamTrackingBeamlinesExt/rungekutta.jl:39–51](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/rungekutta.jl#L39-L51) |

Tracking an RF cavity with `SaganCavity` silently omits a field that the same element carries in `EMFieldParams`. The field-definition contract and an independent Lorentz-impulse calculation require its force; the other tracking methods that cannot integrate such a field raise an error instead. A proton with reference momentum p₀c = 2mc², twice its rest energy, crossing on axis a 1.000 m, 1.000 kV, 100.0 MHz cavity that also carries a uniform vertical field of 0.01000 T exits with normalized horizontal momentum 0 instead of −1.598 × 10⁻³.

Run `julia TRK-10.jl`.

??? example "Reproducer: TRK-10.jl"

    [Download TRK-10.jl](TRK-10.jl)

    ```julia
    # TRK-10: `SaganCavity` silently ignores `EMFieldParams`
    #
    # Tracking an RF cavity with `SaganCavity` silently omits a field that the same element carries in
    # `EMFieldParams`. The field-definition contract and an independent Lorentz-impulse calculation
    # require its force; the other tracking methods that cannot integrate such a field raise an error
    # instead. A proton with reference momentum p₀c = 2mc², twice its rest energy, crossing on axis a
    # 1.000 m, 1.000 kV, 100.0 MHz cavity that also carries a uniform vertical field of 0.01000 T exits
    # with normalized horizontal momentum 0 instead of −1.598 × 10⁻³.
    #
    # The script tracks a proton with p₀c = 2mc² on axis through 1 m elements whose `em_field` is a
    # uniform vertical field B_y = 0.01 T, and compares the exit horizontal momentum with the impulse
    # −B_y·L/R, where R is the magnetic rigidity; an error is also accepted. `RK4` (50 steps) is the
    # control that integrates the field. Every other general method (`DriftKick`, `MatrixKick`,
    # `BendKick`, `SolenoidKick`, `Exact`, `Implicit`) must raise or apply it. A 1 kV, 100 MHz cavity
    # with the same field is tracked with `SaganCavity`, with and without the field: identical results
    # show the omission.
    #
    # The defect was found on BeamTracking 0.8, where the default tracking method (`SciBmadStandard`),
    # `Symplectic`, `DriftKick` and `Exact` also dropped the field. BeamTracking 0.9 renamed `RungeKutta`
    # to `RK4`.
    using SciBmad
    const BT = SciBmad.BeamTracking   # track! is not exported by SciBmad

    const sp = Species("proton"); const pc = 2 * massof(sp); const R = pc / C_LIGHT
    field(x, y, s, t, p = nothing) = (0.0, 0.0, 0.0, 0.0, 0.01, 0.0)   # uniform By = 0.01 T
    function out(ele; sagan = false)
      bl = sagan ? Branch([Beamline([Marker()], species_ref = sp, pc_ref = pc), Beamline([ele], dE_ref = 0.0)]).beamlines[2] :
                   Beamline([ele], species_ref = sp, pc_ref = pc)
      b = Bunch(zeros(1, 6), species = sp, p_over_q_ref = R)
      try
        BT.track!(b, bl; use_explicit_SIMD = false)
        return vec(b.v)
      catch err
        return "raised " * first(split(sprint(showerror, err), '\n'))
      end
    end
    # EMFieldParams defines the element's field and is an active group; other unsupported active groups
    # are rejected with an error, so the field must deflect the beam by px = -By L/R or raise an error.
    px_exp = -0.01 / R
    o_rk = out(LatElement(L = 1.0, em_field = field, tracking_method = RK4(), n_steps = 50))
    println("RK4 (control): px = ", o_rk isa Vector ? o_rk[2] : o_rk)
    silent = String[]
    for tm in (DriftKick(), MatrixKick(), BendKick(), SolenoidKick(), Exact(), Implicit())
      o = out(LatElement(L = 1.0, em_field = field, tracking_method = tm))
      println(rpad(string(nameof(typeof(tm))), 13), ": ", o isa Vector ? "px = $(o[2])" : o)
      o isa Vector && abs(o[2] - px_exp) > 1e-6 && push!(silent, string(nameof(typeof(tm))))
    end
    cav(f) = RFCavity(L = 1.0, voltage = 1e3, rf_frequency = 1e8, tracking_method = SaganCavity();
                      (isnothing(f) ? () : (em_field = f,))...)
    o_s = out(cav(field); sagan = true); o_s0 = out(cav(nothing); sagan = true)
    println("SaganCavity  : with em_field ", o_s isa Vector ? "px = $(o_s[2])" : o_s,
            "; result identical to the cavity without the field: ", o_s == o_s0)
    println("expected px ~ -By L / R = ", px_exp, " (or an error)")
    o_s isa Vector && abs(o_s[2] - px_exp) > 1e-6 && push!(silent, "SaganCavity")
    println("methods that drop the field: ", isempty(silent) ? "none" : join(silent, ", "))
    bad = !isempty(silent) && o_rk isa Vector && abs(o_rk[2] - px_exp) < 1e-6
    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | BeamTracking 0.8.7 (`d8e45fdc25db`), source (SciBmad 5f0fb83ac889, BeamTracking d8e45fdc25db, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, one thread |

