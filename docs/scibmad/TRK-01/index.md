---
title: "TRK-01: Ordinary RF decelerates at the declared accelerating crest"
hide:
  - toc
---

# TRK-01 — Ordinary RF decelerates at the declared accelerating crest

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P0 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-22 on BeamTracking release [v0.8.7](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.8.7) (`65e343f`) |
| Status | **Fixed upstream**: not reproduced on 2026-12-05 with BeamTracking release [v0.10.4](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.10.4) (`6a11a33`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/387]], fix |
| Source | [ext/BeamTrackingBeamlinesExt/symplectic_bl.jl:486](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L486)<br>[ext/BeamTrackingBeamlinesExt/symplectic_bl.jl:501](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L501)<br>[src/kernels/rfcavity_kick.jl:106–114](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/rfcavity_kick.jl#L106-L114)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:214–226](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L214-L226)<br>[src/rf.jl:4–5](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/rf.jl#L4-L5)<br>[src/rf.jl:66](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/rf.jl#L66)<br>[ext/BeamTrackingBeamlinesExt/symplectic_bl.jl:488](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L488)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:217–222](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L217-L222) |

Tracking an ordinary `RFCavity` with `SciBmadStandard`, `Symplectic` or `DriftKick` at `phi0 = 0` and the default `zero_phase = PhaseRef.Accelerating` decelerates particles instead of accelerating them. That phase reference is documented as the maximum-accelerating phase, and `SaganCavity` tracking gives the required energy gain. A proton or electron with reference momentum p₀c = 2mc², twice its rest energy, crossing a 1.000 µm, 1.000 kV cavity loses 1.000 keV instead of gaining 1.000 keV. `BelowTransition` and `AboveTransition` have the correct phase on this path.

Run `julia TRK-01.jl`.

??? example "Reproducer: TRK-01.jl"

    [Download TRK-01.jl](TRK-01.jl)

    ```julia
    # TRK-01: Ordinary RF decelerates at the declared accelerating crest
    #
    # Tracking an ordinary `RFCavity` with `SciBmadStandard`, `Symplectic` or `DriftKick` at `phi0 = 0`
    # and the default `zero_phase = PhaseRef.Accelerating` decelerates particles instead of accelerating
    # them. That phase reference is documented as the maximum-accelerating phase, and `SaganCavity`
    # tracking gives the required energy gain. A proton or electron with reference momentum p₀c = 2mc²,
    # twice its rest energy, crossing a 1.000 µm, 1.000 kV cavity loses 1.000 keV instead of gaining
    # 1.000 keV. `BelowTransition` and `AboveTransition` have the correct phase on this path.
    #
    # The script tracks a proton and an electron with p₀c = 2mc², starting on the reference orbit,
    # through a 1000 V, 1 MHz cavity at `phi0 = 0` with `zero_phase = PhaseRef.Accelerating`: 1 µm long
    # on the ordinary path, and zero length with `SaganCavity` as the control. It compares each energy
    # gain with the required +|q|V = +1000 eV. A recheck tracks `phi0 = π` on the ordinary path, which
    # must give the trough, −1000 eV; when the defect is present it gives +1000 eV, so the ordinary
    # phase is off by exactly π.
    #
    # BeamTracking 0.9 removed `SciBmadStandard` and `Symplectic`. Ordinary RF is tracked by
    # `SolenoidKick` (the `RFCavity` default) or `DriftKick`; the script runs both.
    using SciBmad
    const BT = SciBmad.BeamTracking   # track! is not exported by SciBmad

    function energy_gain(species, method; phi0 = 0.0)
      M = massof(species); pc = 2M; E0 = hypot(pc, M); V = 1000.0
      ele = RFCavity(L = (method isa SaganCavity ? 0.0 : 1e-6), voltage = V, rf_frequency = 1e6,
                     phi0 = phi0, zero_phase = PhaseRef.Accelerating, tracking_method = method)
      if method isa SaganCavity     # Sagan reads dE_ref from its Beamline inside a Branch
        br = Branch([Beamline([Marker()], species_ref = species, pc_ref = pc),
                     Beamline([ele], dE_ref = 0.0)])
        bl = br.beamlines[2]
      else
        bl = Beamline([ele], species_ref = species, pc_ref = pc)
      end
      b = Bunch(zeros(1, 6), species = species, p_over_q_ref = pc / (C_LIGHT * chargeof(species)))
      BT.track!(b, bl; use_explicit_SIMD = false)
      d = b.v[1, 6]
      # E_out - E_in = P0c (eps_out - eps_in), written without cancellation (P0c = 2M).
      return pc * d * (2 + d) / (hypot(1 + d, 0.5) + hypot(1, 0.5)), b.state[1]
    end

    # Beamlines defines PhaseRef.Accelerating as the maximum-accelerating phase, so at phi0 = 0 the
    # reference particle must gain +|q|V for either sign of charge.
    bad = false
    for s in (Species("proton"), Species("electron"))
      for (lab, m) in (("SolenoidKick", SolenoidKick()), ("DriftKick", DriftKick()))
        dE, st = energy_gain(s, m)
        println(rpad(nameof(s), 9), " ", rpad(lab, 13), " dE = ", dE, " eV  (state ", Int(st), ")")
        global bad |= abs(dE - 1000) > 1e-5 && abs(dE + 1000) < 1e-5
      end
      dEs, sts = energy_gain(s, SaganCavity(n_cells = 0, L_active = 0.0))
      println(rpad(nameof(s), 9), " SaganCavity   dE = ", dEs, " eV  (state ", Int(sts), ")")
      println(rpad(nameof(s), 9), " expected      dE = +1000 eV  (|q|V at the declared crest)")
    end
    # --- Independent recheck: phi0 = pi on the ordinary path is the trough (-1000 eV) --------------
    let (dE, _) = energy_gain(Species("proton"), SolenoidKick(); phi0 = pi)
      println("recheck: ordinary, Accelerating, phi0 = pi: dE = ", dE, " eV  (expected -1000 eV)")
    end
    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |

