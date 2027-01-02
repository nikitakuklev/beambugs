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
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/387]], fix |
| Source | [ext/BeamTrackingBeamlinesExt/symplectic_bl.jl:486](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L486)<br>[ext/BeamTrackingBeamlinesExt/symplectic_bl.jl:501](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L501)<br>[ext/BeamTrackingBeamlinesExt/symplectic_bl.jl:488](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L488)<br>[src/kernels/rfcavity_kick.jl:106–114](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/rfcavity_kick.jl#L106-L114)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:214–226](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L214-L226)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:217–222](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L217-L222)<br>[src/rf.jl:4–5](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L4-L5)<br>[src/rf.jl:66](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L66) |

Tracking an ordinary `RFCavity` with `SciBmadStandard`, `Symplectic` or `DriftKick` at `phi0 = 0` and the default `zero_phase = PhaseRef.Accelerating` decelerates particles instead of accelerating them. `PhaseRef.Accelerating` is documented as the maximum-accelerating phase, and `SaganCavity` tracking accelerates on crest. For a proton or electron with reference momentum p₀c equal to twice its rest energy mc² crossing a 1.000 µm, 1.000 kV cavity, the energy change is −1.000 keV instead of +1.000 keV. `BelowTransition` and `AboveTransition` follow the documented phase convention on the ordinary path.

Run `julia TRK-01.jl`.

??? example "Reproducer: TRK-01.jl"

    [Download TRK-01.jl](TRK-01.jl)

    ```julia
    # TRK-01: Ordinary RF decelerates at the declared accelerating crest
    #
    # Tracking an ordinary `RFCavity` with `SciBmadStandard`, `Symplectic` or `DriftKick` at `phi0 = 0`
    # and the default `zero_phase = PhaseRef.Accelerating` decelerates particles instead of accelerating
    # them. `PhaseRef.Accelerating` is documented as the maximum-accelerating phase, and `SaganCavity`
    # tracking accelerates on crest. For a proton or electron with reference momentum p₀c equal to twice
    # its rest energy mc² crossing a 1.000 µm, 1.000 kV cavity, the energy change is −1.000 keV instead
    # of +1.000 keV. `BelowTransition` and `AboveTransition` follow the documented phase convention on
    # the ordinary path.
    #
    # The script tracks an on-orbit proton and electron with p₀c = 2mc² through a 1.000 kV, 1.000 MHz
    # cavity at `phi0 = 0` with `zero_phase = PhaseRef.Accelerating`, using `SolenoidKick` (the
    # `RFCavity` default) and `DriftKick` at L = 1.000 µm alongside a zero-length `SaganCavity` control.
    # Each energy gain is compared against the crest value +|q|V = +1.000 keV. A trough recheck tracks
    # `phi0 = π` on the ordinary path, where the expected energy change is −1.000 keV.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    function energy_gain(species, method; phi0 = 0.0)
      M = massof(species)
      pc = 2M
      V = 1000.0
      ele = RFCavity(L = (method isa SaganCavity ? 0.0 : 1e-6), voltage = V, rf_frequency = 1e6,
                     phi0 = phi0, zero_phase = PhaseRef.Accelerating, tracking_method = method)
      if method isa SaganCavity
        br = Branch([Beamline([Marker()], species_ref = species, pc_ref = pc),
                     Beamline([ele], dE_ref = 0.0)])
        bl = br.beamlines[2]
      else
        bl = Beamline([ele], species_ref = species, pc_ref = pc)
      end
      b = Bunch(zeros(1, 6); species = species, p_over_q_ref = pc / (C_LIGHT * chargeof(species)))
      track!(b, bl; use_explicit_SIMD = false)
      d = b.coords.v[1, 6]
      # E_out - E_in = P0c * (sqrt((1 + d)^2 + (M/P0c)^2) - sqrt(1 + (M/P0c)^2)), cancellation-free.
      dE = pc * d * (2 + d) / (hypot(1 + d, 0.5) + hypot(1, 0.5))
      return dE, b.coords.state[1]
    end

    function main()
      println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
              ", Julia ", VERSION)
      # PhaseRef.Accelerating defines phi0 = 0 as maximum acceleration: dE = +|q|V for either charge.
      bad = false
      for s in (Species("proton"), Species("electron"))
        for (lab, m) in (("SolenoidKick", SolenoidKick()), ("DriftKick", DriftKick()))
          dE, st = energy_gain(s, m)
          @printf("%-9s %-13s dE = %+.4f eV  (diff from +1000: %+.3e eV, state %d)\n",
                  nameof(s), lab, dE, dE - 1000.0, Int(st))
          bad |= abs(dE - 1000.0) > 1e-5 && abs(dE + 1000.0) < 1e-5
        end
        dEs, sts = energy_gain(s, SaganCavity(n_cells = 0, L_active = 0.0))
        @printf("%-9s %-13s dE = %+.4f eV  (diff from +1000: %+.3e eV, state %d)\n",
                nameof(s), "SaganCavity", dEs, dEs - 1000.0, Int(sts))
        @printf("%-9s %-13s dE = +1000.0000 eV  (|q|V at the declared crest)\n", nameof(s), "expected")
      end
      # Trough recheck: phi0 = pi on the ordinary path must give -1000 eV.
      dE_pi, st_pi = energy_gain(Species("proton"), SolenoidKick(); phi0 = pi)
      @printf("recheck: ordinary, Accelerating, phi0 = pi: dE = %+.4f eV  (diff from -1000: %+.3e eV, state %d)\n",
              dE_pi, dE_pi + 1000.0, Int(st_pi))
      println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |

