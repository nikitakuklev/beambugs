---
title: "TRK-34: Accelerating SaganCavity samples Time() parameters with exit instead of entrance speed"
hide:
  - toc
---

# TRK-34 — Accelerating `SaganCavity` samples `Time()` parameters with exit instead of entrance speed

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:46](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L46)<br>[:58](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L58)<br>[:114](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L114)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:51](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L51)<br>[src/kernel.jl:308–310](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernel.jl#L308-L310)<br>[:324–331](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernel.jl#L324-L331)<br>[src/utils/z_to_time.jl:24–26](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/z_to_time.jl#L24-L26)<br>[docs/src/timedependent.md:50–56](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/timedependent.md#L50-L56) |

In `SaganCavity`, time-dependent (`Time()`) element parameters are evaluated at the cavity entrance using the exit reference speed instead of the entrance reference speed. The adapter initializes `beta_gamma_enter` from the element's `Beamline` (exit) reference rigidity rather than the incoming `Bunch` rigidity (even though it computes the entrance value on an earlier unused line), so `compute_time` converts a particle's longitudinal offset z into arrival time t = t_ref − z/(βc) with the exit speed β_out c while incoming coordinates are still relative to the entrance reference. Calibrating a time-dependent dipole field `Bn0 = A · Time()` against constant `Bn0` at z = 10.00 mm and t_ref = 0 gives a sampled time of −3.624 × 10⁻¹⁰ s instead of −4.181 × 10⁻¹⁰ s (−13.33% error) for a proton accelerated from 3.000 to 4.000 MeV kinetic energy, and −3.545 × 10⁻¹¹ s instead of −4.797 × 10⁻¹¹ s (−26.12% error) for an electron from 0.2000 to 1.000 MeV. Non-accelerating (`dE_ref = 0`) controls agree to roundoff and ultrarelativistic (1.000 → 1.100 GeV) electrons agree to 0.00%, and the RF phase itself is unaffected.

Run `julia TRK-34.jl`.

??? example "Reproducer: TRK-34.jl"

    [Download TRK-34.jl](TRK-34.jl)

    ```julia
    # TRK-34: Accelerating `SaganCavity` samples `Time()` parameters with exit instead of entrance speed
    #
    # In `SaganCavity`, time-dependent (`Time()`) element parameters are evaluated at the cavity
    # entrance using the exit reference speed instead of the entrance reference speed. The adapter
    # initializes `beta_gamma_enter` from the element's `Beamline` (exit) reference rigidity rather than
    # the incoming `Bunch` rigidity (even though it computes the entrance value on an earlier unused
    # line), so `compute_time` converts a particle's longitudinal offset z into arrival time
    # t = t_ref − z/(βc) with the exit speed β_out c while incoming coordinates are still relative to
    # the entrance reference. Calibrating a time-dependent dipole field `Bn0 = A · Time()` against
    # constant `Bn0` at z = 10.00 mm and t_ref = 0 gives a sampled time of −3.624 × 10⁻¹⁰ s instead of
    # −4.181 × 10⁻¹⁰ s (−13.33% error) for a proton accelerated from 3.000 to 4.000 MeV kinetic energy,
    # and −3.545 × 10⁻¹¹ s instead of −4.797 × 10⁻¹¹ s (−26.12% error) for an electron from 0.2000 to
    # 1.000 MeV. Non-accelerating (`dE_ref = 0`) controls agree to roundoff and ultrarelativistic
    # (1.000 → 1.100 GeV) electrons agree to 0.00%, and the RF phase itself is unaffected.
    #
    # The script calibrates an unnormalized time-dependent dipole Bn0 = A * Time() on an accelerating
    # SaganCavity against constant Bn0 (verifying linearity to < 1e-10) so the sampled time is read back
    # solely from public tracking output for a 3 -> 4 MeV proton, 0.2 -> 1 MeV electron, 1 -> 1.1 GeV
    # relativistic electron control, and a dE_ref = 0 proton control.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    # Recover the exact time t_sampled at which SaganCavity evaluates Bn0 = A * Time() on a particle
    # entering at (0, 0, 0, 0, z0, 0) with t_ref = 0, by calibrating against constant unnormalized Bn0.
    # Because Bn0 is evaluated once at entrance and frozen across the cavity, and on-axis RF gives
    # zero horizontal kick, the exit px is strictly linear in Bn0 for weak dipole fields; checking
    # B_cal and 2*B_cal verifies linearity to < 1e-11.
    function measure_sampled_time(species, KE0_eV, dE_eV; z0=10.0e-3, L=0.5, f_rf=1.0e9, n_cells=4)
        mc2 = Float64(massof(species))
        q = Float64(chargeof(species))
        E0 = mc2 + KE0_eV
        E1 = E0 + dE_eV
        pc0 = sqrt(E0^2 - mc2^2)
        pc1 = sqrt(E1^2 - mc2^2)
        beta_in  = pc0 / E0
        beta_out = pc1 / E1
        t_expected = -z0 / (beta_in * C_LIGHT)
        t_exit_spd = -z0 / (beta_out * C_LIGHT)

        # Choose A so |A * t_expected| gives a tiny deflection (~1e-6 rad) strictly in the linear regime.
        R_in = abs(pc0 / (q * C_LIGHT))
        B_cal = 1.0e-6 * R_in / L
        A = B_cal / abs(t_expected)

        function run_with_Bn0(bn0_val)
            if dE_eV == 0
                cav = RFCavity(L=L, voltage=1.0e5, rf_frequency=f_rf,
                               zero_phase=PhaseRef.Accelerating, phi0=0.0, traveling_wave=true,
                               Bn0=bn0_val, tracking_method=SaganCavity(n_cells=n_cells))
                bl = Beamline([Marker(), cav]; species_ref=species, E_ref=E0)
                b = Bunch([0.0 0.0 0.0 0.0 z0 0.0]; species=species, p_over_q_ref=bl.p_over_q_ref)
                track!(b, bl)
                @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
                return b.coords.v[1, 2]
            else
                cav = RFCavity(L=L, voltage=dE_eV, rf_frequency=f_rf,
                               zero_phase=PhaseRef.Accelerating, phi0=0.0, traveling_wave=true,
                               Bn0=bn0_val, dE_ref=dE_eV, tracking_method=SaganCavity(n_cells=n_cells))
                br = Branch([Beamline([Marker()]; species_ref=species, E_ref=E0),
                             Beamline([cav])])
                b = Bunch([0.0 0.0 0.0 0.0 z0 0.0]; species=species, p_over_q_ref=br.beamlines[1].p_over_q_ref)
                for bl in br.beamlines
                    track!(b, bl)
                end
                @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
                return b.coords.v[1, 2]
            end
        end

        px_0   = run_with_Bn0(0.0)
        px_1   = run_with_Bn0(B_cal)
        px_2   = run_with_Bn0(2.0 * B_cal)
        px_td  = run_with_Bn0(A * Time())

        @assert abs(px_0) == 0.0
        lin_err = abs((px_2 - 2.0 * px_1) / px_1)
        @assert lin_err < 1e-10 "Calibration nonlinearity too large: $lin_err"

        # B_sampled = B_cal * (px_td / px_1), and B_sampled = A * t_sampled => t_sampled = B_sampled / A.
        t_sampled = (B_cal / A) * (px_td / px_1)
        rel_err = (t_sampled - t_expected) / abs(t_expected)
        return (; beta_in, beta_out, t_sampled, t_expected, t_exit_spd, rel_err, lin_err)
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        proton = Species("proton")
        electron = Species("electron")
        z0 = 10.0e-3

        cases = [
            ("Proton KE 3 -> 4 MeV",          proton,   3.0e6,  1.0e6),
            ("Proton KE 3 MeV dE_ref=0 (ctrl)", proton, 3.0e6,  0.0),
            ("Electron KE 0.2 -> 1 MeV",      electron, 0.2e6,  0.8e6),
            ("Electron KE 1 -> 1.1 GeV (ctrl)", electron, 1.0e9, 0.1e9),
        ]

        results = Dict{String, Any}()
        @printf("\nCalibration of Bn0 = A * Time() at z = %.1f mm, t_ref = 0:\n", z0 * 1e3)
        for (lbl, sp, KE0, dE) in cases
            r = measure_sampled_time(sp, KE0, dE; z0=z0)
            results[lbl] = r
            rel_pct = 100.0 * (r.t_sampled - r.t_expected) / r.t_expected
            rel_pct = abs(rel_pct) < 5e-5 ? 0.0 : rel_pct
            @printf("%-31s | beta %.4f->%.4f | t_obs=%+.4e s | t_in=%+.4e s | t_out=%+.4e s | dt=%+.3e s (%+.2f%%) | |obs-out|/|out|=%.2e\n",
                    lbl, r.beta_in, r.beta_out, r.t_sampled, r.t_expected, r.t_exit_spd,
                    r.t_sampled - r.t_expected, rel_pct,
                    abs(r.t_sampled - r.t_exit_spd) / abs(r.t_exit_spd))
        end

        rp = results["Proton KE 3 -> 4 MeV"]
        rc = results["Proton KE 3 MeV dE_ref=0 (ctrl)"]
        re = results["Electron KE 0.2 -> 1 MeV"]
        rr = results["Electron KE 1 -> 1.1 GeV (ctrl)"]

        controls_ok = isapprox(rc.t_sampled, rc.t_expected; rtol=1e-10) &&
                      isapprox(rr.t_sampled, rr.t_expected; rtol=1e-4)
        reproduced = isapprox(rp.t_sampled, rp.t_exit_spd; rtol=1e-10) &&
                     isapprox(re.t_sampled, re.t_exit_spd; rtol=1e-10) &&
                     abs((rp.t_sampled - rp.t_expected) / rp.t_expected) > 0.10 &&
                     abs((re.t_sampled - re.t_expected) / re.t_expected) > 0.20

        println(controls_ok && reproduced ? "\nDEFECT REPRODUCED" : "\nNOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |

