---
title: "TRK-37: RF over-deceleration beyond E + mc² returns stopped particles alive with bogus energy"
hide:
  - toc
---

# TRK-37 — RF over-deceleration beyond E + mc² returns stopped particles alive with bogus energy

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Tags | <span class="bb-tag">extreme-regime</span> [?](../../methodology.md#tags) |
| Source | [src/types.jl:19](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L19)<br>[src/kernels/sagan_cavity.jl:232–233](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L232-L233)<br>[src/kernels/sagan_cavity.jl:286–287](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L286-L287)<br>[src/kernels/rfcavity_kick.jl:141](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/rfcavity_kick.jl#L141)<br>[src/types.jl:14](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L14)<br>[src/kernels/rfcavity_kick.jl:94–97](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/rfcavity_kick.jl#L94-L97)<br>[src/kernels/integrators.jl:72–93](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/integrators.jl#L72-L93) |

Both RF tracking kernels—`SaganCavity` and ordinary RF (`SolenoidKick`, `DriftKick`)—guard against deceleration past rest by checking only that squared momentum remains nonnegative (`rad = (E + ΔE)² − (mc²)² ≥ 0` in `sagan_cavity_kick!` and `sagan_cavity_fringe!`; `1 + y = (1 + δ)² > 0` in `mad_to_bmad!`). Because `(E + ΔE)² − (mc²)²` turns positive again once a single kick drives total energy below `−mc²` (removing more than `E + mc²`), the particle stays `STATE_ALIVE` (`state = 1`) and continues with bogus total energy `|E + ΔE|`. For an on-axis 1.000 MeV kinetic-energy electron (`E₀ = 1.511 MeV`, `E₀ + mc² = 2.022 MeV`) crossing a 0.1000 m, 1.300 GHz cavity at decelerating phase `phi0 = π`, single-kick tracking under `SaganCavity(n_cells = 0)`, `SolenoidKick(order = 2)` and `DriftKick(order = 2)` correctly marks the particle lost (`state = 7` or `2`) for voltages in `(1.000, 2.022) MV` (tested at 1.200 and 2.000 MV) but returns it alive at 2.100, 3.000 and 6.000 MV with bogus energies 0.5890, 1.489 and 4.489 MeV (relative momentum deviation δ = −0.7940, −1.645 × 10⁻², +2.136). The same false survival occurs with default settings: `SaganCavity()` at ≥ 5.000 MV (1.409 MeV at 5.000 MV) and default order-4 `SolenoidKick()` and `DriftKick()` at ≥ 12.00 MV (0.5340 MeV at 12.00 MV).

Run `julia TRK-37.jl`.

??? example "Reproducer: TRK-37.jl"

    [Download TRK-37.jl](TRK-37.jl)

    ```julia
    # TRK-37: RF over-deceleration beyond E + mc² returns stopped particles alive with bogus energy
    #
    # Both RF tracking kernels—`SaganCavity` and ordinary RF (`SolenoidKick`, `DriftKick`)—guard
    # against deceleration past rest by checking only that squared momentum remains nonnegative
    # (`rad = (E + ΔE)² − (mc²)² ≥ 0` in `sagan_cavity_kick!` and `sagan_cavity_fringe!`;
    # `1 + y = (1 + δ)² > 0` in `mad_to_bmad!`). Because `(E + ΔE)² − (mc²)²` turns positive again once
    # a single kick drives total energy below `−mc²` (removing more than `E + mc²`), the particle stays
    # `STATE_ALIVE` (`state = 1`) and continues with bogus total energy `|E + ΔE|`. For an on-axis
    # 1.000 MeV kinetic-energy electron (`E₀ = 1.511 MeV`, `E₀ + mc² = 2.022 MeV`) crossing a 0.1000 m,
    # 1.300 GHz cavity at decelerating phase `phi0 = π`, single-kick tracking under
    # `SaganCavity(n_cells = 0)`, `SolenoidKick(order = 2)` and `DriftKick(order = 2)` correctly marks
    # the particle lost (`state = 7` or `2`) for voltages in `(1.000, 2.022) MV` (tested at 1.200 and
    # 2.000 MV) but returns it alive at 2.100, 3.000 and 6.000 MV with bogus energies 0.5890, 1.489 and
    # 4.489 MeV (relative momentum deviation δ = −0.7940, −1.645 × 10⁻², +2.136). The same false
    # survival occurs with default settings: `SaganCavity()` at ≥ 5.000 MV (1.409 MeV at 5.000 MV) and
    # default order-4 `SolenoidKick()` and `DriftKick()` at ≥ 12.00 MV (0.5340 MeV at 12.00 MV).
    #
    # Tests RF over-deceleration beyond E + mc^2 across SaganCavity (n_cells = 0 and default),
    # SolenoidKick (order = 2 and default order = 4), and DriftKick (order = 2 and default order = 4),
    # verifying correct loss in (KE, E + mc^2), false survival with bogus energy |E - V| above E + mc^2,
    # and a relativistic deceleration control.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    function track_rf(species, E0_eV, V_V, tm; L=0.1, f_rf=1.3e9, phi0=pi)
        cav = RFCavity(L=L, voltage=V_V, rf_frequency=f_rf,
                       zero_phase=PhaseRef.Accelerating, phi0=phi0,
                       tracking_method=tm)
        bl = Beamline([Marker(), cav]; species_ref=species, E_ref=E0_eV)
        b = Bunch([0.0 0.0 0.0 0.0 0.0 0.0]; species=species, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        st = Int(only(b.coords.state))
        delta = b.coords.v[1, 6]
        mc2 = Float64(massof(species))
        pc0 = sqrt(E0_eV^2 - mc2^2)
        pc_out = (1.0 + delta) * pc0
        E_out = sqrt(pc_out^2 + mc2^2)
        return (; state=st, delta, E_out)
    end

    function fmt_res(r)
        if r.state == Int(BeamTracking.STATE_ALIVE)
            return @sprintf("ALIVE(1) E=%.4f MeV (d=%+.4e)", r.E_out * 1e-6, r.delta)
        else
            return @sprintf("LOST(%d)", r.state)
        end
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking),
                ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        electron = Species("electron")
        mc2 = Float64(massof(electron))
        KE0 = 1.0e6
        E0  = mc2 + KE0
        @printf("On-axis electron: mc^2=%.4f MeV, KE=%.4f MeV, E0=%.4f MeV, E0+mc^2=%.4f MeV\n",
                mc2*1e-6, KE0*1e-6, E0*1e-6, (E0 + mc2)*1e-6)

        # Phase check at V = 0.1 MV (pure deceleration by -0.1 MV).
        phase_ok = true
        for (lbl, tm) in (("SaganCavity(0)", SaganCavity(n_cells=0)),
                          ("SolenoidKick(2)", SolenoidKick(order=2)),
                          ("DriftKick(2)", DriftKick(order=2)))
            r = track_rf(electron, E0, 0.1e6, tm)
            @assert r.state == Int(BeamTracking.STATE_ALIVE)
            phase_ok &= isapprox(r.E_out, E0 - 0.1e6; rtol=1e-12)
        end
        @printf("Phase check (V=0.1 MV, phi0=pi): E_out = E0 - 0.1 MV verified (%s)\n",
                phase_ok ? "exact" : "MISMATCH")

        println("\n--- Single-kick sweep (L=0.1 m, 1.3 GHz, phi0=pi) ---")
        @printf("%-7s | %-11s | %-34s | %-34s | %-34s\n",
                "V [MV]", "E0-V [MeV]", "SaganCavity(n_cells=0)", "SolenoidKick(order=2)", "DriftKick(order=2)")
        single_ok = true
        for V_MV in (0.9, 1.2, 2.0, 2.1, 3.0, 6.0)
            V = V_MV * 1.0e6
            E_phys = E0 - V
            r_sg = track_rf(electron, E0, V, SaganCavity(n_cells=0))
            r_sk = track_rf(electron, E0, V, SolenoidKick(order=2))
            r_dk = track_rf(electron, E0, V, DriftKick(order=2))
            @printf("%7.2f | %+11.4f | %-34s | %-34s | %-34s\n",
                    V_MV, E_phys * 1e-6, fmt_res(r_sg), fmt_res(r_sk), fmt_res(r_dk))
            if V_MV < 1.0
                single_ok &= all(r -> r.state == 1 && isapprox(r.E_out, E_phys; rtol=1e-12), (r_sg, r_sk, r_dk))
            elseif V_MV <= 2.0
                single_ok &= (r_sg.state == Int(BeamTracking.STATE_LOST_PZ)) &&
                             (r_sk.state == Int(BeamTracking.STATE_LOST)) &&
                             (r_dk.state == Int(BeamTracking.STATE_LOST))
            else
                single_ok &= all(r -> r.state == 1 && isapprox(r.E_out, abs(E_phys); rtol=1e-12), (r_sg, r_sk, r_dk))
            end
        end

        println("\n--- Default-parameter sweep (L=0.1 m, 1.3 GHz, phi0=pi) ---")
        @printf("%-7s | %-34s | %-34s | %-34s\n",
                "V [MV]", "SaganCavity() (default)", "SolenoidKick() (order=4)", "DriftKick() (order=4)")
        def_ok = true
        for V_MV in (2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 50.0)
            V = V_MV * 1.0e6
            r_sg = track_rf(electron, E0, V, SaganCavity())
            r_sk = track_rf(electron, E0, V, SolenoidKick())
            r_dk = track_rf(electron, E0, V, DriftKick())
            @printf("%7.2f | %-34s | %-34s | %-34s\n",
                    V_MV, fmt_res(r_sg), fmt_res(r_sk), fmt_res(r_dk))
            if V_MV == 3.0
                def_ok &= (r_sg.state == Int(BeamTracking.STATE_LOST_PZ)) &&
                          (r_sk.state == Int(BeamTracking.STATE_LOST)) &&
                          (r_dk.state == Int(BeamTracking.STATE_LOST))
            elseif V_MV == 5.0
                def_ok &= (r_sg.state == 1) && (r_sk.state == Int(BeamTracking.STATE_LOST)) &&
                          (r_dk.state == Int(BeamTracking.STATE_LOST))
            elseif V_MV >= 12.0
                def_ok &= (r_sg.state == 1) && (r_sk.state == 1) && (r_dk.state == 1)
            end
        end

        # Multi-cell default SaganCavity example (L=1.0 m, 20 MV, 5 MeV total energy electron).
        r_mc = track_rf(electron, 5.0e6, 20.0e6, SaganCavity(); L=1.0, f_rf=1.3e9, phi0=pi)
        @printf("\nMulti-cell default SaganCavity() (L=1.0 m, 20 MV, E0=5.0 MeV): %s\n", fmt_res(r_mc))

        # Relativistic sanity control: 5 GeV electron losing 20 MV -> 4.980 GeV.
        E_hi = 5.0e9
        r_ctrl_sg = track_rf(electron, E_hi, 20.0e6, SaganCavity())
        r_ctrl_sk = track_rf(electron, E_hi, 20.0e6, SolenoidKick())
        r_ctrl_dk = track_rf(electron, E_hi, 20.0e6, DriftKick())
        ctrl_ok = all(r -> r.state == 1 && isapprox(r.E_out, E_hi - 20.0e6; rtol=1e-7),
                      (r_ctrl_sg, r_ctrl_sk, r_ctrl_dk))
        @printf("CONTROL 5.0 GeV electron, V=20 MV: Sagan=%.4f GeV, SolKick=%.4f GeV, DriftKick=%.4f GeV (expected 4.9800 GeV)\n",
                r_ctrl_sg.E_out*1e-9, r_ctrl_sk.E_out*1e-9, r_ctrl_dk.E_out*1e-9)

        println(phase_ok && single_ok && def_ok && ctrl_ok && (r_mc.state == 1) ? "\nDEFECT REPRODUCED" : "\nNOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |

