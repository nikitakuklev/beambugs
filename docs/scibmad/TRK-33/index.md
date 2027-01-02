---
title: "TRK-33: Accelerating SaganCavity normalizes multipoles by entrance momentum while Beamlines uses exit momentum"
hide:
  - toc
---

# TRK-33 — Accelerating `SaganCavity` normalizes multipoles by entrance momentum while `Beamlines` uses exit momentum

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:222](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L222)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:243](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L243)<br>[:247](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L247)<br>[:257](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L257)<br>[:262](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L262)<br>[:273](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L273)<br>[:278](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L278)<br>[src/kernels/sagan_cavity.jl:76–79](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L76-L79)<br>[:106](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L106)<br>[:127](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L127)<br>[src/virtual.jl:68–98](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L68-L98)<br>[agents/body.md:45–47](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/agents/body.md#L45-L47)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:9–10](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L9-L10)<br>[docs/src/sagancavity-tracking.md:45–57](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-tracking.md#L45-L57) |

On an accelerating `SaganCavity` (`dE_ref ≠ 0`), `BeamTracking` converts normalized magnetic multipole strengths (`Kn1`, `Ksol`, `Kn0`) to physical fields using the entrance magnetic rigidity R = p/q before the cavity, whereas `Beamlines` converts between normalized and unnormalized (`Bn*`, `Bsol`) properties using the element's exit rigidity. Reading the unnormalized field reported by `Beamlines` and writing it back changes the tracked magnetic field by R_exit / R_enter. For an electron accelerated from 10.00 to 20.00 MeV across a 1.000 m on-crest cavity (`n_cells = 50`, x₀ = 1.000 mm) with quadrupole strength `Kn1 = 0.5000 m⁻²`, `Beamlines` reports `Bn1 = −3.335 × 10⁻² T/m` while tracking applies `−1.666 × 10⁻² T/m`; exit normalized horizontal momentum pₓ is −3.081 × 10⁻⁴ with `Kn1` (matching an independent RK4 energy-ramp integration at the entrance-normalized gradient) versus −5.036 × 10⁻⁴ with `Bn1` set to the reported value (factor 1.635, matching RK4 at the exit-normalized gradient). `Ksol` and `Kn0` show the same entrance-versus-exit split; unnormalized `Bn*` fields and `dE_ref = 0` controls are unaffected.

Run `julia TRK-33.jl`.

??? example "Reproducer: TRK-33.jl"

    [Download TRK-33.jl](TRK-33.jl)

    ```julia
    # TRK-33: Accelerating `SaganCavity` normalizes multipoles by entrance momentum while `Beamlines` uses exit momentum
    #
    # On an accelerating `SaganCavity` (`dE_ref ≠ 0`), `BeamTracking` converts normalized magnetic
    # multipole strengths (`Kn1`, `Ksol`, `Kn0`) to physical fields using the entrance magnetic rigidity
    # R = p/q before the cavity, whereas `Beamlines` converts between normalized and unnormalized
    # (`Bn*`, `Bsol`) properties using the element's exit rigidity. Reading the unnormalized field
    # reported by `Beamlines` and writing it back changes the tracked magnetic field by R_exit / R_enter.
    # For an electron accelerated from 10.00 to 20.00 MeV across a 1.000 m on-crest cavity
    # (`n_cells = 50`, x₀ = 1.000 mm) with quadrupole strength `Kn1 = 0.5000 m⁻²`, `Beamlines` reports
    # `Bn1 = −3.335 × 10⁻² T/m` while tracking applies `−1.666 × 10⁻² T/m`; exit normalized horizontal
    # momentum pₓ is −3.081 × 10⁻⁴ with `Kn1` (matching an independent RK4 energy-ramp integration at
    # the entrance-normalized gradient) versus −5.036 × 10⁻⁴ with `Bn1` set to the reported value
    # (factor 1.635, matching RK4 at the exit-normalized gradient). `Ksol` and `Kn0` show the same
    # entrance-versus-exit split; unnormalized `Bn*` fields and `dE_ref = 0` controls are unaffected.
    #
    # The script tracks an electron accelerated from 10 to 20 MeV through an accelerating SaganCavity
    # in a two-Beamline Branch with Kn1, Ksol, and Kn0, comparing each normalized strength against both
    # the Beamlines-reported unnormalized field (exit rigidity) and the entrance-rigidity field, checks
    # Kn1 against an independent RK4 linear-energy-ramp oracle, and runs dE_ref = 0 controls for
    # SaganCavity and SolenoidKick.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    # Independent RK4 paraxial oracle for an accelerating cavity with linear reference energy ramp
    # E_ref(s) = E0 + (dE_ref / L) * s, static quadrupole gradient B' = Bn1 [T/m], and SaganCavity's
    # beta = 1 on-crest RF entrance and exit edge kicks dP_x = -/+ q G x / 2 (matching the cavity's
    # RF transverse model so the magnetic gradient normalization is isolated cleanly).
    function rk4_ramp_quad(species, E0_eV, dE_eV, G_Vm, L, Bn1_Tm, x0; nsteps=20000)
        q = Float64(chargeof(species))
        mc2 = Float64(massof(species))
        P0c_in = sqrt(E0_eV^2 - mc2^2)
        P0c_out = sqrt((E0_eV + dE_eV)^2 - mc2^2)
        # Mechanical transverse momentum Px in eV/c units: Px = px * P0c.
        # Entrance beta = 1 RF edge kick: dpx = -|q| G x / (2 P0c_in) => dPx = -|q| G x / 2.
        x = x0
        Px = -abs(q) * G_Vm * x0 / 2.0
        h = L / nsteps
        # In a static quadrupole B_y = Bn1 * x, Lorentz force gives dPx/ds = -q * c * Bn1 * x [eV/m],
        # since for B_y = Bn1 * x and Kn1 = Bn1 / (p/(q c)) = q c Bn1 / P:
        # dpx/ds = -Kn1 * x = -(q c Bn1 / P) * x => dPx/ds = -q c Bn1 * x.
        q_c_Bn1 = q * C_LIGHT * Bn1_Tm
        @inline function rhs(s, st)
            xx, Pxx = st
            E_s = E0_eV + (dE_eV / L) * s
            P_s = sqrt(E_s^2 - mc2^2)
            Ps = sqrt(P_s^2 - Pxx^2)
            return (Pxx / Ps, -q_c_Bn1 * xx)
        end
        st = (x, Px)
        for k in 0:(nsteps - 1)
            s = k * h
            k1 = rhs(s, st)
            k2 = rhs(s + 0.5 * h, st .+ (0.5 * h) .* k1)
            k3 = rhs(s + 0.5 * h, st .+ (0.5 * h) .* k2)
            k4 = rhs(s + h, st .+ h .* k3)
            st = st .+ (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
        end
        xf, Pxf = st
        # Exit beta = 1 RF edge kick: dPx = +|q| G xf / 2.
        Pxf += abs(q) * G_Vm * xf / 2.0
        return xf, Pxf / P0c_out
    end

    function track_acc_cavity(species, E0_eV, dE_eV, L, n_cells; tm=SaganCavity(n_cells=n_cells),
                              x0=1.0e-3, kwargs...)
        if dE_eV == 0
            # Constant-reference line with Marker first to avoid TRK-32 (do not set dE_ref).
            cav = RFCavity(L=L, voltage=10.0e6, rf_frequency=1.0e9,
                           zero_phase=PhaseRef.Accelerating, phi0=0.0, traveling_wave=true,
                           tracking_method=tm; kwargs...)
            bl = Beamline([Marker(), cav]; species_ref=species, E_ref=E0_eV)
            b = Bunch([x0 0.0 0.0 0.0 0.0 0.0]; species=species, p_over_q_ref=bl.p_over_q_ref)
            track!(b, bl)
            @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
            return vec(copy(b.coords.v)), bl.line[2]
        else
            cav = RFCavity(L=L, voltage=dE_eV, rf_frequency=1.0e9,
                           zero_phase=PhaseRef.Accelerating, phi0=0.0, traveling_wave=true,
                           dE_ref=dE_eV, tracking_method=tm; kwargs...)
            br = Branch([Beamline([Marker()]; species_ref=species, E_ref=E0_eV),
                         Beamline([cav])])
            b = Bunch([x0 0.0 0.0 0.0 0.0 0.0]; species=species, p_over_q_ref=br.beamlines[1].p_over_q_ref)
            for bl in br.beamlines
                track!(b, bl)
            end
            @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
            return vec(copy(b.coords.v)), br.beamlines[2].line[1]
        end
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        electron = Species("electron")
        mc2 = Float64(massof(electron))
        q = Float64(chargeof(electron))
        E0 = 10.0e6
        dE = 10.0e6
        E1 = E0 + dE
        L = 1.0
        x0 = 1.0e-3
        n_cells = 50

        R_in  = sqrt(E0^2 - mc2^2) / (q * C_LIGHT)
        R_out = sqrt(E1^2 - mc2^2) / (q * C_LIGHT)
        @printf("Electron E: %.1f -> %.1f MeV | R_in=%+.4e T*m, R_out=%+.4e T*m (R_out/R_in=%.4f)\n",
                E0 / 1e6, E1 / 1e6, R_in, R_out, R_out / R_in)

        # Baseline: no multipoles.
        v_bare, _ = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0)
        _, px_orc_bare = rk4_ramp_quad(electron, E0, dE, dE / L, L, 0.0, x0)
        @printf("Baseline (no multipole): px Sagan=%+.4e | RK4 oracle=%+.4e (rel diff=%.2e)\n",
                v_bare[2], px_orc_bare, abs(v_bare[2] - px_orc_bare) / abs(px_orc_bare))

        # 1. Quadrupole Kn1 = 0.5 m^-2
        Kn1 = 0.5
        v_kn1, ele_kn1 = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Kn1=Kn1)
        Bn1_rep = ele_kn1.Bn1            # Beamlines converts using exit rigidity R_out
        Bn1_in  = Kn1 * R_in             # entrance rigidity
        v_bn1_rep, _ = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Bn1=Bn1_rep)
        v_bn1_in,  _ = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Bn1=Bn1_in)
        _, px_orc_in  = rk4_ramp_quad(electron, E0, dE, dE / L, L, Bn1_in, x0)
        _, px_orc_out = rk4_ramp_quad(electron, E0, dE, dE / L, L, Bn1_rep, x0)

        println("\n--- Accelerating cavity (10 -> 20 MeV, L=1 m, n_cells=50): Kn1 = 0.5 m^-2 ---")
        @printf("Beamlines reported Bn1 = %+.4e T/m (= Kn1*R_out); Kn1*R_in = %+.4e T/m\n", Bn1_rep, Bn1_in)
        @printf("Track Kn1=0.5          : px = %+.4e | RK4(R_in)  = %+.4e\n", v_kn1[2], px_orc_in)
        @printf("Track Bn1=Kn1*R_in     : px = %+.4e (diff from Kn1: %.2e)\n",
                v_bn1_in[2], abs(v_bn1_in[2] - v_kn1[2]))
        @printf("Track Bn1=reported     : px = %+.4e | RK4(R_out) = %+.4e (ratio rep/Kn1 = %.4f)\n",
                v_bn1_rep[2], px_orc_out, v_bn1_rep[2] / v_kn1[2])

        # 2. Solenoid Ksol = 0.3 m^-1
        Ksol = 0.3
        v_ksol, ele_ksol = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Ksol=Ksol)
        Bsol_rep = ele_ksol.Bsol
        Bsol_in  = Ksol * R_in
        v_bsol_rep, _ = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Bsol=Bsol_rep)
        v_bsol_in,  _ = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Bsol=Bsol_in)
        println("\n--- Accelerating cavity: Ksol = 0.3 m^-1 ---")
        @printf("Beamlines reported Bsol = %+.4e T (= Ksol*R_out); Ksol*R_in = %+.4e T\n", Bsol_rep, Bsol_in)
        @printf("Track Ksol=0.3         : px = %+.4e, py = %+.4e\n", v_ksol[2], v_ksol[4])
        @printf("Track Bsol=Ksol*R_in   : px = %+.4e (diff from Ksol: %.2e)\n",
                v_bsol_in[2], abs(v_bsol_in[2] - v_ksol[2]))
        @printf("Track Bsol=reported    : px = %+.4e, py = %+.4e (ratio rep/Ksol px = %.4f)\n",
                v_bsol_rep[2], v_bsol_rep[4], v_bsol_rep[2] / v_ksol[2])

        # 3. Dipole Kn0 = 1e-3 m^-1
        Kn0 = 1.0e-3
        v_kn0, ele_kn0 = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Kn0=Kn0)
        Bn0_rep = ele_kn0.Bn0
        Bn0_in  = Kn0 * R_in
        v_bn0_rep, _ = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Bn0=Bn0_rep)
        v_bn0_in,  _ = track_acc_cavity(electron, E0, dE, L, n_cells; x0=x0, Bn0=Bn0_in)
        println("\n--- Accelerating cavity: Kn0 = 1.0e-3 m^-1 ---")
        @printf("Beamlines reported Bn0 = %+.4e T (= Kn0*R_out); Kn0*R_in = %+.4e T\n", Bn0_rep, Bn0_in)
        @printf("Track Kn0=1e-3         : px = %+.4e\n", v_kn0[2])
        @printf("Track Bn0=Kn0*R_in     : px = %+.4e (diff from Kn0: %.2e)\n",
                v_bn0_in[2], abs(v_bn0_in[2] - v_kn0[2]))
        @printf("Track Bn0=reported     : px = %+.4e (ratio rep/Kn0 = %.4f)\n",
                v_bn0_rep[2], v_bn0_rep[2] / v_kn0[2])

        # 4. Controls: dE_ref = 0 (SaganCavity and SolenoidKick)
        println("\n--- Controls: dE_ref = 0 (10 MeV constant reference) ---")
        v_c_kn1, ele_c = track_acc_cavity(electron, E0, 0.0, L, n_cells; x0=x0, Kn1=Kn1)
        v_c_bn1, _     = track_acc_cavity(electron, E0, 0.0, L, n_cells; x0=x0, Bn1=ele_c.Bn1)
        @printf("CONTROL dE_ref=0 SaganCavity : Kn1 px=%+.4e, Bn1(rep) px=%+.4e (diff=%.2e)\n",
                v_c_kn1[2], v_c_bn1[2], abs(v_c_kn1[2] - v_c_bn1[2]))

        v_sk_kn1, ele_sk = track_acc_cavity(electron, E0, 0.0, L, n_cells;
                                            tm=SolenoidKick(order=4), x0=x0, Kn1=Kn1)
        v_sk_bn1, _      = track_acc_cavity(electron, E0, 0.0, L, n_cells;
                                            tm=SolenoidKick(order=4), x0=x0, Bn1=ele_sk.Bn1)
        @printf("CONTROL dE_ref=0 SolenoidKick: Kn1 px=%+.4e, Bn1(rep) px=%+.4e (diff=%.2e)\n",
                v_sk_kn1[2], v_sk_bn1[2], abs(v_sk_kn1[2] - v_sk_bn1[2]))

        oracle_ok = isapprox(v_bare[2], px_orc_bare; rtol=5e-4) &&
                    isapprox(v_kn1[2], px_orc_in; rtol=5e-4) &&
                    isapprox(v_bn1_rep[2], px_orc_out; rtol=5e-4)
        controls_ok = abs(v_c_kn1[2] - v_c_bn1[2]) < 1e-14 &&
                      abs(v_sk_kn1[2] - v_sk_bn1[2]) < 1e-14
        reproduced = isapprox(Bn1_rep, Kn1 * R_out; rtol=1e-12) &&
                     abs(v_kn1[2] - v_bn1_in[2]) < 1e-14 &&
                     abs(v_bn1_rep[2] - v_kn1[2]) / abs(v_kn1[2]) > 0.5 &&
                     abs(v_ksol[2] - v_bsol_in[2]) < 1e-14 &&
                     abs(v_bsol_rep[2] - v_ksol[2]) / abs(v_ksol[2]) > 0.2 &&
                     abs(v_kn0[2] - v_bn0_in[2]) < 1e-14 &&
                     abs(v_bn0_rep[2] - v_kn0[2]) / abs(v_kn0[2]) > 0.5

        println(oracle_ok && controls_ok && reproduced ? "\nDEFECT REPRODUCED" : "\nNOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |

