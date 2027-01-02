---
title: "TRK-38: Default SaganCavity() throws MethodError on round for TPS, BatchParam or TimeDependentParam RF parameters"
hide:
  - toc
---

# TRK-38 — Default `SaganCavity()` throws `MethodError` on `round` for `TPS`, `BatchParam` or `TimeDependentParam` RF parameters

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Discussed in | [[gh:https://github.com/bmad-sim/BeamTracking.jl/issues/430]] |
| Source | [src/rf.jl:18–32](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L18-L32)<br>[:31](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L31)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:337–345](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L337-L345)<br>[Beamlines src/tracking_methods.jl:120–123](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/tracking_methods.jl#L120-L123)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:82–83](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L82-L83)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:225](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L225)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:375–385](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L375-L385)<br>[:379](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L379)<br>[test/tpsa_interface_test.jl:22](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/test/tpsa_interface_test.jl#L22)<br>[AGENTS.md:333–334](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/AGENTS.md#L333-L334) |

Tracking an `RFCavity` with the default `SaganCavity()` (`n_cells = -1`) throws `MethodError: no method matching round(...)` whenever any RF parameter—`voltage`, `phi0`, or `rf_frequency`—is a `GTPSA.TPS`, `BatchParam`, or `TimeDependentParam`. Because `Beamlines.RFParams` promotes `rate`, `voltage`, and `phi0` to a common parameter type, even a constant frequency becomes that non-scalar type, and `rf_step_calc` calls `round(rf_omega * L_act / (pi * C_LIGHT))` when `n_cells < 0` (including at `L = 0`). Setting an explicit cell count (`SaganCavity(n_cells = 7)` or `n_cells = 0`), placing the non-scalar knob only on a non-RF parameter (`Kn1`), or tracking under `SolenoidKick()` or `DriftKick()` succeeds across all three parameter types and matches finite-difference, `ForwardDiff`, and scalar controls. For a 2.000 GeV electron in a 0.5000 m, 1.300 GHz, 1.000 MV cavity at `phi0 = 0.3000 rad`, `SaganCavity(n_cells = 7)` recovers `∂δ/∂V = +4.850 × 10⁻¹⁰ V⁻¹`, `∂δ/∂φ₀ = −1.215 × 10⁻⁴ rad⁻¹`, and `∂δ/∂f = +5.094 × 10⁻¹⁵ Hz⁻¹` in `GTPSA` (agreeing with central differences and `ForwardDiff`), as well as exact batched (`BatchParam`) and time-dependent (`TimeDependentParam`) exit momenta, whereas default `SaganCavity()` throws `MethodError` on all nine RF combinations.

Run `julia TRK-38.jl`.

??? example "Reproducer: TRK-38.jl"

    [Download TRK-38.jl](TRK-38.jl)

    ```julia
    # TRK-38: Default `SaganCavity()` throws `MethodError` on `round` for `TPS`, `BatchParam` or `TimeDependentParam` RF parameters
    #
    # Tracking an `RFCavity` with the default `SaganCavity()` (`n_cells = -1`) throws `MethodError: no
    # method matching round(...)` whenever any RF parameter—`voltage`, `phi0`, or `rf_frequency`—is a
    # `GTPSA.TPS`, `BatchParam`, or `TimeDependentParam`. Because `Beamlines.RFParams` promotes
    # `rate`, `voltage`, and `phi0` to a common parameter type, even a constant frequency becomes that
    # non-scalar type, and `rf_step_calc` calls `round(rf_omega * L_act / (pi * C_LIGHT))` when
    # `n_cells < 0` (including at `L = 0`). Setting an explicit cell count (`SaganCavity(n_cells = 7)`
    # or `n_cells = 0`), placing the non-scalar knob only on a non-RF parameter (`Kn1`), or tracking
    # under `SolenoidKick()` or `DriftKick()` succeeds across all three parameter types and matches
    # finite-difference, `ForwardDiff`, and scalar controls. For a 2.000 GeV electron in a 0.5000 m,
    # 1.300 GHz, 1.000 MV cavity at `phi0 = 0.3000 rad`, `SaganCavity(n_cells = 7)` recovers
    # `∂δ/∂V = +4.850 × 10⁻¹⁰ V⁻¹`, `∂δ/∂φ₀ = −1.215 × 10⁻⁴ rad⁻¹`, and
    # `∂δ/∂f = +5.094 × 10⁻¹⁵ Hz⁻¹` in `GTPSA` (agreeing with central differences and `ForwardDiff`),
    # as well as exact batched (`BatchParam`) and time-dependent (`TimeDependentParam`) exit momenta,
    # whereas default `SaganCavity()` throws `MethodError` on all nine RF combinations.
    #
    # Tests default `SaganCavity()` (`n_cells = -1`) against `SaganCavity(n_cells = 7)`,
    # `SaganCavity(n_cells = 0)`, `SolenoidKick()` and `DriftKick()` for `voltage`, `phi0`,
    # `rf_frequency`, and non-RF control `Kn1` supplied as `GTPSA.TPS64`, `BatchParam`, and
    # `TimeDependentParam` (plus `L = 0`, `ForwardDiff.Dual`, and plain `Float64` controls).
    using BeamTracking, Beamlines, GTPSA, ForwardDiff, AtomicAndPhysicalConstants, Printf

    const electron = Species("electron")
    const E_ref = 2.0e9      # total reference energy [eV]
    const Ld = 0.1           # upstream drift [m]
    const Lc = 0.5           # cavity length [m]
    const V0 = 1.0e6         # nominal voltage [V]
    const f0 = 1.3e9         # nominal RF frequency [Hz]
    const phi_nom = 0.3      # nominal phase [rad]
    const v_in = [1e-3 2e-4 -5e-4 1e-4 2e-3 0.0]

    function make_line(tm; V=V0, f=f0, phi0=phi_nom, L=Lc, Kn1=nothing)
        kw = isnothing(Kn1) ? (;) : (; Kn1=Kn1)
        cav = RFCavity(; L=L, voltage=V, rf_frequency=f, phi0=phi0, tracking_method=tm, kw...)
        return Beamline([Drift(L=Ld), cav]; species_ref=electron, E_ref=E_ref)
    end

    function track_scalar(tm; V=V0, f=f0, phi0=phi_nom, L=Lc, Kn1=nothing, v0=v_in)
        bl = make_line(tm; V=V, f=f, phi0=phi0, L=L, Kn1=Kn1)
        b = Bunch(copy(v0); species=electron, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        @assert all(==(BeamTracking.STATE_ALIVE), b.coords.state)
        return copy(b.coords.v)
    end

    function attempt(fn)
        try
            return fn()
        catch err
            return String(first(split(sprint(showerror, err), '\n')))
        end
    end

    is_round_methoderror(s) = s isa String && occursin("MethodError: no method matching round(", s)

    function short_err(s)
        m = match(r"MethodError: no method matching round\((::[^,{]+)", s)
        return isnothing(m) ? s : "MethodError: no method matching round(" * m.captures[1] * ", ::RoundingMode{:Nearest})"
    end

    function central_diff(tm, knob)
        if knob == :voltage
            h = 1.0e3
            vp = track_scalar(tm; V=V0 + h)[1, 6]
            vm = track_scalar(tm; V=V0 - h)[1, 6]
            return (vp - vm) / (2h)
        elseif knob == :phi0
            h = 1.0e-4
            vp = track_scalar(tm; phi0=phi_nom + h)[1, 6]
            vm = track_scalar(tm; phi0=phi_nom - h)[1, 6]
            return (vp - vm) / (2h)
        elseif knob == :rf_frequency
            h = 1.0e6
            vp = track_scalar(tm; f=f0 + h)[1, 6]
            vm = track_scalar(tm; f=f0 - h)[1, 6]
            return (vp - vm) / (2h)
        else
            h = 1.0e-5
            vp = track_scalar(tm; Kn1=0.1 + h)[1, 2]
            vm = track_scalar(tm; Kn1=0.1 - h)[1, 2]
            return (vp - vm) / (2h)
        end
    end

    function fdiff_deriv(tm, knob)
        fn(s) = begin
            bl = if knob == :voltage
                make_line(tm; V=s)
            elseif knob == :phi0
                make_line(tm; phi0=s)
            elseif knob == :rf_frequency
                make_line(tm; f=s)
            else
                make_line(tm; Kn1=s)
            end
            b = Bunch(Matrix{typeof(s)}(v_in); species=electron, p_over_q_ref=bl.p_over_q_ref)
            track!(b, bl)
            return knob == :Kn1 ? b.coords.v[1, 2] : b.coords.v[1, 6]
        end
        x0 = knob == :voltage ? V0 : (knob == :phi0 ? phi_nom : (knob == :rf_frequency ? f0 : 0.1))
        return ForwardDiff.derivative(fn, x0)
    end

    function entrance_particle_time()
        bl_d = Beamline([Drift(L=Ld)]; species_ref=electron, E_ref=E_ref)
        b = Bunch(copy(v_in); species=electron, p_over_q_ref=bl_d.p_over_q_ref)
        track!(b, bl_d)
        z_ent = b.coords.v[1, 5]
        d_ent = b.coords.v[1, 6]
        mc2 = Float64(massof(electron))
        P0 = sqrt(E_ref^2 - mc2^2)
        P = (1.0 + d_ent) * P0
        v_part = C_LIGHT * P / hypot(P, mc2)
        return b.t_ref - z_ent / v_part
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking),
                ", Beamlines ", pkgversion(Beamlines),
                ", GTPSA ", pkgversion(GTPSA),
                ", ForwardDiff ", pkgversion(ForwardDiff),
                ", Julia ", VERSION)

        d = Descriptor(6, 1; np=1, po=1)
        x = vars(d)
        k = only(prms(d))

        # Show RFParams promotion of constant Float64 rf_frequency when voltage is non-scalar.
        c_tps = RFCavity(L=Lc, voltage=V0 + k, rf_frequency=f0, phi0=phi_nom)
        c_bat = RFCavity(L=Lc, voltage=BatchParam([1.0e6, 2.0e6]), rf_frequency=f0, phi0=phi_nom)
        c_tdp = RFCavity(L=Lc, voltage=V0 * (1.0 + 1.0e3 * Time()), rf_frequency=f0, phi0=phi_nom)
        promo_ok = (c_tps.rf_frequency isa TPS64) &&
                   (c_bat.rf_frequency isa BatchParam) &&
                   (c_tdp.rf_frequency isa TimeDependentParam)
        println("RFParams promotion of constant rf_frequency=1.3e9 Hz:")
        println("  voltage::TPS64              -> typeof(rf_frequency) = ", typeof(c_tps.rf_frequency))
        println("  voltage::BatchParam         -> typeof(rf_frequency) = ", typeof(c_bat.rf_frequency))
        println("  voltage::TimeDependentParam -> typeof(rf_frequency) = ", nameof(typeof(c_tdp.rf_frequency)))

        methods = (("Sagan()", SaganCavity()),
                   ("Sagan(n_cells=7)", SaganCavity(n_cells=7)),
                   ("Sagan(n_cells=0)", SaganCavity(n_cells=0)),
                   ("SolenoidKick()", SolenoidKick()),
                   ("DriftKick()", DriftKick()))
        rf_knobs = (:voltage, :phi0, :rf_frequency)
        all_knobs = (rf_knobs..., :Kn1)

        # 1. GTPSA.TPS matrix
        println("\n--- GTPSA.TPS64 knobs (d(delta)/dk for RF knobs, d(px)/dk for Kn1) ---")
        tps_ok = true
        for knob in all_knobs
            for (lbl, tm) in methods
                r = attempt() do
                    bl = if knob == :voltage
                        make_line(tm; V=V0 + k)
                    elseif knob == :phi0
                        make_line(tm; phi0=phi_nom + k)
                    elseif knob == :rf_frequency
                        make_line(tm; f=f0 + k)
                    else
                        make_line(tm; Kn1=0.1 + k)
                    end
                    v0_tps = permutedims(vec(v_in) .+ x)
                    b = Bunch(v0_tps; species=electron, p_over_q_ref=bl.p_over_q_ref)
                    track!(b, bl)
                    return knob == :Kn1 ? b.coords.v[1, 2][7] : b.coords.v[1, 6][7]
                end
                if lbl == "Sagan()" && knob in rf_knobs
                    println("TPS ", rpad(string(knob), 13), " ", rpad(lbl, 17), ": ", short_err(r))
                    tps_ok &= is_round_methoderror(r)
                else
                    fd = central_diff(tm, knob)
                    fdiff = fdiff_deriv(tm, knob)
                    rel_fd = abs(r - fd) / max(abs(fd), 1e-30)
                    rel_ad = abs(r - fdiff) / max(abs(fdiff), 1e-30)
                    @printf("TPS %-13s %-17s: %+.6e (FD %+.6e, rel=%.2e; FDiff rel=%.2e)\n",
                            string(knob), lbl, r, fd, rel_fd, rel_ad)
                    tps_ok &= !(r isa String) && rel_fd < 1e-6 && rel_ad < 1e-12
                end
            end
        end
        # ForwardDiff works on default SaganCavity() for all three RF knobs.
        fdiff_def_ok = true
        for knob in rf_knobs
            ad = fdiff_deriv(SaganCavity(), knob)
            fd = central_diff(SaganCavity(), knob)
            rel = abs(ad - fd) / max(abs(fd), 1e-30)
            @printf("CONTROL ForwardDiff %-13s Sagan(): %+.6e (FD %+.6e, rel=%.2e)\n",
                    string(knob), ad, fd, rel)
            fdiff_def_ok &= rel < 1e-6
        end
        # L = 0 also hits rf_step_calc at sagancavity_bl.jl:225.
        r_tps_L0 = attempt() do
            bl = make_line(SaganCavity(); V=V0 + k, L=0.0)
            b = Bunch(permutedims(vec(v_in) .+ x); species=electron, p_over_q_ref=bl.p_over_q_ref)
            track!(b, bl)
        end
        println("TPS voltage       Sagan() L=0      : ", short_err(r_tps_L0))
        tps_ok &= is_round_methoderror(r_tps_L0)

        # 2. BatchParam matrix
        println("\n--- BatchParam knobs (2-particle batch vs scalar controls) ---")
        batch_ok = true
        v_in2 = vcat(v_in, v_in)
        for knob in all_knobs
            for (lbl, tm) in methods
                r = attempt() do
                    bl = if knob == :voltage
                        make_line(tm; V=BatchParam([1.0e6, 2.0e6]))
                    elseif knob == :phi0
                        make_line(tm; phi0=BatchParam([0.3, 0.4]))
                    elseif knob == :rf_frequency
                        make_line(tm; f=BatchParam([1.3e9, 1.4e9]))
                    else
                        make_line(tm; Kn1=BatchParam([0.1, 0.2]))
                    end
                    b = Bunch(copy(v_in2); species=electron, p_over_q_ref=bl.p_over_q_ref)
                    track!(b, bl)
                    return knob == :Kn1 ? copy(b.coords.v[:, 2]) : copy(b.coords.v[:, 6])
                end
                if lbl == "Sagan()" && knob in rf_knobs
                    println("Batch ", rpad(string(knob), 13), " ", rpad(lbl, 17), ": ", short_err(r))
                    batch_ok &= is_round_methoderror(r)
                else
                    s1, s2 = if knob == :voltage
                        (track_scalar(tm; V=1.0e6)[1, 6], track_scalar(tm; V=2.0e6)[1, 6])
                    elseif knob == :phi0
                        (track_scalar(tm; phi0=0.3)[1, 6], track_scalar(tm; phi0=0.4)[1, 6])
                    elseif knob == :rf_frequency
                        (track_scalar(tm; f=1.3e9)[1, 6], track_scalar(tm; f=1.4e9)[1, 6])
                    else
                        (track_scalar(tm; Kn1=0.1)[1, 2], track_scalar(tm; Kn1=0.2)[1, 2])
                    end
                    err = max(abs(r[1] - s1), abs(r[2] - s2))
                    @printf("Batch %-13s %-17s: [%+.6e, %+.6e] (max |diff vs scalar|=%.2e)\n",
                            string(knob), lbl, r[1], r[2], err)
                    batch_ok &= !(r isa String) && err <= 1e-15
                end
            end
        end
        r_bat_L0 = attempt() do
            bl = make_line(SaganCavity(); V=BatchParam([1.0e6, 2.0e6]), L=0.0)
            b = Bunch(copy(v_in2); species=electron, p_over_q_ref=bl.p_over_q_ref)
            track!(b, bl)
        end
        println("Batch voltage       Sagan() L=0      : ", short_err(r_bat_L0))
        batch_ok &= is_round_methoderror(r_bat_L0)

        # 3. TimeDependentParam matrix
        println("\n--- TimeDependentParam knobs (vs scalar evaluated at particle entrance time) ---")
        t_part = entrance_particle_time()
        @printf("Particle arrival time at cavity entrance: t_part = %.6e s\n", t_part)
        tdp_ok = true
        for knob in all_knobs
            for (lbl, tm) in methods
                r = attempt() do
                    bl = if knob == :voltage
                        make_line(tm; V=V0 * (1.0 + 1.0e6 * Time()))
                    elseif knob == :phi0
                        make_line(tm; phi0=phi_nom + 1.0e6 * Time())
                    elseif knob == :rf_frequency
                        make_line(tm; f=f0 * (1.0 + 1.0e6 * Time()))
                    else
                        make_line(tm; Kn1=0.1 + 1.0e6 * Time())
                    end
                    b = Bunch(copy(v_in); species=electron, p_over_q_ref=bl.p_over_q_ref)
                    track!(b, bl)
                    return knob == :Kn1 ? b.coords.v[1, 2] : b.coords.v[1, 6]
                end
                if lbl == "Sagan()" && knob in rf_knobs
                    println("TDP ", rpad(string(knob), 13), " ", rpad(lbl, 17), ": ", short_err(r))
                    tdp_ok &= is_round_methoderror(r)
                else
                    s_ref = if knob == :voltage
                        track_scalar(tm; V=V0 * (1.0 + 1.0e6 * t_part))[1, 6]
                    elseif knob == :phi0
                        track_scalar(tm; phi0=phi_nom + 1.0e6 * t_part)[1, 6]
                    elseif knob == :rf_frequency
                        track_scalar(tm; f=f0 * (1.0 + 1.0e6 * t_part))[1, 6]
                    else
                        track_scalar(tm; Kn1=0.1 + 1.0e6 * t_part)[1, 2]
                    end
                    err = abs(r - s_ref)
                    @printf("TDP %-13s %-17s: %+.6e (scalar at t_part %+.6e, diff=%.2e)\n",
                            string(knob), lbl, r, s_ref, err)
                    tdp_ok &= !(r isa String) && err <= 1e-14
                end
            end
        end
        r_tdp_L0 = attempt() do
            bl = make_line(SaganCavity(); V=V0 * (1.0 + 1.0e6 * Time()), L=0.0)
            b = Bunch(copy(v_in); species=electron, p_over_q_ref=bl.p_over_q_ref)
            track!(b, bl)
        end
        println("TDP voltage       Sagan() L=0      : ", short_err(r_tdp_L0))
        tdp_ok &= is_round_methoderror(r_tdp_L0)

        # 4. Plain Float64 control on default SaganCavity()
        v_plain = track_scalar(SaganCavity())
        plain_ok = isapprox(v_plain[1, 6], track_scalar(SaganCavity(n_cells=4))[1, 6]; atol=1e-15)
        @printf("\nCONTROL plain Float64 Sagan(): delta=%+.6e (matches explicit n_cells=4: %s)\n",
                v_plain[1, 6], plain_ok)

        println(promo_ok && tps_ok && fdiff_def_ok && batch_ok && tdp_ok && plain_ok ?
                "\nDEFECT REPRODUCED" : "\nNOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |

