---
title: "TRK-31: SaganCavity transverse RF kicks use the β = 1 limit, omitting 1/β at edges and body RF defocusing"
hide:
  - toc
---

# TRK-31 — `SaganCavity` transverse RF kicks use the β = 1 limit, omitting 1/β at edges and body RF defocusing

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [src/kernels/sagan_cavity.jl:284–285](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L284-L285)<br>[src/kernels/sagan_cavity.jl:305–307](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L305-L307)<br>[:294–299](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L294-L299)<br>[src/kernels/sagan_cavity.jl:207–246](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L207-L246)<br>[src/kernels/sagan_cavity.jl:155–173](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L155-L173)<br>[src/kernels/rfcavity_kick.jl:130–134](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/rfcavity_kick.jl#L130-L134)<br>[docs/src/sagancavity-physics.md:54–84](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L54-L84)<br>[bmad/low_level/track_a_lcavity.f90:271–311](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/low_level/track_a_lcavity.f90#L271-L311)<br>[bmad/doc/fringe-fields.tex:440](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/doc/fringe-fields.tex#L440)<br>[docs/src/sagancavity-physics.md:16–21](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L16-L21)<br>[:138–142](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L138-L142) |

Tracking a sub-relativistic beam through a synchronous traveling-wave `RFCavity` with `SaganCavity` applies the β = 1 transverse RF limit, omitting 1/β from the radial and energy edge kicks and omitting the 1/(βγ)² body RF defocusing force (speed βc, Lorentz factor γ). Because the two edge kicks nearly cancel in a synchronous wave, off-crest tracking loses over 99.8% of the transverse RF force given by Maxwell–Lorentz integration. At 1.000 mm off axis, phase φ₀ = π/3, 0.1000 MV/m and 500.0 MHz, exit normalized horizontal momentum pₓ is +2.543 × 10⁻⁹ instead of −2.537 × 10⁻⁵ for a 250.0 MeV/c proton (β = 0.2575, 1.000 m) and −2.741 × 10⁻⁸ instead of −1.778 × 10⁻⁵ for a 1.000 MeV/c electron (β = 0.8905, 0.1500 m); relativistic electrons (≥ 100.0 MeV/c) agree within 0.1%.

Run `julia TRK-31.jl`.

??? example "Reproducer: TRK-31.jl"

    [Download TRK-31.jl](TRK-31.jl)

    ```julia
    # TRK-31: `SaganCavity` transverse RF kicks use the β = 1 limit, omitting 1/β at edges and body RF defocusing
    #
    # Tracking a sub-relativistic beam through a synchronous traveling-wave `RFCavity` with `SaganCavity`
    # applies the β = 1 transverse RF limit, omitting 1/β from the radial and energy edge kicks and
    # omitting the 1/(βγ)² body RF defocusing force (speed βc, Lorentz factor γ). Because the two edge
    # kicks nearly cancel in a synchronous wave, off-crest tracking loses over 99.8% of the transverse RF
    # force given by Maxwell–Lorentz integration. At 1.000 mm off axis, phase φ₀ = π/3, 0.1000 MV/m and
    # 500.0 MHz, exit normalized horizontal momentum pₓ is +2.543 × 10⁻⁹ instead of −2.537 × 10⁻⁵ for a
    # 250.0 MeV/c proton (β = 0.2575, 1.000 m) and −2.741 × 10⁻⁸ instead of −1.778 × 10⁻⁵ for a 1.000 MeV/c
    # electron (β = 0.8905, 0.1500 m); relativistic electrons (≥ 100.0 MeV/c) agree within 0.1%.
    #
    # The script compares SaganCavity against an independent time-domain RK4 Lorentz integration
    # through a paraxial Maxwell-consistent synchronous traveling-wave cavity with smooth tanh edges
    # (width 1.000 mm). It tests (1) a whole off-crest cavity (φ₀ = π/6, π/3, π/2, −π/3) for a
    # 250.0 MeV/c proton (β = 0.2575) and a 1.000 MeV/c injector electron (β = 0.8905), alongside
    # SolenoidKick and relativistic electron controls (100.0 MeV/c and 1.000 GeV/c); and (2) single
    # entrance edge kicks (radial Δpₓ and energy ΔE) comparing sagan_cavity_fringe! and on-crest exit
    # Δx directly against single-edge Lorentz integration to isolate the missing 1/β factor.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const f_rf = 500.0e6                 # RF frequency [Hz]
    const omega_rf = 2.0 * pi * f_rf     # [rad/s]
    const L_cav = 1.0                    # cavity length [m]
    const x0 = 1.0e-3                    # initial transverse offset [m]
    const c0 = C_LIGHT

    # Time-domain RK4 Lorentz integrator in SI units for a paraxial synchronous traveling wave:
    #   E0(s, t) = G_eff * f(s) * cos(omega * (t - s/(beta0*c)) + phi_wave),
    # with Maxwell-consistent paraxial fields through O(r) in (Er, Btheta) and O(r^2) in Ez:
    #   Ez(r, s, t) = E0 + (r^2 / 4) * ((1/c^2) d^2_t E0 - d^2_s E0),
    #   Er(r, s, t) = -(r / 2) * d_s E0,
    #   Btheta(r, s, t) = (r / (2 c^2)) * d_t E0.
    # Mode :cavity uses f(s) = (tanh(s/a) - tanh((s - L)/a)) / 2 over [-pad, L + pad] with a synchronous
    # traveling wave (k = omega / (beta0 c)).
    # Mode :single_edge uses f(s) = (1 + tanh(s/a)) / 2 over [-pad, +pad] with a spatially uniform phase
    # (k = 0) so the scalar potential vanishes on both sides of the edge and mechanical = canonical energy,
    # isolating both the 1/beta radial edge kick and its symplectic 1/beta energy partner.
    function lorentz_tw_rf(species, pc_eV, G_Vm, phi0_acc; mode=:cavity, L_eff=L_cav, x_init=x0,
                           a_edge=1.0e-3, pad=0.15, nsteps=30000)
        q_sign = Float64(chargeof(species))
        mc2_eV = Float64(massof(species))
        E0_eV = hypot(pc_eV, mc2_eV)
        beta0 = pc_eV / E0_eV
        v0 = beta0 * c0
        # PhaseRef.Accelerating gives energy gain +|q| V cos(phi0), so q*E_z > 0 at phi0 = 0.
        G_signed = q_sign * G_Vm

        s_start = -pad
        s_end = mode == :cavity ? (L_eff + pad) : pad
        # Reference time at s = 0 is t = 0, so a particle starting at s = s_start with z = 0 starts at:
        t_start = s_start / v0
        # Total flight time estimate for step size (integrate in time t, stopping cleanly at s_end).
        T_est = (s_end - s_start) / v0
        dt = T_est / nsteps

        # Envelope f(s) and its first two derivatives.
        @inline function envelope(s)
            if mode == :cavity
                t1 = tanh(s / a_edge)
                t2 = tanh((s - L_eff) / a_edge)
                s1 = 1.0 - t1^2
                s2 = 1.0 - t2^2
                f  = 0.5 * (t1 - t2)
                f1 = 0.5 * (s1 - s2) / a_edge
                f2 = -(t1 * s1 - t2 * s2) / a_edge^2
                return f, f1, f2
            else
                t1 = tanh(s / a_edge)
                s1 = 1.0 - t1^2
                f  = 0.5 * (1.0 + t1)
                f1 = 0.5 * s1 / a_edge
                f2 = -t1 * s1 / a_edge^2
                return f, f1, f2
            end
        end

        # Force F / (P0/t_unit) in normalized momentum u = p / P0 = (ux, us), with P0 = pc_eV / c [eV*s/m].
        # Since du/dt = (q*c / pc_eV) * (E + v x B) in eV/m units (E in V/m, c*B in V/m):
        k_wave = mode == :cavity ? (omega_rf / v0) : 0.0
        scale = q_sign * c0 / pc_eV
        inv_c2 = 1.0 / (c0 * c0)
        tilde_m = mc2_eV / pc_eV

        @inline function rhs(st, t)
            x, s, ux, us = st
            gam_p = hypot(hypot(ux, us), tilde_m) # E / (P0 c)
            vx = c0 * ux / gam_p
            vs = c0 * us / gam_p

            f, f1, f2 = envelope(s)
            psi = omega_rf * t - k_wave * s + phi0_acc
            sp_w, cp_w = sincos(psi)
            # E0 = G_signed * f * cos(psi)
            E0 = G_signed * f * cp_w
            dE0_ds = G_signed * (f1 * cp_w + f * k_wave * sp_w)
            dE0_dt = -G_signed * f * omega_rf * sp_w
            d2E0_ds2 = G_signed * (f2 * cp_w + 2.0 * f1 * k_wave * sp_w - f * k_wave^2 * cp_w)
            d2E0_dt2 = -G_signed * f * omega_rf^2 * cp_w

            # In plane y = 0: r = x, e_r = +e_x, e_theta = +e_y, so (v x B)_x = -vs * B_theta, (v x B)_s = +vx * B_theta.
            Er = -0.5 * x * dE0_ds
            Bth = 0.5 * x * inv_c2 * dE0_dt
            Ez = E0 + 0.25 * x^2 * (inv_c2 * d2E0_dt2 - d2E0_ds2)

            dux = scale * (Er - vs * Bth)
            dus = scale * (Ez + vx * Bth)
            return (vx, vs, dux, dus)
        end

        st = (x_init, s_start, 0.0, 1.0)
        t = t_start
        while st[2] < s_end
            # Adjust final step to land closely on s = s_end.
            gam_p = hypot(hypot(st[3], st[4]), tilde_m)
            vs = c0 * st[4] / gam_p
            h = min(dt, (s_end - st[2]) / vs)
            if h <= 1e-18
                break
            end
            k1 = rhs(st, t)
            k2 = rhs(st .+ (0.5 * h) .* k1, t + 0.5 * h)
            k3 = rhs(st .+ (0.5 * h) .* k2, t + 0.5 * h)
            k4 = rhs(st .+ h .* k3, t + h)
            st = st .+ (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
            t += h
        end

        xf, sf, uxf, usf = st
        # Exact drift from sf to s_end (residual < 1e-14 m).
        ds_rem = s_end - sf
        xf += ds_rem * (uxf / usf)
        p_tot = hypot(uxf, usf)
        E_f = hypot(p_tot * pc_eV, mc2_eV)
        return xf, uxf, p_tot - 1.0, E_f - E0_eV
    end

    # Analytic paraxial body RF defocusing over length L for a synchronous traveling wave:
    # dp_x/ds = -q G (omega / c) sin(phi) x / (2 (beta*gamma)^2 P0 c).
    function paraxial_body_px(species, pc_eV, G_Vm, phi0_acc, len)
        mc2_eV = Float64(massof(species))
        bg = pc_eV / mc2_eV
        return -(G_Vm * (omega_rf / c0) * sin(phi0_acc) * x0 * len) / (2.0 * bg^2 * pc_eV)
    end

    function track_cavity(species, pc_eV, G_Vm, phi0_acc, tm; L_eff=L_cav, pad=0.15)
        d1 = Drift(L=pad)
        cav = RFCavity(L=L_eff, voltage=G_Vm * L_eff, rf_frequency=f_rf,
                       zero_phase=PhaseRef.Accelerating, phi0=phi0_acc,
                       traveling_wave=true, tracking_method=tm)
        d2 = Drift(L=pad)
        bl = Beamline([d1, cav, d2]; species_ref=species, pc_ref=pc_eV)
        b = Bunch([x0 0.0 0.0 0.0 0.0 0.0]; species=species, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
        return vec(copy(b.coords.v))
    end

    # Direct call to sagan_cavity_fringe! for a single entrance edge (edge = +1) at phase phi0_acc.
    function direct_sagan_edge(species, pc_eV, G_Vm, phi0_acc)
        q_sign = Float64(chargeof(species))
        mc2_eV = Float64(massof(species))
        E0_eV = hypot(pc_eV, mc2_eV)
        a_anom = gyromagnetic_anomaly(species)
        # In SaganCavity, q_gradient = q * V / L and t_phi0 shifts negative charge by pi so q*G*cos(phi) > 0 at phi0=0.
        phi_eff = q_sign > 0 ? phi0_acc : (phi0_acc + pi)
        b = Bunch([x0 0.0 0.0 0.0 0.0 0.0]; species=species, p_over_q_ref=pc_eV / (q_sign * c0))
        BeamTracking.sagan_cavity_fringe!(1, b.coords, a_anom, q_sign * G_Vm, omega_rf,
                                          phi_eff / omega_rf, 0.0, mc2_eV, pc_eV, +1)
        v = vec(copy(b.coords.v))
        E_f = hypot((1.0 + v[6]) * pc_eV, mc2_eV)
        return v[2], E_f - E0_eV
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        proton = Species("proton")
        electron = Species("electron")

        # 1. Whole traveling-wave cavity off crest: 250 MeV/c proton (beta = 0.2575), G = 0.1 MV/m, L = 1 m.
        pc_p = 250.0e6
        G_lo = 0.1e6
        beta_p = pc_p / hypot(pc_p, Float64(massof(proton)))
        @printf("\n--- Whole synchronous TW cavity: proton pc=%.1f MeV/c (beta=%.4f), G=%.2f MV/m, L=%.1f m ---\n",
                pc_p / 1e6, beta_p, G_lo / 1e6, L_cav)
        p_ratios = Float64[]
        for (lbl, phi) in (("pi/6", pi/6), ("pi/3", pi/3), ("pi/2", pi/2), ("-pi/3", -pi/3))
            v_sg = track_cavity(proton, pc_p, G_lo, phi, SaganCavity())
            v_sk = track_cavity(proton, pc_p, G_lo, phi, SolenoidKick(order=4))
            _, px_lr, d_lr, _ = lorentz_tw_rf(proton, pc_p, G_lo, phi; mode=:cavity)
            px_an = paraxial_body_px(proton, pc_p, G_lo, phi, L_cav)
            rat = v_sg[2] / px_lr
            push!(p_ratios, abs(rat))
            @printf("phi0=%-5s | px Sagan=%+.4e Lorentz=%+.4e paraxial=%+.4e SolKick=%+.4e | Sagan/Lor=%+.3e | d_sg=%+.4e d_lr=%+.4e\n",
                    lbl, v_sg[2], px_lr, px_an, v_sk[2], rat, v_sg[6], d_lr)
        end
        # Check n_cells = 40 invariance at phi0 = pi/3.
        v_sg40 = track_cavity(proton, pc_p, G_lo, pi/3, SaganCavity(n_cells=40))
        @printf("phi0=pi/3 SaganCavity(n_cells=40): px=%+.4e (unchanged)\n", v_sg40[2])

        # 2. Whole cavity: 1 MeV/c injector electron (beta = 0.8905), G = 0.10 MV/m, L = 0.15 m, phi0 = pi/3.
        pc_e1 = 1.0e6
        L_e1 = 0.15
        beta_e1 = pc_e1 / hypot(pc_e1, Float64(massof(electron)))
        v_e1_sg = track_cavity(electron, pc_e1, G_lo, pi/3, SaganCavity(); L_eff=L_e1)
        v_e1_sk = track_cavity(electron, pc_e1, G_lo, pi/3, SolenoidKick(order=4); L_eff=L_e1)
        _, px_e1_lr, d_e1_lr, _ = lorentz_tw_rf(electron, pc_e1, G_lo, pi/3; mode=:cavity, L_eff=L_e1)
        px_e1_an = paraxial_body_px(electron, pc_e1, G_lo, pi/3, L_e1)
        @printf("\n--- Whole cavity: electron pc=%.1f MeV/c (beta=%.4f), G=%.2f MV/m, L=%.2f m, phi0=pi/3 ---\n",
                pc_e1 / 1e6, beta_e1, G_lo / 1e6, L_e1)
        @printf("px Sagan=%+.4e Lorentz=%+.4e paraxial=%+.4e SolKick=%+.4e | Sagan/Lor=%+.3e | d_sg=%+.4e d_lr=%+.4e\n",
                v_e1_sg[2], px_e1_lr, px_e1_an, v_e1_sk[2], v_e1_sg[2] / px_e1_lr, v_e1_sg[6], d_e1_lr)

        # 3. Relativistic electron controls (100 MeV/c on crest & 1 GeV/c off crest at 20 MV/m).
        pc_e100 = 100.0e6
        v_e100_sg = track_cavity(electron, pc_e100, 1.0e6, 0.0, SaganCavity())
        x_e100_lr, px_e100_lr, _, _ = lorentz_tw_rf(electron, pc_e100, 1.0e6, 0.0; mode=:cavity)
        @printf("\n--- Relativistic controls ---\n")
        @printf("CONTROL electron 100 MeV/c on crest (G=1 MV/m): dx Sagan=%+.4e Lorentz=%+.4e (ratio=%.4f) | px Sagan=%+.4e Lorentz=%+.4e (ratio=%.4f)\n",
                v_e100_sg[1] - x0, x_e100_lr - x0, (v_e100_sg[1] - x0) / (x_e100_lr - x0),
                v_e100_sg[2], px_e100_lr, v_e100_sg[2] / px_e100_lr)

        pc_e1g = 1.0e9
        v_e1g_sg = track_cavity(electron, pc_e1g, 20.0e6, pi/6, SaganCavity())
        _, px_e1g_lr, _, _ = lorentz_tw_rf(electron, pc_e1g, 20.0e6, pi/6; mode=:cavity)
        @printf("CONTROL electron 1 GeV/c phi0=pi/6 (G=20 MV/m): px Sagan=%+.4e Lorentz=%+.4e (ratio=%.4f)\n",
                v_e1g_sg[2], px_e1g_lr, v_e1g_sg[2] / px_e1g_lr)

        # 4. Single-edge 1/beta isolation (both radial kick dpx and energy kick dE) at phi0 = pi/3.
        # For a single rising edge with k = 0 over [-pad, +pad] (pad = 0.004 m, a = 0.1 mm, G = 10 kV/m):
        # in the body [0, pad], Er = 0 and B_theta = -(r/(2c^2)) G omega sin(omega t + phi), and the
        # particle crosses from t = 0 to t_pad = pad/(beta c), so we subtract the exact analytic body
        # integrals of -v_s B_theta (for px) and (1 - (x^2/4)(omega/c)^2) G cos(omega t + phi) (for dE).
        @printf("\n--- Single entrance edge isolation (phi0=pi/3, G=10 kV/m): kernel / Lorentz vs beta ---\n")
        edge_ok = true
        for (lbl, sp_i, pc_i) in (("proton 250 MeV/c", proton, 250.0e6),
                                  ("electron 1 MeV/c", electron, 1.0e6),
                                  ("electron 100 MeV/c", electron, 100.0e6))
            mc2_i = Float64(massof(sp_i))
            beta_i = pc_i / hypot(pc_i, mc2_i)
            G_lin = 1.0e4
            pad_e = 0.004
            _, px_tot, _, dE_tot = lorentz_tw_rf(sp_i, pc_i, G_lin, pi/3;
                                                 mode=:single_edge, a_edge=1.0e-4, pad=pad_e, nsteps=20000)
            # On-axis (x = 0) run with identical tanh profile cancels the O(a^2) on-axis edge integral cleanly.
            _, _, _, dE_axis = lorentz_tw_rf(sp_i, pc_i, G_lin, pi/3;
                                             mode=:single_edge, x_init=0.0, a_edge=1.0e-4, pad=pad_e, nsteps=20000)
            # Exact body integrals on [0, pad_e] for k = 0, psi(s) = phi0 + omega*s/(beta*c):
            psi0 = pi / 3
            psi1 = psi0 + omega_rf * pad_e / (beta_i * c0)
            int_cos = (beta_i * c0 / omega_rf) * (sin(psi1) - sin(psi0))
            int_sin = -(beta_i * c0 / omega_rf) * (cos(psi1) - cos(psi0))
            # Body px from -v_s B_theta = +(r/(2c^2)) v_s G omega sin(psi), integrated over dt = ds/v_s:
            px_body_k0 = (0.5 * x0 * G_lin * omega_rf / (c0 * pc_i)) * int_sin
            px_edge_lr = px_tot - px_body_k0
            # Off-axis O(x^2) body energy contribution from -(x^2/4)*(omega/c)^2 * G * cos(psi) over [0, pad_e]:
            dE_body_x2 = -0.25 * x0^2 * (omega_rf / c0)^2 * G_lin * int_cos
            dE_edge_lr = (dE_tot - dE_axis) - dE_body_x2

            px_edge_sg, dE_edge_sg = direct_sagan_edge(sp_i, pc_i, G_lin, pi/3)
            r_px = px_edge_sg / px_edge_lr
            r_dE = dE_edge_sg / dE_edge_lr
            @printf("%-18s beta=%.4f | px Sagan=%+.4e Lor=%+.4e (rat=%.4f) | dE Sagan=%+.4e Lor=%+.4e (rat=%.4f)\n",
                    lbl, beta_i, px_edge_sg, px_edge_lr, r_px, dE_edge_sg, dE_edge_lr, r_dE)
            edge_ok &= isapprox(r_px, beta_i; rtol=5e-3) && isapprox(r_dE, beta_i; rtol=5e-3)
        end

        # Whole-cavity on-crest dx at G = 1 kV/m isolates the entrance radial 1/beta kick via track! alone.
        G_on = 1.0e3
        v_p0_sg = track_cavity(proton, pc_p, G_on, 0.0, SaganCavity())
        x_p0_lr, _, _, _ = lorentz_tw_rf(proton, pc_p, G_on, 0.0; mode=:cavity)
        dx_rat_p = (v_p0_sg[1] - x0) / (x_p0_lr - x0)
        @printf("Public on-crest dx (proton 250 MeV/c, G=1 kV/m): Sagan=%+.4e Lorentz=%+.4e (ratio=%.4f vs beta=%.4f)\n",
                v_p0_sg[1] - x0, x_p0_lr - x0, dx_rat_p, beta_p)

        controls_ok = isapprox((v_e100_sg[1] - x0) / (x_e100_lr - x0), 1.0; rtol=5e-3) &&
                      isapprox(v_e100_sg[2] / px_e100_lr, 1.0; rtol=5e-3) &&
                      isapprox(v_e1g_sg[2] / px_e1g_lr, 1.0; rtol=5e-3)

        reproduced = all(r -> r < 5e-4, p_ratios) &&
                     abs(v_e1_sg[2] / px_e1_lr) < 2e-3 &&
                     edge_ok &&
                     isapprox(dx_rat_p, beta_p; rtol=1e-2)

        println(controls_ok && reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">radial edge kick missing 1/beta</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | BeamTracking main (`b4cc40a246ed71dbaf2fb5f7f77e7c96f0b39919`), BeamTracking main (0.9.2), Julia 1.13.4, CPU, Float64 |
| Found<br><small class="bb-scope">energy edge partner and missing body RF defocusing</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |

