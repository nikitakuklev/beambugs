---
title: "COL-19: RK4 tracking ignores the radiation damping and fluctuation switches"
hide:
  - toc
---

# COL-19 — `RK4` tracking ignores the radiation damping and fluctuation switches

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [`ext/BeamTrackingBeamlinesExt/rk4_bl.jl:1`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L1)<br>[`4–18`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L4-L18)<br>[`rk4_bl.jl:67–70`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L67-L70)<br>[`src/kernels/runge_kutta.jl:90`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/runge_kutta.jl#L90)<br>[`runge_kutta.jl:282–290`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/runge_kutta.jl#L282-L290)<br>[`bendkick_bl.jl:41`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L41)<br>[`exact_bl.jl:38`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L38)<br>[`83`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L83)<br>[`matrixkick_bl.jl:26`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/matrixkick_bl.jl#L26)<br>[`driftkick_bl.jl:26`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl#L26)<br>[`solenoidkick_bl.jl:25`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl#L25)<br>[`implicit_bl.jl:51`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/implicit_bl.jl#L51)<br>[`test/RungeKuttaTracking_test.jl:403–418`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/test/RungeKuttaTracking_test.jl#L403-L418)<br>[`src/universal.jl:77–78`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/universal.jl#L77-L78)<br>[`190–191`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/universal.jl#L190-L191)<br>[`docs/src/tracking-methods.md:49–51`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/tracking-methods.md#L49-L51)<br>[`166–174`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/tracking-methods.md#L166-L174)<br>[`src/element_kinds.jl:11–12`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element_kinds.jl#L11-L12) |

An element tracked with `RK4()` ignores its `rad_damping` and `rad_fluctuations` switches: tracking accepts them without a warning and returns exit coordinates bitwise identical to radiation off. For 5.000 GeV electrons in a 2.000 m sector dipole of curvature g = 0.05000 m⁻¹, the analytic mean energy loss C_γE⁴g²L/(2π) is 44.00 keV, where C_γ = 8.846 × 10⁻⁵ m GeV⁻³, E is the total energy and L the length, and the synchrotron photon spectrum gives a 28.41 keV rms energy spread. `RK4()` gives zero for both. `BendKick()` and `Exact()` reproduce both values on the same element; `RK4()` also drops the radiation of a quadrupole multipole (L = 0.1000 m, Kn1 = 2.000 m⁻², x = 5.000 mm, where `MatrixKick()` and `DriftKick()` reproduce the −0.08741 keV focused-orbit mean loss and 0.5654 keV rms spread, −0.08800 keV and 0.5682 keV at constant x) and of a dipole field supplied through a custom field function.

Run `julia COL-19.jl`.

??? example "Reproducer: COL-19.jl"

    [Download COL-19.jl](COL-19.jl)

    ```julia
    # COL-19: `RK4` tracking ignores the radiation damping and fluctuation switches
    #
    # An element tracked with `RK4()` ignores its `rad_damping` and `rad_fluctuations` switches:
    # tracking accepts them without a warning and returns exit coordinates bitwise identical to
    # radiation off. For 5.000 GeV electrons in a 2.000 m sector dipole of curvature g = 0.05000 m⁻¹, the
    # analytic mean energy loss C_γE⁴g²L/(2π) is 44.00 keV, where C_γ = 8.846 × 10⁻⁵ m GeV⁻³, E is the
    # total energy and L the length, and the synchrotron photon spectrum gives a 28.41 keV rms energy
    # spread. `RK4()` gives zero for both. `BendKick()` and `Exact()` reproduce both values on the same
    # element; `RK4()` also drops the radiation of a quadrupole multipole (L = 0.1000 m, Kn1 = 2.000
    # m⁻², x = 5.000 mm, where `MatrixKick()` and `DriftKick()` reproduce the −0.08741 keV
    # focused-orbit mean loss and 0.5654 keV rms spread, −0.08800 keV and 0.5682 keV at constant x) and
    # of a dipole field supplied through a custom field function.
    #
    # The script imports `BeamTracking`, `Beamlines` and `AtomicAndPhysicalConstants` directly. It
    # tracks 16384 on-axis electrons through one sector dipole without fringes with `RK4()`,
    # `BendKick()` and `Exact()`, for each combination of the two switches, and compares the mean and
    # rms energy change with the analytic loss and spread. It then tracks 16384 off-axis electrons
    # (x = 5 mm) through a 0.1 m quadrupole (Kn1 = 2 m⁻²) with `RK4()`, `MatrixKick()` and
    # `DriftKick()`, and finally repeats the `RK4()` dipole case with the whole dipole field supplied by
    # a custom field function, after checking that this function bends the orbit.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, LinearAlgebra, Logging, Printf, Random, Statistics
    const BT = BeamTracking

    BLAS.set_num_threads(1)
    Threads.nthreads() == 1 || error("Run with JULIA_NUM_THREADS=1")

    const E0_EV = 5.0e9               # total electron energy
    const MC2_EV = 510998.95069       # electron rest energy, CODATA 2022
    const R_E_M = 2.8179403205e-15    # classical electron radius, CODATA 2022
    const HBAR_C_EVM = 1.973269804e-7 # hbar*c in eV m
    const G = 0.05                    # dipole curvature g = 1/rho, m^-1
    const L = 2.0
    const K1_QUAD = 2.0               # quadrupole normalized strength Kn1, m^-2
    const L_QUAD = 0.1
    const X0_QUAD = 5.0e-3            # quadrupole horizontal offset, m
    const STEPS = 8
    const N = 16384
    const SEED = 12052026
    const FLAGS = ((true, false), (false, true), (true, true))

    function track_element(ele, v0)
        electron = Species("electron")
        line = Beamline([ele], species_ref = electron, E_ref = E0_EV)
        bunch = BT.Bunch(copy(v0), species = electron, p_over_q_ref = line.p_over_q_ref)
        Random.seed!(SEED)
        messages = IOBuffer()
        with_logger(SimpleLogger(messages, Logging.Warn)) do
            BT.track!(bunch, line; use_explicit_SIMD = false, use_cpu_multithreading = false)
        end
        all(==(BT.STATE_ALIVE), bunch.coords.state) || error("particle lost")
        return copy(bunch.coords.v), count(==('\n'), String(take!(messages)))
    end

    function make_bend(method, damping, fluctuations; field_strength = nothing)
        settings = (; L = L, fringe_at = Fringe.NoEnd, tracking_method = method, n_steps = STEPS,
                    rad_damping = damping, rad_fluctuations = fluctuations)
        if isnothing(field_strength)
            return SBend(; g = G, settings...)
        else
            # The element's entire magnetic field comes from this function: a uniform normalized By.
            field = (x, y, s, t, by) -> (0.0, 0.0, 0.0, 0.0, by, 0.0)
            return LatElement(; g_ref = G, em_field = field, em_field_params = field_strength,
                              em_field_normalized = true, settings...)
        end
    end

    function make_quad(method, damping, fluctuations)
        return Quadrupole(; L = L_QUAD, Kn1 = K1_QUAD, fringe_at = Fringe.NoEnd,
                          tracking_method = method, n_steps = STEPS,
                          rad_damping = damping, rad_fluctuations = fluctuations)
    end

    # Coordinate 6 is delta = |p|/p0 - 1; E(delta) - E(0) is written without cancellation.
    function energy_change_eV(delta)
        pc0_sq = (E0_EV - MC2_EV) * (E0_EV + MC2_EV)
        dpc_sq = pc0_sq * delta * (2 + delta)
        return dpc_sq / (sqrt(E0_EV^2 + dpc_sq) + E0_EV)
    end
    sample_sd(x) = all(==(first(x)), x) ? 0.0 : std(x)
    bitwise_equal(a, b) = reinterpret(UInt64, a) == reinterpret(UInt64, b)

    function main()
        @printf("ENV Julia=%s BeamTracking=%s Beamlines=%s threads=%d\n", VERSION,
                pkgversion(BT), pkgversion(Beamlines), Threads.nthreads())
        # Mean loss of an ultrarelativistic electron in a uniform field: dE = C_gamma E^4 g^2 L/(2 pi),
        # C_gamma = 4 pi r_e/(3 (m c^2)^3). The photon spectrum has <u^2>/<u> = 55/(24 sqrt 3) u_c with
        # critical energy u_c = (3/2) hbar c gamma^3 g, so Var(dE) = |dE| <u^2>/<u>.
        c_gamma = 4pi * R_E_M / (3 * (MC2_EV / 1e9)^3)                  # m GeV^-3
        loss = 1e9 * c_gamma / (2pi) * (E0_EV / 1e9)^4 * G^2 * L        # eV
        u_c = 1.5 * HBAR_C_EVM * (E0_EV / MC2_EV)^3 * G
        spread = sqrt(loss * 55 / (24 * sqrt(3)) * u_c)
        se_sd = spread / sqrt(2 * (N - 1))                              # sampling error of the rms
        @printf("EXPECTED_DIPOLE C_gamma_m_per_GeV3=%.6e mean_dE_keV=%.6f rms_dE_keV=%.6f rms_sampling_error_keV=%.4f derivation=C_gamma*E^4*g^2*L/(2pi); photon-spectrum moments 55/(24sqrt3)*u_c\n",
                c_gamma, -loss / 1e3, spread / 1e3, se_sd / 1e3)

        rk4_ignores = true
        v0_dip = zeros(N, 6)
        for (name, method) in (("RK4", RK4()), ("BendKick", BendKick()), ("Exact", Exact()))
            off, _ = track_element(make_bend(method, false, false), v0_dip)
            all(iszero, view(off, :, 6)) || error("$name changed the momentum with radiation off")
            for (damp, fluct) in FLAGS
                local v, warnings
                try
                    v, warnings = track_element(make_bend(method, damp, fluct), v0_dip)
                catch err
                    name == "RK4" || rethrow()
                    println("CASE element=SBend method=RK4 damping=$damp fluctuations=$fluct refused: ",
                            first(split(sprint(showerror, err), '\n')))
                    rk4_ignores = false
                    continue
                end
                dE = energy_change_eV.(view(v, :, 6))
                expected_mean = damp ? -loss : 0.0
                expected_sd = fluct ? spread : 0.0
                same = bitwise_equal(v, off)
                @printf("CASE element=SBend method=%s damping=%d fluctuations=%d observed_mean_dE_keV=%.5f expected_mean_dE_keV=%.5f observed_rms_dE_keV=%.5f expected_rms_dE_keV=%.5f identical_to_radiation_off=%s warnings=%d\n",
                        name, damp, fluct, mean(dE) / 1e3, expected_mean / 1e3, sample_sd(dE) / 1e3,
                        expected_sd / 1e3, same, warnings)
                if name == "RK4"
                    rk4_ignores &= same
                else
                    # Controls: energy evolution across the bend shifts the loss by about 1e-5 relative;
                    # the stochastic mean and rms carry finite-sample errors.
                    ok_mean = abs(mean(dE) - expected_mean) <= 1e-4 * loss + (fluct ? 6 * spread / sqrt(N) : 0.0)
                    ok_sd = fluct ? abs(sample_sd(dE) - spread) <= 6 * se_sd : sample_sd(dE) == 0
                    ok_mean && ok_sd || error("$name control does not match the analytic radiation")
                end
            end
        end

        # Quadrupole multipole case: L = 0.1 m, Kn1 = 2 m^-2, x0 = 5 mm.
        # Constant-x approximation uses B_norm = Kn1 * x0; focusing x(s) = x0 * cos(sqrt(Kn1) * s)
        # scales <x^2>/x0^2 by 0.5 + sin(2*theta)/(4*theta) and <|x|^3>/x0^3 by (sin(theta) - sin(theta)^3/3)/theta.
        gq = K1_QUAD * X0_QUAD
        loss_q_const = 1e9 * c_gamma / (2pi) * (E0_EV / 1e9)^4 * gq^2 * L_QUAD
        u_cq = 1.5 * HBAR_C_EVM * (E0_EV / MC2_EV)^3 * gq
        spread_q_const = sqrt(loss_q_const * 55 / (24 * sqrt(3)) * u_cq)
        theta_q = sqrt(K1_QUAD) * L_QUAD
        f2_q = 0.5 + sin(2 * theta_q) / (4 * theta_q)
        f3_q = (sin(theta_q) - sin(theta_q)^3 / 3) / theta_q
        loss_q = loss_q_const * f2_q
        spread_q = spread_q_const * sqrt(f3_q)
        se_sd_q = spread_q / sqrt(2 * (N - 1))
        @printf("EXPECTED_QUAD const_x_mean_dE_keV=%.5f const_x_rms_dE_keV=%.5f focused_mean_dE_keV=%.5f focused_rms_dE_keV=%.5f rms_sampling_error_keV=%.4f derivation=quadrupole_multipole_radiation\n",
                -loss_q_const / 1e3, spread_q_const / 1e3, -loss_q / 1e3, spread_q / 1e3, se_sd_q / 1e3)

        v0_quad = zeros(N, 6)
        v0_quad[:, 1] .= X0_QUAD
        for (name, method) in (("RK4", RK4()), ("MatrixKick", MatrixKick()), ("DriftKick", DriftKick()))
            off, _ = track_element(make_quad(method, false, false), v0_quad)
            all(iszero, view(off, :, 6)) || error("Quad $name changed the momentum with radiation off")
            for (damp, fluct) in FLAGS
                local v, warnings
                try
                    v, warnings = track_element(make_quad(method, damp, fluct), v0_quad)
                catch err
                    name == "RK4" || rethrow()
                    println("CASE element=Quadrupole method=RK4 damping=$damp fluctuations=$fluct refused: ",
                            first(split(sprint(showerror, err), '\n')))
                    rk4_ignores = false
                    continue
                end
                dE = energy_change_eV.(view(v, :, 6))
                expected_mean = damp ? -loss_q : 0.0
                expected_sd = fluct ? spread_q : 0.0
                same = bitwise_equal(v, off)
                @printf("CASE element=Quadrupole method=%s damping=%d fluctuations=%d observed_mean_dE_keV=%.5f expected_mean_dE_keV=%.5f observed_rms_dE_keV=%.5f expected_rms_dE_keV=%.5f identical_to_radiation_off=%s warnings=%d\n",
                        name, damp, fluct, mean(dE) / 1e3, expected_mean / 1e3, sample_sd(dE) / 1e3,
                        expected_sd / 1e3, same, warnings)
                if name == "RK4"
                    rk4_ignores &= same
                else
                    ok_mean = abs(mean(dE) - expected_mean) <= 2e-3 * loss_q + (fluct ? 6 * spread_q / sqrt(N) : 0.0)
                    ok_sd = fluct ? abs(sample_sd(dE) - spread_q) <= 6 * se_sd_q : sample_sd(dE) == 0
                    ok_mean && ok_sd || error("Quad $name control does not match the analytic radiation")
                end
            end
        end

        # The custom field function bends the orbit: with zero field the particle leaves at angle gL to
        # the reference tangent, with the matched field it stays on it.
        free, _ = track_element(make_bend(RK4(), false, false; field_strength = 0.0), zeros(1, 6))
        matched_off, _ = track_element(make_bend(RK4(), false, false; field_strength = G), v0_dip)
        isapprox(free[1, 2], sin(G * L); atol = 1e-9) && maximum(abs, view(matched_off, :, 2)) < 1e-12 ||
            error("custom field function does not bend the orbit")
        @printf("FIELD_FUNCTION_CONTROL exit_px_zero_field=%.9f expected=%.9f max_abs_exit_px_matched_field=%.3e expected=0 derivation=sin(g*L)\n",
                free[1, 2], sin(G * L), maximum(abs, view(matched_off, :, 2)))
        for (damp, fluct) in FLAGS
            local v, warnings
            try
                v, warnings = track_element(make_bend(RK4(), damp, fluct; field_strength = G), v0_dip)
            catch err
                println("CASE element=SBend_em_field method=RK4_field_function damping=$damp fluctuations=$fluct refused: ",
                        first(split(sprint(showerror, err), '\n')))
                rk4_ignores = false
                continue
            end
            dE = energy_change_eV.(view(v, :, 6))
            same = bitwise_equal(v, matched_off)
            @printf("CASE element=SBend_em_field method=RK4_field_function damping=%d fluctuations=%d observed_mean_dE_keV=%.5f expected_mean_dE_keV=%.5f observed_rms_dE_keV=%.5f expected_rms_dE_keV=%.5f identical_to_radiation_off=%s warnings=%d\n",
                    damp, fluct, mean(dE) / 1e3, (damp ? -loss : 0.0) / 1e3, sample_sd(dE) / 1e3,
                    (fluct ? spread : 0.0) / 1e3, same, warnings)
            rk4_ignores &= same
        end
        println(rk4_ignores ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

