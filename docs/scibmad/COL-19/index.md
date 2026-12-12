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
| Last reproduced | 2026-12-05 on BeamTracking release [v0.10.4](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.10.4) (`6a11a33`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`ext/BeamTrackingBeamlinesExt/rk4_bl.jl:4–18`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L4-L18)<br>[`rk4_bl.jl:59–67`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L59-L67)<br>[`src/kernels/runge_kutta.jl:84–93`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/runge_kutta.jl#L84-L93)<br>[`runge_kutta.jl:269–285`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/runge_kutta.jl#L269-L285)<br>[`bendkick_bl.jl:42`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L42)<br>[`exact_bl.jl:45`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L45)<br>[`90`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L90)<br>[`matrixkick_bl.jl:26`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/matrixkick_bl.jl#L26)<br>[`driftkick_bl.jl:25`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl#L25)<br>[`solenoidkick_bl.jl:25`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl#L25)<br>[`implicit_bl.jl:51`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/implicit_bl.jl#L51)<br>[`test/RungeKuttaTracking_test.jl:403–418`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/test/RungeKuttaTracking_test.jl#L403-L418)<br>[`src/universal.jl:19–20`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/universal.jl#L19-L20)<br>[`129–130`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/universal.jl#L129-L130)<br>[`docs/src/tracking-methods.md:48–50`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/tracking-methods.md#L48-L50)<br>[`159–167`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/tracking-methods.md#L159-L167)<br>[`src/element_kinds.jl:9–11`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/element_kinds.jl#L9-L11) |

An element tracked with `RK4()` ignores its `rad_damping` and `rad_fluctuations` switches: tracking accepts them without a warning and returns exit coordinates bitwise identical to radiation off. For 5.000 GeV electrons in a 2.000 m sector dipole of curvature g = 0.05000 m⁻¹, the analytic mean energy loss C_γE⁴g²L/(2π) is 44.00 keV, where C_γ = 8.846 × 10⁻⁵ m GeV⁻³, E is the total energy and L the length, and the synchrotron photon spectrum gives a 28.41 keV rms energy spread. `RK4()` gives zero for both. `BendKick()` and `Exact()` reproduce both values on the same element, and `RK4()` also drops the radiation of a dipole field supplied through a custom field function.

Run `julia COL-19.jl`.

??? example "Reproducer: COL-19.jl"

    [Download COL-19.jl](COL-19.jl)

    ```julia
    # COL-19: `RK4` tracking ignores the radiation damping and fluctuation switches
    #
    # An element tracked with `RK4()` ignores its `rad_damping` and `rad_fluctuations` switches: tracking accepts them without a warning and returns exit coordinates bitwise identical to radiation off. For 5.000 GeV electrons in a 2.000 m sector dipole of curvature g = 0.05000 m⁻¹, the analytic mean energy loss C_γE⁴g²L/(2π) is 44.00 keV, where C_γ = 8.846 × 10⁻⁵ m GeV⁻³, E is the total energy and L the length, and the synchrotron photon spectrum gives a 28.41 keV rms energy spread. `RK4()` gives zero for both. `BendKick()` and `Exact()` reproduce both values on the same element, and `RK4()` also drops the radiation of a dipole field supplied through a custom field function.
    #
    # The script tracks 16384 on-axis electrons through one sector dipole without fringes with `RK4()`, `BendKick()` and `Exact()`, for each combination of the two switches, and compares the mean and rms energy change with the analytic loss and spread. `BendKick()` and `Exact()` serve as controls that the switches reach the radiation kernels. It repeats the `RK4()` case with the whole dipole field supplied by a custom field function, after checking that this function bends the orbit.
    using SciBmad
    import BeamTracking
    using LinearAlgebra, Logging, Printf, Random

    BLAS.set_num_threads(1)
    Threads.nthreads() == 1 || error("Run with JULIA_NUM_THREADS=1")

    const E0_EV = 5.0e9            # total electron energy
    const MC2_EV = 510998.95069    # electron rest energy, CODATA 2022
    const R_E_M = 2.8179403205e-15 # classical electron radius, CODATA 2022
    const HBAR_C_EVM = 1.973269804e-7 # hbar*c in eV m
    const G = 0.05                 # curvature g = 1/rho, m^-1
    const L = 2.0
    const STEPS = 8
    const N = 16384
    const SEED = 12052026
    const FLAGS = ((true, false), (false, true), (true, true))

    function track_bend(method, damping, fluctuations; field_strength=nothing, n=N)
        electron = Species("electron")
        settings = (; L=L, fringe_at=Fringe.NoEnd, tracking_method=method, n_steps=STEPS,
                    rad_damping=damping, rad_fluctuations=fluctuations)
        if isnothing(field_strength)
            bend = SBend(; g=G, settings...)
        else
            # The element's entire magnetic field comes from this function: a uniform normalized By.
            field = (x, y, s, t, by) -> (0.0, 0.0, 0.0, 0.0, by, 0.0)
            bend = LatElement(; g_ref=G, em_field=field, em_field_params=field_strength,
                              em_field_normalized=true, settings...)
        end
        line = Beamline([bend], species_ref=electron, E_ref=E0_EV)
        bunch = BeamTracking.Bunch(zeros(n, 6), species=electron, p_over_q_ref=line.p_over_q_ref)
        Random.seed!(SEED)
        messages = IOBuffer()
        with_logger(SimpleLogger(messages, Logging.Warn)) do
            BeamTracking.track!(bunch, line; use_explicit_SIMD=false, use_cpu_multithreading=false)
        end
        all(==(BeamTracking.STATE_ALIVE), bunch.coords.state) || error("particle lost")
        return copy(bunch.coords.v), count(==('\n'), String(take!(messages)))
    end

    # Coordinate 6 is delta = |p|/p0 - 1; E(delta) - E(0) is written without cancellation.
    function energy_change_eV(delta)
        pc0_sq = (E0_EV - MC2_EV) * (E0_EV + MC2_EV)
        dpc_sq = pc0_sq * delta * (2 + delta)
        return dpc_sq / (sqrt(E0_EV^2 + dpc_sq) + E0_EV)
    end
    mean(x) = sum(x) / length(x)
    sd(x) = all(==(first(x)), x) ? 0.0 : sqrt(sum(abs2, x .- mean(x)) / (length(x) - 1))
    bitwise_equal(a, b) = reinterpret(UInt64, a) == reinterpret(UInt64, b)

    function main()
        @printf("ENV Julia=%s SciBmad=%s BeamTracking=%s Beamlines=%s threads=%d\n", VERSION,
                pkgversion(SciBmad), pkgversion(BeamTracking), pkgversion(SciBmad.Beamlines), Threads.nthreads())
        # Mean loss of an ultrarelativistic electron in a uniform field: dE = C_gamma E^4 g^2 L/(2 pi),
        # C_gamma = 4 pi r_e/(3 (m c^2)^3). The photon spectrum has <u^2>/<u> = 55/(24 sqrt 3) u_c with
        # critical energy u_c = (3/2) hbar c gamma^3 g, so Var(dE) = |dE| <u^2>/<u>.
        c_gamma = 4pi * R_E_M / (3 * (MC2_EV / 1e9)^3)                  # m GeV^-3
        loss = 1e9 * c_gamma / (2pi) * (E0_EV / 1e9)^4 * G^2 * L        # eV
        u_c = 1.5 * HBAR_C_EVM * (E0_EV / MC2_EV)^3 * G
        spread = sqrt(loss * 55 / (24 * sqrt(3)) * u_c)
        se_sd = spread / sqrt(2 * (N - 1))                                 # sampling error of the rms
        @printf("EXPECTED C_gamma_m_per_GeV3=%.6e mean_dE_keV=%.6f rms_dE_keV=%.6f rms_sampling_error_keV=%.4f derivation=C_gamma*E^4*g^2*L/(2pi); photon-spectrum moments 55/(24sqrt3)*u_c\n",
                c_gamma, -loss / 1e3, spread / 1e3, se_sd / 1e3)

        rk4_ignores = true
        for (name, method) in (("RK4", RK4()), ("BendKick", BendKick()), ("Exact", Exact()))
            off, _ = track_bend(method, false, false)
            all(iszero, view(off, :, 6)) || error("$name changed the momentum with radiation off")
            for (damp, fluct) in FLAGS
                local v, warnings
                try
                    v, warnings = track_bend(method, damp, fluct)
                catch err
                    name == "RK4" || rethrow()
                    println("CASE method=RK4 damping=$damp fluctuations=$fluct refused: ",
                            first(split(sprint(showerror, err), '\n')))
                    rk4_ignores = false
                    continue
                end
                dE = energy_change_eV.(view(v, :, 6))
                expected_mean = damp ? -loss : 0.0
                expected_sd = fluct ? spread : 0.0
                same = bitwise_equal(v, off)
                @printf("CASE method=%s damping=%d fluctuations=%d observed_mean_dE_keV=%.5f expected_mean_dE_keV=%.5f observed_rms_dE_keV=%.5f expected_rms_dE_keV=%.5f identical_to_radiation_off=%s warnings=%d\n",
                        name, damp, fluct, mean(dE) / 1e3, expected_mean / 1e3, sd(dE) / 1e3,
                        expected_sd / 1e3, same, warnings)
                if name == "RK4"
                    rk4_ignores &= same
                else
                    # Controls: energy evolution across the bend shifts the loss by about 1e-5 relative;
                    # the stochastic mean and rms carry finite-sample errors.
                    ok_mean = abs(mean(dE) - expected_mean) <= 1e-4 * loss + (fluct ? 6 * spread / sqrt(N) : 0.0)
                    ok_sd = fluct ? abs(sd(dE) - spread) <= 6 * se_sd : sd(dE) == 0
                    ok_mean && ok_sd || error("$name control does not match the analytic radiation")
                end
            end
        end

        # The custom field function bends the orbit: with zero field the particle leaves at angle gL to
        # the reference tangent, with the matched field it stays on it.
        free, _ = track_bend(RK4(), false, false; field_strength=0.0, n=1)
        matched_off, _ = track_bend(RK4(), false, false; field_strength=G)
        isapprox(free[1, 2], sin(G * L); atol=1e-9) && maximum(abs, view(matched_off, :, 2)) < 1e-12 ||
            error("custom field function does not bend the orbit")
        @printf("FIELD_FUNCTION_CONTROL exit_px_zero_field=%.9f expected=%.9f max_abs_exit_px_matched_field=%.3e expected=0 derivation=sin(g*L)\n",
                free[1, 2], sin(G * L), maximum(abs, view(matched_off, :, 2)))
        for (damp, fluct) in FLAGS
            local v, warnings
            try
                v, warnings = track_bend(RK4(), damp, fluct; field_strength=G)
            catch err
                println("CASE method=RK4_field_function damping=$damp fluctuations=$fluct refused: ",
                        first(split(sprint(showerror, err), '\n')))
                rk4_ignores = false
                continue
            end
            dE = energy_change_eV.(view(v, :, 6))
            same = bitwise_equal(v, matched_off)
            @printf("CASE method=RK4_field_function damping=%d fluctuations=%d observed_mean_dE_keV=%.5f expected_mean_dE_keV=%.5f observed_rms_dE_keV=%.5f expected_rms_dE_keV=%.5f identical_to_radiation_off=%s warnings=%d\n",
                    damp, fluct, mean(dE) / 1e3, (damp ? -loss : 0.0) / 1e3, sd(dE) / 1e3,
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

