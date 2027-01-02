---
title: "COL-03: SaganCavity fluctuations with multipoles throw MethodError"
hide:
  - toc
---

# COL-03 — SaganCavity fluctuations with multipoles throw `MethodError`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-22 on BeamTracking release [v0.8.7](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.8.7) (`65e343f`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/436]], fix |
| Source | [`BeamTracking.jl/src/kernels/sagan_cavity.jl:328-337`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/sagan_cavity.jl#L328-L337)<br>[`Beamlines.jl/src/universal.jl:19-20`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/universal.jl#L19-L20)<br>[`SciBmad.jl/docs/src/sagancavity-tracking.md:18-19`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/sagancavity-tracking.md#L18-L19)<br>[`sagan_cavity.jl:186-201`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/sagan_cavity.jl#L186-L201)<br>[`radiation.jl:242`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/radiation.jl#L242)<br>[`elsep.jl:115`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/elsep.jl#L115)<br>[`implicit.jl:765`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/implicit.jl#L765) |

Tracking a finite-length `SaganCavity` that carries magnetic multipoles or a superimposed solenoid with radiation fluctuations switched on raises `MethodError` instead of applying random radiation kicks. The cavity's radiation helper calls `stochastic_radiation!` without the longitudinal-position and backend arguments that its multipole method requires. A 1.000 m two-cell cavity with normalized quadrupole strength `Kn1` = 0.05000 m⁻² tracks with fluctuations off and fails with them on, while the same call executes once the two missing arguments and a nonzero kick length are supplied. Pure-RF cavities without magnetic fields and zero-length cavities do not reach this helper.

Run `julia COL-03.jl`.

??? example "Reproducer: COL-03.jl"

    [Download COL-03.jl](COL-03.jl)

    ```julia
    # COL-03: SaganCavity fluctuations with multipoles throw `MethodError`
    #
    # Tracking a finite-length `SaganCavity` that carries magnetic multipoles or a superimposed solenoid
    # with radiation fluctuations switched on raises `MethodError` instead of applying random radiation
    # kicks. The cavity's radiation helper calls `stochastic_radiation!` without the
    # longitudinal-position and backend arguments that its multipole method requires. A 1.000 m
    # two-cell cavity with normalized quadrupole strength `Kn1` = 0.05000 m⁻² tracks with fluctuations
    # off and fails with them on, while the same call executes once the two missing arguments and a
    # nonzero kick length are supplied. Pure-RF cavities without magnetic fields and zero-length
    # cavities do not reach this helper.
    #
    # The script first tracks one electron through a 1.000 m two-cell `RFCavity` with `Kn1` = 0.05000
    # m⁻² under `SaganCavity` with radiation damping on and fluctuations off, then on; if `MethodError`
    # occurs, it checks applicability with the missing position and backend arguments inserted. It then
    # tracks 40,000 electrons at 18.00 GeV through multipole (`Kn1`, `Kn2`, `Bn0`) and solenoid (`Ksol`)
    # `SaganCavity` cases in Float64 and Float32, including scalar, SIMD, spin, `n_cells = 0`,
    # `L_active = 0` and accelerating cases, comparing the `pz` variance against the independent Sands
    # quantum-excitation rate within five statistical standard deviations. Pure-RF and zero-length
    # cavities serve as controls.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Random, Statistics, Printf
    const BT = BeamTracking

    # Independent CODATA 2022 constants for Sands quantum-excitation rate:
    # d<delta^2>/ds = 55 / (24 sqrt(3)) * r_e * lambdabar_C * gamma^5 * |K|^3
    const R_E = 2.8179403205e-15
    const LAMBDABAR_C = 3.8615926744e-13
    const CQ = 55 / (24 * sqrt(3)) * R_E * LAMBDABAR_C

    function make_cavity(sp, E0; L, voltage, dE_ref, tm, rad_damping, rad_fluctuations, extra...)
        rad_kw = hasfield(SaganCavity, :radiation_fluctuations_on) ?
            (tracking_method = SaganCavity(; n_cells = tm.n_cells, L_active = tm.L_active,
                                           radiation_damping_on = rad_damping,
                                           radiation_fluctuations_on = rad_fluctuations),) :
            (tracking_method = tm, rad_damping = rad_damping, rad_fluctuations = rad_fluctuations)
        m = Marker(E_ref = E0, species_ref = sp)
        c = RFCavity(; L = L, voltage = voltage, rf_frequency = 5e8, dE_ref = dE_ref, extra..., rad_kw...)
        return Branch([m, c]).beamlines[2].line[1]
    end

    function main()
        println("ENV Julia=", VERSION, " BeamTracking=", pkgversion(BT), " Beamlines=", pkgversion(Beamlines))
        sp = Species("electron")
        mc2 = massof(sp)
        reproduced = false

        # Part 1: original 1.000 m two-cell Kn1 = 0.05000 m^-2 case at 1.000 GeV.
        E_orig = 1e9
        orig_err = nothing
        pz_orig = Dict{Bool,Float64}()
        for fl in (false, true)
            cav = make_cavity(sp, E_orig; L = 1.0, voltage = 1e6, dE_ref = 0.0,
                              tm = SaganCavity(n_cells = 2), rad_damping = true,
                              rad_fluctuations = fl, Kn1 = 0.05)
            b = Bunch(v = [1e-3 0.0 1e-3 0.0 0.0 0.0], species = sp,
                      p_over_q_ref = Beamlines.E_to_R(sp, E_orig))
            Random.seed!(1)
            try
                BT.track!(b, cav)
                pz_orig[fl] = b.coords.v[1, 6]
                @printf("ORIG fluctuations=%-5s status=ok pz=%.16g\n", string(fl), b.coords.v[1, 6])
            catch err
                orig_err = err
                reproduced = true
                msg = first(split(sprint(showerror, err), '\n'))
                println("ORIG fluctuations=", fl, " status=", typeof(err), ": ", msg[1:min(end, 80)])
            end
        end
        if haskey(pz_orig, false) && haskey(pz_orig, true)
            @printf("ORIG_DIFF stochastic_dpz=%.6e derivation=fluctuations_on_minus_off\n",
                    pz_orig[true] - pz_orig[false])
        end
        if orig_err isa MethodError
            call = orig_err.args
            c = Bunch(v = [1e-3 0.0 1e-3 0.0 0.0 0.0]).coords
            args = (call[1], c, 0.0, BT.CPU(), call[3:end-1]..., 0.25)
            println("ORIG_RECHECK applicable_failing=", applicable(BT.stochastic_radiation!, call...),
                    " applicable_with_s_backend=", applicable(BT.stochastic_radiation!, args...))
        end

        # Part 2: statistical verification against the Sands quantum-excitation rate at 18.00 GeV.
        E0 = 18e9
        N = 40_000
        L = 1.0
        X = 0.5
        G = 0.01
        g0 = E0 / mc2
        Brho(E) = sqrt(E^2 - mc2^2) / C_LIGHT
        var_flat = CQ * g0^5 * (G * X)^3 * L
        var_quad = var_flat * (1 - 3 * G * L^2 / 6)  # x(s) = X * (1 - G * s^2 / 2)
        var_acc(dE) = let g1 = (E0 + dE) / mc2
            # Fixed dipole field Bn0 -> |K(s)| = G*X*(g0/g(s)); normalize final variance to exit gamma g1.
            CQ * (G * X * g0)^3 * (g1^5 - g0^5) / (5 * (g1 - g0)) * L / g1^2
        end
        tol = 5 * sqrt(2 / N)  # 5-sigma relative band for sample variance of N Gaussian draws

        S4 = SaganCavity(n_cells = 4)
        cases = [
            ("Kn1_4cell_scalar", Float64, 0.0, (Kn1 = G,),                S4,                     [X 0.0 0.0 0.0 0.0 0.0], var_quad,     false, false),
            ("Kn1_4cell_SIMD",   Float64, 0.0, (Kn1 = G,),                S4,                     [X 0.0 0.0 0.0 0.0 0.0], var_quad,     true,  false),
            ("Kn1_4cell_spin",   Float64, 0.0, (Kn1 = G,),                S4,                     [X 0.0 0.0 0.0 0.0 0.0], var_quad,     true,  true),
            ("Kn1_ncells0",      Float64, 0.0, (Kn1 = G,),                SaganCavity(n_cells=0), [X 0.0 0.0 0.0 0.0 0.0], var_quad,     true,  false),
            ("Kn1_Lactive0",     Float64, 0.0, (Kn1 = G,),                SaganCavity(L_active=0.0), [X 0.0 0.0 0.0 0.0 0.0], var_quad,  true,  false),
            ("Kn2_4cell",        Float64, 0.0, (Kn2 = 2G / X,),           S4,                     [X 0.0 0.0 0.0 0.0 0.0], var_quad,     true,  false),
            ("Ksol_angle0.01",   Float64, 0.0, (Ksol = 0.5,),             S4,                     [0.0 0.01 0.0 0.0 0.0 0.0], var_flat,  true,  false),
            ("Bn0_accel_2GeV",   Float64, 2e9, (Bn0 = G * X * Brho(E0),), S4,                     [0.0 0.0 0.0 0.0 0.0 0.0], var_acc(2e9), true, false),
            ("Kn1_4cell_scalar", Float32, 0.0, (Kn1 = G,),                S4,                     [X 0.0 0.0 0.0 0.0 0.0], var_quad,     false, false),
            ("Kn1_4cell_SIMD",   Float32, 0.0, (Kn1 = G,),                S4,                     [X 0.0 0.0 0.0 0.0 0.0], var_quad,     true,  false),
            ("Ksol_angle0.01",   Float32, 0.0, (Ksol = 0.5,),             S4,                     [0.0 0.01 0.0 0.0 0.0 0.0], var_flat,  true,  false),
            ("Bn0_accel_2GeV",   Float32, 2e9, (Bn0 = G * X * Brho(E0),), S4,                     [0.0 0.0 0.0 0.0 0.0 0.0], var_acc(2e9), true, false),
        ]

        for (name, T, dE, extra, tm, v1, expected, simd, spin) in cases
            cav = make_cavity(sp, E0; L = L, voltage = max(dE, 1.0), dE_ref = dE, tm = tm,
                              rad_damping = false, rad_fluctuations = true, extra...)
            b = Bunch(v = T.(repeat(v1, N)), species = sp,
                      p_over_q_ref = Beamlines.E_to_R(sp, E0), spin = spin)
            Random.seed!(3)
            try
                BT.track!(b, cav; use_explicit_SIMD = simd)
                alive = count(==(BT.STATE_ALIVE), b.coords.state)
                obs = var(Float64.(b.coords.v[:, 6]))
                ratio = obs / expected
                ok = alive == N && abs(ratio - 1) < tol
                ok || (reproduced = true)
                @printf("SANDS %-18s %-7s alive=%d/%d var_pz=%.4e expected=%.4e ratio=%.4f tol=5sigma(%.4f) ok=%s derivation=Sands_quantum_excitation_rate\n",
                        name, string(T), alive, N, obs, expected, ratio, tol, string(ok))
            catch err
                reproduced = true
                msg = first(split(sprint(showerror, err), '\n'))
                @printf("SANDS %-18s %-7s ERROR=%s: %s\n", name, string(T), string(typeof(err)), msg[1:min(end, 60)])
            end
        end

        # Part 3: controls (pure-RF and zero-length cavities do not reach multipole_kick_with_rad!).
        for (label, Lc, extra) in (("pure_RF", 1.0, NamedTuple()), ("zero_L", 0.0, (Kn1L = 0.05,)))
            cav = make_cavity(sp, E0; L = Lc, voltage = 1e6, dE_ref = 0.0, tm = S4,
                              rad_damping = false, rad_fluctuations = true, extra...)
            b = Bunch(v = repeat([1e-3 0.0 1e-3 0.0 0.0 0.0], 64), species = sp,
                      p_over_q_ref = Beamlines.E_to_R(sp, E0))
            Random.seed!(3)
            BT.track!(b, cav)
            lo, hi = extrema(b.coords.v[:, 6])
            spread = hi - lo
            @printf("CONTROL %-10s alive=%d/64 pz_spread=%.4g expected=0 derivation=no_body_magnetic_radiation\n",
                    label, count(==(BT.STATE_ALIVE), b.coords.state), spread)
            @assert spread == 0.0
        end

        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64, serial |

