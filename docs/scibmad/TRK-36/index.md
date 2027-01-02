---
title: "TRK-36: Float32 SaganCavity with explicit n_cells ≥ 1 and a multipole or solenoid throws MethodError for ≥ 8 particles"
hide:
  - toc
---

# TRK-36 — Float32 SaganCavity with explicit n_cells ≥ 1 and a multipole or solenoid throws MethodError for ≥ 8 particles

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [src/virtual.jl:690–692](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L690-L692)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:76](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L76)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:273–281](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L273-L281)<br>[src/kernel.jl:15–17](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernel.jl#L15-L17)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:378–384](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L378-L384)<br>[src/kernels/sagan_cavity.jl:124](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L124)<br>[src/kernels/sagan_cavity.jl:126–127](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L126-L127)<br>[:134](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L134)<br>[:148](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L148)<br>[src/kernels/sagan_cavity.jl:103](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L103)<br>[src/kernel.jl:398–427](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernel.jl#L398-L427)<br>[src/kernels/sagan_cavity.jl:186–201](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L186-L201)<br>[:336](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L336)<br>[src/kernels/multipole.jl:55–61](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/multipole.jl#L55-L61)<br>[:80–81](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/multipole.jl#L80-L81)<br>[src/kernels/multipole.jl:114](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/multipole.jl#L114)<br>[src/kernels/multipole.jl:31–35](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/multipole.jl#L31-L35) |

Tracking a `Float32` `Bunch` of eight or more particles through a `SaganCavity(n_cells ≥ 1)` carrying a magnetic multipole (`Kn1`, `Kn2`) or solenoid (`Ksol`) with `dE_ref` unset throws a SIMD mixed-precision `MethodError`. For any element after index 1 in a `Beamline`, `Beamlines` returns integer `0` (`Int64`) for `dE_ref`; `sagancavity_bl.jl` forwards it unlowered because `num_lower` converts only `Float64` to `Float32`, and `sagan_cavity_thick!` computes `dE_ref / (n_cells * kick_factor)` as `Int / Int`, promoting reference momentum `P0c` and scaled multipole strengths to `Float64`. Once CPU tracking enters explicit SIMD at 8 particles (8-wide half-vectors for 8–15 particles, 16-wide for ≥ 16), `multipole_kick!` fails with `MethodError: no method matching *(::SIMD.Vec{8, Float64}, ::SIMD.Vec{8, Float32})` (or `-(::SIMD.Vec{8, Float32}, ::SIMD.Vec{8, Float64})` for `Ksol`, and `Vec{16, ...}` for ≥ 16 particles). Radiation switches alone without a multipole or solenoid do not trigger the crash, and fewer than 8 particles, `Float64`, `n_cells = 0`, default `n_cells = -1`, `SolenoidKick`, and explicit floating-point `dE_ref = 0.0` via a `Branch` all track normally.

Run `julia TRK-36.jl`.

??? example "Reproducer: TRK-36.jl"

    [Download TRK-36.jl](TRK-36.jl)

    ```julia
    # TRK-36: Float32 SaganCavity with explicit n_cells ≥ 1 and a multipole or solenoid throws MethodError for ≥ 8 particles
    #
    # Tracking a `Float32` `Bunch` of eight or more particles through a `SaganCavity(n_cells ≥ 1)`
    # carrying a magnetic multipole (`Kn1`, `Kn2`) or solenoid (`Ksol`) with `dE_ref` unset throws a
    # SIMD mixed-precision `MethodError`. For any element after index 1 in a `Beamline`, `Beamlines`
    # returns integer `0` (`Int64`) for `dE_ref`; `sagancavity_bl.jl` forwards it unlowered because
    # `num_lower` converts only `Float64` to `Float32`, and `sagan_cavity_thick!` computes
    # `dE_ref / (n_cells * kick_factor)` as `Int / Int`, promoting reference momentum `P0c` and scaled
    # multipole strengths to `Float64`. Once CPU tracking enters explicit SIMD at 8 particles (8-wide
    # half-vectors for 8–15 particles, 16-wide for ≥ 16), `multipole_kick!` fails with
    # `MethodError: no method matching *(::SIMD.Vec{8, Float64}, ::SIMD.Vec{8, Float32})` (or
    # `-(::SIMD.Vec{8, Float32}, ::SIMD.Vec{8, Float64})` for `Ksol`, and `Vec{16, ...}` for ≥ 16
    # particles). Radiation switches alone without a multipole or solenoid do not trigger the crash,
    # and fewer than 8 particles, `Float64`, `n_cells = 0`, default `n_cells = -1`, `SolenoidKick`,
    # and explicit floating-point `dE_ref = 0.0` via a `Branch` all track normally.
    #
    # Tests Float32 SaganCavity(n_cells >= 1) with magnetic multipoles (Kn1, Kn2) and solenoid (Ksol)
    # across particle counts (1, 7, 8, 9, 16, 64), radiation without multipoles, n_cells = 0 / -1,
    # SolenoidKick, Float64, and explicit float vs integer dE_ref via Branch.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    function run_bl(bl, species, T, N)
        v = zeros(T, N, 6)
        for i in 1:N
            v[i, 1] = T(1.0e-3)
        end
        b = Bunch(v; species=species, p_over_q_ref=bl.p_over_q_ref)
        try
            track!(b, bl)
            return (:ok, Float64(b.coords.v[1, 2]), only(unique(b.coords.state)))
        catch e
            msg = replace(strip(sprint(showerror, e)), r"\s+" => " ")
            # Keep first line / concise MethodError signature
            idx = findfirst("Closest candidates", msg)
            if !isnothing(idx)
                msg = strip(msg[1:first(idx)-1])
            end
            return (:err, e, msg)
        end
    end

    function run_branch(br, species, T, N)
        v = zeros(T, N, 6)
        for i in 1:N
            v[i, 1] = T(1.0e-3)
        end
        b = Bunch(v; species=species, p_over_q_ref=br.beamlines[1].p_over_q_ref)
        try
            for bl in br.beamlines
                track!(b, bl)
            end
            return (:ok, Float64(b.coords.v[1, 2]), only(unique(b.coords.state)))
        catch e
            msg = replace(strip(sprint(showerror, e)), r"\s+" => " ")
            idx = findfirst("Closest candidates", msg)
            if !isnothing(idx)
                msg = strip(msg[1:first(idx)-1])
            end
            return (:err, e, msg)
        end
    end

    function make_bl(species, E_ref; tm=SaganCavity(n_cells=3), kwargs...)
        cav = RFCavity(L=0.8, voltage=2.0e6, rf_frequency=5.0e8,
                       zero_phase=PhaseRef.Accelerating, phi0=0.0,
                       tracking_method=tm; kwargs...)
        return Beamline([Drift(L=0.1), cav]; species_ref=species, E_ref=E_ref)
    end

    function make_branch_dE(species, E_ref, dE_val; tm=SaganCavity(n_cells=3), kwargs...)
        cav = RFCavity(L=0.8, voltage=2.0e6, rf_frequency=5.0e8,
                       zero_phase=PhaseRef.Accelerating, phi0=0.0,
                       dE_ref=dE_val, tracking_method=tm; kwargs...)
        return Branch([Beamline([Drift(L=0.1)]; species_ref=species, E_ref=E_ref),
                       Beamline([cav])])
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking),
                ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        electron = Species("electron")
        E_ref = 4.0e9

        bl_kn1 = make_bl(electron, E_ref; Kn1=0.3)
        dE_val = bl_kn1.line[2].dE_ref
        @printf("Unset dE_ref on non-first element: value=%s, typeof=%s\n", string(dE_val), string(typeof(dE_val)))

        println("\n--- Particle-count sweep: SaganCavity(n_cells=3), Kn1=0.3 ---")
        st64_8, px64_8, _   = run_bl(bl_kn1, electron, Float64, 8)
        st64_64, px64_64, _ = run_bl(bl_kn1, electron, Float64, 64)
        @printf("Float64 N= 8  (ctrl): ok, px=%+.4e\n", px64_8)
        @printf("Float64 N=64  (ctrl): ok, px=%+.4e\n", px64_64)

        sweep_ok = (st64_8 == :ok && st64_64 == :ok && dE_val === 0 && typeof(dE_val) <: Integer)
        for N in (1, 7, 8, 9, 16, 64)
            st, a, b = run_bl(bl_kn1, electron, Float32, N)
            if st == :ok
                @printf("Float32 N=%2d        : ok, px=%+.4e (rel diff vs F64=%.2e)\n",
                        N, a, abs(a - px64_8) / abs(px64_8))
                sweep_ok &= (N < 8) && isapprox(a, px64_8; rtol=1e-5)
            else
                @printf("Float32 N=%2d        : %s\n", N, b)
                want_vec = N >= 16 ? "Vec{16, Float64}" : "Vec{8, Float64}"
                sweep_ok &= (N >= 8) && (a isa MethodError) && occursin(want_vec, b)
            end
        end

        println("\n--- Trigger matrix & controls (Float32, N=8 unless noted) ---")
        trigger_cases = [
            ("Kn2=5.0, n_cells=3",                make_bl(electron, E_ref; Kn2=5.0),                              true,  "Vec{8, Float64}"),
            ("Ksol=0.2, n_cells=3",               make_bl(electron, E_ref; Ksol=0.2),                             true,  "Vec{8, Float64}"),
            ("Kn1=0.3, n_cells=1",                make_bl(electron, E_ref; tm=SaganCavity(n_cells=1), Kn1=0.3),   true,  "Vec{8, Float64}"),
            ("Kn1=0.3 + rad_damping+fluct",       make_bl(electron, E_ref; Kn1=0.3, rad_damping=true, rad_fluctuations=true), true, "Vec{8, Float64}"),
            ("No mult, no rad (ctrl)",            make_bl(electron, E_ref),                                       false, ""),
            ("No mult, rad_damping (ctrl)",       make_bl(electron, E_ref; rad_damping=true),                     false, ""),
            ("No mult, rad_damping+fluct (ctrl)", make_bl(electron, E_ref; rad_damping=true, rad_fluctuations=true), false, ""),
            ("Kn1=0.3, n_cells=0 (ctrl)",         make_bl(electron, E_ref; tm=SaganCavity(n_cells=0), Kn1=0.3),   false, ""),
            ("Kn1=0.3, default n_cells=-1 (ctrl)",make_bl(electron, E_ref; tm=SaganCavity(), Kn1=0.3),            false, ""),
            ("Kn1=0.3, SolenoidKick (ctrl)",      make_bl(electron, E_ref; tm=SolenoidKick(), Kn1=0.3),           false, ""),
        ]

        matrix_ok = true
        for (lbl, bl, expect_err, needle) in trigger_cases
            st, a, b = run_bl(bl, electron, Float32, 8)
            if st == :ok
                @printf("%-35s: ok, px=%+.4e\n", lbl, a)
                matrix_ok &= !expect_err
            else
                @printf("%-35s: %s\n", lbl, b)
                matrix_ok &= expect_err && (a isa MethodError) && occursin(needle, b)
            end
        end

        println("\n--- Explicit dE_ref via Branch (Kn1=0.3, n_cells=3, Float32) ---")
        br_f64 = make_branch_dE(electron, E_ref, 0.0;   Kn1=0.3)
        br_f32 = make_branch_dE(electron, E_ref, 0.0f0; Kn1=0.3)
        br_int = make_branch_dE(electron, E_ref, 0;     Kn1=0.3)

        branch_cases = [
            ("Branch dE_ref=0.0  (Float64) N=8 ", br_f64, 8,  false),
            ("Branch dE_ref=0.0  (Float64) N=64", br_f64, 64, false),
            ("Branch dE_ref=0.0f0(Float32) N=8 ", br_f32, 8,  false),
            ("Branch dE_ref=0    (Int)     N=7 ", br_int, 7,  false),
            ("Branch dE_ref=0    (Int)     N=8 ", br_int, 8,  true),
        ]
        branch_ok = true
        for (lbl, br, N, expect_err) in branch_cases
            st, a, b = run_branch(br, electron, Float32, N)
            if st == :ok
                @printf("%-35s: ok, px=%+.4e\n", lbl, a)
                branch_ok &= !expect_err && isapprox(a, px64_8; rtol=1e-5)
            else
                @printf("%-35s: %s\n", lbl, b)
                branch_ok &= expect_err && (a isa MethodError) && occursin("Vec{8, Float64}", b)
            end
        end

        println(sweep_ok && matrix_ok && branch_ok ? "\nDEFECT REPRODUCED" : "\nNOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |

