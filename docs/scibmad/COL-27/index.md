---
title: "COL-27: Non-CPU gaussian_random returns Inf or NaN in Float32 on zero draws"
hide:
  - toc
---

# COL-27 — Non-CPU `gaussian_random` returns `Inf` or `NaN` in Float32 on zero draws

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`BeamTracking.jl/src/utils/random.jl:5-17`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/random.jl#L5-L17)<br>[`28-34`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/random.jl#L28-L34)<br>[`BeamTracking.jl/src/kernels/radiation.jl:243-253`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/radiation.jl#L243-L253)<br>[`BeamTracking.jl/src/kernels/ibs_kick.jl:105-106`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/ibs_kick.jl#L105-L106)<br>[`119-121`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/ibs_kick.jl#L119-L121)<br>[`BeamTracking.jl/src/kernels/drift_kick.jl:65-69`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/drift_kick.jl#L65-L69)<br>[`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl:53,79`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L53-L79)<br>[`driftkick_bl.jl:54`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl#L54)<br>[`exact_bl.jl:40,103,112`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L40-L112)<br>[`general_bl.jl:23`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L23)<br>[`sagancavity_bl.jl:232`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L232) |

For non-CPU backends, the Box–Muller helper `gaussian_random` used by stochastic radiation and intrabeam scattering (IBS) evaluates `sqrt(-2 * log(rand(T)))` on [0, 1), returning `±Inf` on an exact `Float32` zero draw (or `NaN` when the kick width σ is zero) instead of finite Gaussian samples. Over 1.500 × 10⁸ `Float32` draws on a stand-in backend, 9 pairs are non-finite (matching the host 2⁻²⁴ = 5.960 × 10⁻⁸ rate); a zero draw produces `NaN` IBS momenta or, under GPU device `sincos`, `NaN` transverse and `±Inf` longitudinal radiation momenta, marking the particle lost in a 1.000 m drift. Under Julia's generic 23-bit `AbstractRNG` `Float32` sampler used by CUDA and Metal device RNGs, the zero rate is 2⁻²³ = 1.192 × 10⁻⁷ (about 119 spurious losses per turn for 10⁶ particles × 10³ kicks). CPU backends and `Float64` are unaffected.

Run `julia COL-27.jl`.

??? example "Reproducer: COL-27.jl"

    [Download COL-27.jl](COL-27.jl)

    ```julia
    # COL-27: Non-CPU `gaussian_random` returns `Inf` or `NaN` in Float32 on zero draws
    #
    # For non-CPU backends, the Box–Muller helper `gaussian_random` used by stochastic radiation and
    # intrabeam scattering (IBS) evaluates `sqrt(-2 * log(rand(T)))` on [0, 1), returning `±Inf` on an
    # exact `Float32` zero draw (or `NaN` when the kick width σ is zero) instead of finite Gaussian
    # samples. Over 1.500 × 10⁸ `Float32` draws on a stand-in backend, 9 pairs are non-finite (matching
    # the host 2⁻²⁴ = 5.960 × 10⁻⁸ rate); a zero draw produces `NaN` IBS momenta or, under GPU device
    # `sincos`, `NaN` transverse and `±Inf` longitudinal radiation momenta, marking the particle lost
    # in a 1.000 m drift. Under Julia's generic 23-bit `AbstractRNG` `Float32` sampler used by CUDA and
    # Metal device RNGs, the zero rate is 2⁻²³ = 1.192 × 10⁻⁷ (about 119 spurious losses per turn for
    # 10⁶ particles × 10³ kicks). CPU backends and `Float64` are unaffected.
    #
    # Verifies Julia's generic `AbstractRNG` 23-bit `Float32` sampler with a stub `UInt32` RNG (giving
    # P(0) = 2⁻²³), sweeps 1.500 × 10⁸ `Float32` calls to `BeamTracking.gaussian_random` on a stand-in
    # `KernelAbstractions.Backend` subtype against `CPU()` and `Float64` controls, and replays the
    # captured zero-draw RNG state through `gaussian_random`, `ibs_damping_and_diffusion!`,
    # `stochastic_radiation!`, and a 1.000 m `Drift`.
    using BeamTracking, Beamlines, StaticArrays, Random, Printf
    using AtomicAndPhysicalConstants: M_ELECTRON, Species
    const BT = BeamTracking
    const KA = BeamTracking.KernelAbstractions

    # Non-CPU KernelAbstractions.Backend stand-in to invoke the generic GPU method
    # `gaussian_random(::Backend, ...)` on CPU without GPU hardware.
    struct StandInGPUBackend <: KA.Backend end

    # Minimal AbstractRNG defining only UInt32 generation (matching CUDA/Metal Philox2x32 device
    # RNGs), which falls through to Julia's generic CloseOpen01{Float32} UInt23 sampler.
    struct ConstUInt32RNG <: AbstractRNG
        val::UInt32
    end
    Random.rand(r::ConstUInt32RNG, ::Random.SamplerType{UInt32}) = r.val

    # Scan `n` draws of `gaussian_random(backend, s1, s2)` in chunks, capturing the RNG state right
    # before the first non-finite pair for deterministic kernel replay.
    function scan_gaussian(backend, T, n::Int, s1, s2; chunk::Int=10_000)
        rng = Random.default_rng()
        nf = 0
        max_fin = zero(T)
        first_state = nothing
        for _ in 1:(n ÷ chunk)
            s0 = copy(rng)
            k = 0
            for _ in 1:chunk
                z0, z1 = BT.gaussian_random(backend, s1, s2)
                if isfinite(z0) & isfinite(z1)
                    a0 = abs(z0)
                    if a0 > max_fin; max_fin = a0; end
                else
                    k += 1
                end
            end
            if k > 0
                nf += k
                if first_state === nothing
                    s_end = copy(rng)
                    copy!(rng, s0)
                    for _ in 1:chunk
                        s_hit = copy(rng)
                        z0, z1 = BT.gaussian_random(backend, s1, s2)
                        if !(isfinite(z0) & isfinite(z1))
                            first_state = s_hit
                            break
                        end
                    end
                    copy!(rng, s_end)
                end
            end
        end
        return nf, max_fin, first_state
    end

    function track_drift_state(row::Matrix{Float32}, sp::Species, p_over_q::Float64)
        b = Bunch(v=copy(row), species=sp, p_over_q_ref=p_over_q)
        bl = Beamline([Drift(L=1.0)]; species_ref=sp, p_over_q_ref=p_over_q)
        track!(b, bl; notify=false)
        return Int(b.coords.state[1])
    end

    function main()
        println("ENV Julia=", VERSION, " BeamTracking=", pkgversion(BT),
                " Beamlines=", pkgversion(Beamlines), " KernelAbstractions=", pkgversion(KA))

        # 1. Generic AbstractRNG UInt23 sampler check (CUDA/Metal Philox2x32 device path):
        #    Random/src/generation.jl:29 masks UInt32 to 23 bits -> P(0.0f0) = 2^-23.
        u_hi = rand(ConstUInt32RNG(0xff800000), Float32)
        u_z  = rand(ConstUInt32RNG(0x00000000), Float32)
        u_1  = rand(ConstUInt32RNG(0x00000001), Float32)
        t_raw = sqrt(-2.0f0 * log(u_hi))
        t_fix = sqrt(-2.0f0 * log(1.0f0 - u_hi))
        @printf("DEVICE_RNG_MODEL u(0xff800000)=%.4g u(0x00000000)=%.4g u(0x00000001)=%.4g P_zero_device=2^-23=%.4g expected_u_in_open01=true derivation=Julia_Random_UInt23_sampler\n",
                u_hi, u_z, u_1, 2.0^-23)
        @printf("BOXMULLER_ZERO u=0 t_raw=%.4g z_sigma_1e-3=%.4g z_sigma_0=%.4g t_1_minus_u=%.4g finite_1_minus_u=%s expected=finite derivation=Box_Muller_transform\n",
                t_raw, t_raw * 1.0f-3, t_raw * 0.0f0, t_fix, string(isfinite(t_fix)))

        # 2. Direct sweep of BeamTracking.gaussian_random(::Backend, ...) vs CPU() and Float64.
        gpu = StandInGPUBackend()
        cpu = KA.CPU()
        sp = Species("electron")
        mc2 = Float32(M_ELECTRON)
        E0 = 18.0f9
        gamma = E0 / mc2
        # 18 GeV electron in half of a 3.8 m bend (k = 0.0034 m^-1)
        sigma_dpz = Float32(sqrt(55 / (24 * sqrt(3)) * 2.8179403205e-15 *
                                 (1.973269804e-7 / M_ELECTRON) * Float64(gamma)^5 * 0.0034^3 * 1.9))
        sigma_th  = Float32(sqrt(13 / 55) / Float64(gamma))

        Random.seed!(20270102)
        n_f32 = 150_000_000
        nf_gpu, max_gpu, hit_state = scan_gaussian(gpu, Float32, n_f32, sigma_dpz, sigma_th)
        Random.seed!(20270102)
        n_ctl = 20_000_000
        nf_cpu, max_cpu, _ = scan_gaussian(cpu, Float32, n_ctl, sigma_dpz, sigma_th)
        Random.seed!(20270102)
        nf_f64, max_f64, _ = scan_gaussian(gpu, Float64, n_ctl, Float64(sigma_dpz), Float64(sigma_th))
        @printf("SWEEP backend=StandInGPU T=Float32 n=%d nonfinite=%d expected_finite_count=0 host_expected_hits=%.4g rate=%.4g max_fin_over_sig=%.4g derivation=host_24bit_rand_rate_2^-24\n",
                n_f32, nf_gpu, n_f32 * 2.0^-24, nf_gpu / n_f32, max_gpu / sigma_dpz)
        @printf("SWEEP backend=CPU        T=Float32 n=%d nonfinite=%d expected=0 max_fin_over_sig=%.4g derivation=Gaussian_randn_finite\n",
                n_ctl, nf_cpu, max_cpu / sigma_dpz)
        @printf("SWEEP backend=StandInGPU T=Float64 n=%d nonfinite=%d expected=0 max_fin_over_sig=%.4g derivation=Float64_53bit_zero_rate_negligible\n",
                n_ctl, nf_f64, max_f64 / Float64(sigma_dpz))

        # 3. Replay the captured zero-draw state through gaussian_random, radiation, IBS, and a 1 m Drift.
        rng = Random.default_rng()
        copy!(rng, hit_state)
        u1_hit = rand(Float32); u2_hit = rand(Float32)

        copy!(rng, hit_state)
        dpz_nz, th_nz = BT.gaussian_random(gpu, sigma_dpz, sigma_th)
        copy!(rng, hit_state)
        dpz_z, th_z = BT.gaussian_random(gpu, 0.0f0, sigma_th)
        @printf("REPLAY_DRAW u1=%.4g u2=%.4g nonzero_sigma=(%.4g, %.4g) zero_sigma=(%.4g, %.4g) expected=finite derivation=Gaussian_kick_finite\n",
                u1_hit, u2_hit, dpz_nz, th_nz, dpz_z, th_z)

        # 3a. stochastic_radiation! throws DomainError on host Base.sincos(+-Inf); on GPU device math
        #     sincos(+-Inf) returns (NaN, NaN), storing px=py=NaN, pz=dpz -> STATE_LOST in 1 m Drift.
        p_over_q = -Float64(sqrt(Float64(E0)^2 - M_ELECTRON^2))
        b_rad = Bunch(v=zeros(Float32, 1, 6), species=sp, p_over_q_ref=p_over_q)
        copy!(rng, hit_state)
        rad_host_err = ""
        try
            BT.stochastic_radiation!(1, b_rad.coords, 0.0f0, gpu, -1.0f0, mc2, E0, 0.0f0,
                                     nothing, nothing, SA[1], SA[0.0034f0], SA[0.0f0], 1.9f0)
            rad_host_err = "no_throw"
        catch err
            rad_host_err = first(split(sprint(showerror, err), '\n'))
        end
        st_rad_nz  = track_drift_state(Float32[0 NaN 0 NaN 0 dpz_nz], sp, p_over_q)
        st_rad_z   = track_drift_state(Float32[0 NaN 0 NaN 0 dpz_z],  sp, p_over_q)
        st_rad_ctl = track_drift_state(Float32[0 0   0 0   0 1f-3],   sp, p_over_q)
        @printf("RAD_PROP host_sincos_err=\"%s\" drift_state_nz=%d drift_state_zero_field=%d drift_state_ctrl=%d expected_state=1 derivation=healthy_particle_survives_drift\n",
                rad_host_err, st_rad_nz, st_rad_z, st_rad_ctl)

        # 3b. Direct ibs_damping_and_diffusion! replay -> non-finite momenta -> STATE_LOST in 1 m Drift.
        T = Float32
        E_ibs = T(1.0e9); gamma_ibs = E_ibs / mc2; bg_ibs = sqrt(gamma_ibs^2 - 1.0f0)
        pq_ibs = -Float64(bg_ibs * mc2)
        I3 = SMatrix{3,3,T}(1,0,0, 0,1,0, 0,0,1)
        sigma_inv = SVector{21,T}(ntuple(k -> k in (1,7,12,16,19,21) ? T(1e6) : T(0), 21))
        stats = (inv(bg_ibs), gamma_ibs, T(1e-6), SA[T(1), T(1), T(1)],
                 SA[T(1e-6), T(1e-6), T(1e-6)], I3, I3, sigma_inv,
                 SA[T(0), T(0), T(0), T(0), T(0), T(0)])
        b_ibs = Bunch(v=zeros(T, 1, 6), species=sp, p_over_q_ref=pq_ibs)
        copy!(rng, hit_state)
        BT.ibs_damping_and_diffusion!(1, b_ibs.coords, gpu, Val(false), Val(true),
                                      stats, T(0), nothing, nothing, T(1.0))
        ibs_p = (b_ibs.coords.v[1, 2], b_ibs.coords.v[1, 4], b_ibs.coords.v[1, 6])
        st_ibs_before = Int(b_ibs.coords.state[1])
        bl_ibs = Beamline([Drift(L=1.0)]; species_ref=sp, p_over_q_ref=pq_ibs)
        track!(b_ibs, bl_ibs; notify=false)
        st_ibs_after = Int(b_ibs.coords.state[1])

        b_ibs_c = Bunch(v=zeros(T, 1, 6), species=sp, p_over_q_ref=pq_ibs)
        copy!(rng, hit_state)
        BT.ibs_damping_and_diffusion!(1, b_ibs_c.coords, cpu, Val(false), Val(true),
                                      stats, T(0), nothing, nothing, T(1.0))
        track!(b_ibs_c, bl_ibs; notify=false)
        st_ibs_ctrl = Int(b_ibs_c.coords.state[1])
        @printf("IBS_PROP kicked=(%.4g, %.4g, %.4g) state_before=%d state_after_drift=%d cpu_ctrl_state=%d expected_state=1 derivation=healthy_particle_survives_drift\n",
                ibs_p..., st_ibs_before, st_ibs_after, st_ibs_ctrl)

        reproduced = u_hi == 0.0f0 && u_z == 0.0f0 && u_1 == Float32(2.0^-23) &&
                     isinf(t_raw) && isfinite(t_fix) &&
                     nf_gpu > 0 && nf_cpu == 0 && nf_f64 == 0 &&
                     u2_hit == 0.0f0 && isinf(dpz_nz) && isnan(dpz_z) &&
                     st_rad_nz == Int(BT.STATE_LOST) && st_rad_z == Int(BT.STATE_LOST) &&
                     st_rad_ctl == Int(BT.STATE_ALIVE) &&
                     all(!isfinite, ibs_p) && st_ibs_after == Int(BT.STATE_LOST) &&
                     st_ibs_ctrl == Int(BT.STATE_ALIVE)
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |

