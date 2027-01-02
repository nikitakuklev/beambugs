---
title: "OPT-29: Implicit tracking fails for ForwardDiff parameter derivatives and Dual or TPS length derivatives"
hide:
  - toc
---

# OPT-29 — Implicit tracking fails for ForwardDiff parameter derivatives and Dual or TPS length derivatives

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [`src/kernels/implicit.jl:104-143`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L104-L143)<br>[`:190-225`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L190-L225)<br>[`:232`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L232)<br>[`:64-103`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L64-L103)<br>[`:155-189`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L155-L189)<br>[`src/kernels/implicit.jl:246-259`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L246-L259)<br>[`:271-284`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L271-L284)<br>[`:296-308`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L296-L308)<br>[`:326-338`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/implicit.jl#L326-L338)<br>[`SciBmad.jl/README.md:26-27`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/README.md#L26-L27)<br>[`:58-59`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/README.md#L58-L59)<br>[`Beamlines.jl/src/misc.jl:87-115`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/misc.jl#L87-L115) |

In BeamTracking's implicit integrator, differentiating with ForwardDiff with respect to a four-potential strength k, reference curvature `g_ref` or reference momentum P₀ throws `MethodError: no method matching Float64(::ForwardDiff.Dual…)` in both fixed-point and Newton modes, while differentiating with respect to element length L throws `MethodError` for both ForwardDiff and GTPSA truncated power series (TPS). For normalized potential A_s = −kx (horizontal position x) with proton momentum P₀c = 4mc²/3 (rest energy mc²), L = 0.5500 m and k = 0.03700 m⁻¹, Hamilton's equations give exact exit horizontal-momentum derivatives ∂pₓ/∂k = −0.5500 m and ∂pₓ/∂L = −0.03700 m⁻¹, matching central differences within 10⁻¹². Plain tracking, ForwardDiff with respect to incoming pₓ, and TPS with respect to k, `g_ref` and P₀ succeed.

Run `julia OPT-29.jl`.

??? example "Reproducer: OPT-29.jl"

    [Download OPT-29.jl](OPT-29.jl)

    ```julia
    # OPT-29: Implicit tracking fails for ForwardDiff parameter derivatives and Dual or TPS length derivatives
    #
    # In BeamTracking's implicit integrator, differentiating with ForwardDiff with respect to a
    # four-potential strength k, reference curvature `g_ref` or reference momentum P₀ throws `MethodError:
    # no method matching Float64(::ForwardDiff.Dual…)` in both fixed-point and Newton modes, while
    # differentiating with respect to element length L throws `MethodError` for both ForwardDiff and
    # GTPSA truncated power series (TPS). For normalized potential A_s = −kx (horizontal position x)
    # with proton momentum P₀c = 4mc²/3 (rest energy mc²), L = 0.5500 m and k = 0.03700 m⁻¹, Hamilton's
    # equations give exact exit horizontal-momentum derivatives ∂pₓ/∂k = −0.5500 m and ∂pₓ/∂L =
    # −0.03700 m⁻¹, matching central differences within 10⁻¹². Plain tracking, ForwardDiff with respect
    # to incoming pₓ, and TPS with respect to k, `g_ref` and P₀ succeed.
    #
    # The script imports BeamTracking, Beamlines, ForwardDiff, GTPSA and AtomicAndPhysicalConstants
    # directly and tracks a proton with initial pₓ = 0.023 through L = 0.55 m of A_s = −kx in three
    # second-order implicit steps, in both fixed-point and Newton modes. It checks plain tracking
    # against pₓ − kL, central differences against −L and −k, ForwardDiff with respect to incoming pₓ
    # against 1, and GTPSA TPS derivatives with respect to uniform and quadrupole potential strengths k,
    # curvature `g_ref` and reference momentum against central differences. It then tests ForwardDiff on
    # k, `g_ref`, reference momentum and L, GTPSA TPS on L, and direct `implicit_step!` kernel calls on
    # k and L, reporting each failing frame and printing `DEFECT REPRODUCED` when any expected failure
    # occurs.
    using BeamTracking, Beamlines, ForwardDiff, GTPSA, AtomicAndPhysicalConstants, LinearAlgebra, Printf
    const BT = BeamTracking
    const FD = ForwardDiff
    BLAS.set_num_threads(1)

    const SP = Species("proton")
    const R0 = (4 / 3) * massof(SP) / C_LIGHT
    const LEN = 0.55
    const K = 0.037
    const INITIAL = [0.013 0.023 -0.009 -0.014 0.025 0.04]

    println("ENV Julia=", VERSION, " BeamTracking=", pkgversion(BT),
            " Beamlines=", pkgversion(Beamlines), " ForwardDiff=", pkgversion(FD),
            " GTPSA=", pkgversion(GTPSA), " APC=", pkgversion(AtomicAndPhysicalConstants))

    # Uniform vertical magnetic field in a gauge with only A_s nonzero:
    # H = -sqrt((eta + 1/beta0)^2 - mtilde^2 - px^2 - py^2) + k*x + eta/beta0.
    # Hamilton's equations give dpx/ds = -k exactly, so px_out = px_in - k*L,
    # dpx_out/dk = -L and dpx_out/dL = -k.
    function uniform_potential(x, y, s, t, p)
        z = zero(x)
        k = p[1]
        return (z, z, z, -k * x), ntuple(j -> j == 13 ? -k : z, 16)
    end

    # Quadrupole potential A_s = -k*(x^2 - y^2)/2 for a nonlinear-in-coordinates check.
    function quad_potential(x, y, s, t, p)
        z = zero(x)
        k = p[1]
        return (z, z, z, -k * (x * x - y * y) / 2), ntuple(j -> j == 13 ? -k * x : j == 14 ? k * y : z, 16)
    end

    function track_implicit(newton; k=K, L=LEN, R=R0, dpx=0.0, proto=0.0, V=nothing,
                            g=nothing, f=uniform_potential, n=3, tref=0.0)
        v = isnothing(V) ? INITIAL .+ zero(proto) : copy(V)
        v[1, 2] += dpx
        e = isnothing(g) ?
            LatElement(L=L, four_potential=f, four_potential_params=(k,),
                       four_potential_normalized=true,
                       tracking_method=Implicit(order=2, use_newton=newton), n_steps=n) :
            LatElement(L=L, g_ref=g, four_potential=f, four_potential_params=(k,),
                       four_potential_normalized=true,
                       tracking_method=Implicit(order=2, use_newton=newton), n_steps=n)
        b = Bunch(v; species=SP, p_over_q_ref=R, t_ref=tref)
        BT.track!(b, Beamline([e]; species_ref=SP, p_over_q_ref=R); use_explicit_SIMD=false)
        @assert b.coords.state[1] == BT.STATE_ALIVE
        return vec(b.coords.v[1, :])
    end

    central_diff(f, x, h) = (f(x + h) .- f(x - h)) ./ (2 * h)

    function check_case(f, expected, label)
        try
            got = f()
            err = maximum(abs.(got .- expected))
            @printf("%s SUCCEEDED max_err=%.3g\n", label, err)
            return err >= 1e-8
        catch err
            msg = first(split(sprint(showerror, err), '\n'))
            frames = [string(fr.func, " ", basename(String(fr.file)), ":", fr.line)
                      for fr in stacktrace(catch_backtrace())
                      if occursin("implicit.jl", String(fr.file))]
            println(label, " FAILED exception_type=", typeof(err),
                    " error=", msg, " frames=", join(frames, " <- "))
            @assert err isa MethodError
            return true
        end
    end

    # 6 orbital variables plus 1 parameter slot in the 7th differential for TPS parameter derivatives.
    const D7 = Descriptor(7, 2)
    const DX = vars(D7)
    const VT = TPS64{GTPSA.Dynamic}[INITIAL[j] + DX[j] for _ in 1:1, j in 1:6]
    tps_param_deriv(v) = [t[7] for t in v]

    # Direct implicit_step! kernel checks exclude lattice promotion, BatchParam and builder shortcuts.
    const MT, GS, B0 = Base.get_extension(BT, :BeamTrackingBeamlinesExt).drift_params(SP, R0)
    function make_mad_v(proto, is_tps_case)
        v = is_tps_case ? copy(VT) : (INITIAL .+ zero(proto))
        v[1, 5] = v[1, 5] / ((1 + INITIAL[6]) / sqrt((1 + INITIAL[6])^2 + MT^2))
        v[1, 6] = sqrt((1 + INITIAL[6])^2 + MT^2) - 1 / B0 + (is_tps_case ? DX[6] : zero(proto))
        return v
    end

    function direct_step(k, L, newton; is_tps_case=false)
        v = make_mad_v(k + L, is_tps_case)
        b = Bunch(v; species=SP, p_over_q_ref=R0)
        BT.implicit_step!(1, b.coords, L / 2, B0, MT, 0.0, uniform_potential, (k,), R0,
                          Val(true), Val(newton), L)
        return b.coords.v[1, 2]
    end

    function run_all()
        reproduced = false

        for newton in (false, true)
            numeric = track_implicit(newton)
            exact_px = INITIAL[2] - K * LEN
            @assert abs(numeric[2] - exact_px) < 5e-16
            @printf("CONTROL newton=%s numeric_px=%.17g exact_px=%.17g residual=%.3g derivation=px_in-k*L\n",
                    newton, numeric[2], exact_px, abs(numeric[2] - exact_px))

            for h in (2e-5, 1e-6)
                dk_cd = central_diff(k -> track_implicit(newton; k=k), K, h)
                @assert abs(dk_cd[2] + LEN) < 2e-12
                @printf("CONTROL newton=%s fd_dpx_dk h=%.1g observed=%.17g expected=%.17g error=%.3g derivation=-L\n",
                        newton, h, dk_cd[2], -LEN, abs(dk_cd[2] + LEN))
            end
            dL_cd = central_diff(L -> track_implicit(newton; L=L), LEN, 1e-5)
            @assert abs(dL_cd[2] + K) < 2e-12
            @printf("CONTROL newton=%s fd_dpx_dL h=1e-5 observed=%.17g expected=%.17g error=%.3g derivation=-k\n",
                    newton, dL_cd[2], -K, abs(dL_cd[2] + K))

            in_px_ad = FD.derivative(a -> track_implicit(newton; dpx=a, proto=a)[2], 0.0)
            @assert abs(in_px_ad - 1.0) < 5e-15
            @printf("CONTROL newton=%s ForwardDiff_dpx_dpxin=%.17g expected=1 derivation=d(px_in-k*L)/dpx_in\n",
                    newton, in_px_ad)

            dk_ref = central_diff(k -> track_implicit(newton; k=k), K, 1e-5)
            dk_quad_ref = central_diff(k -> track_implicit(newton; k=k, f=quad_potential), 0.8, 1e-5)
            dg_ref = central_diff(g -> track_implicit(newton; g=g), 0.05, 1e-5)
            dR_ref = central_diff(s -> track_implicit(newton; R=s * R0), 1.0, 1e-5)

            # Working TPS controls: uniform k, quadrupole k, curvature g_ref, reference momentum R.
            for (name, got, ref) in (
                ("TPS_k_uniform", tps_param_deriv(track_implicit(newton; k=K + DX[7], V=VT)), dk_ref),
                ("TPS_k_quad", tps_param_deriv(track_implicit(newton; k=0.8 + DX[7], V=VT, f=quad_potential)), dk_quad_ref),
                ("TPS_g_ref", tps_param_deriv(track_implicit(newton; g=0.05 + DX[7], V=VT)), dg_ref),
                ("TPS_R_ref", tps_param_deriv(track_implicit(newton; R=R0 * (1 + DX[7]), V=VT, tref=zero(DX[1]))), dR_ref),
            )
                err = maximum(abs.(got .- ref))
                @assert err < 1e-8
                @printf("CONTROL newton=%s %s dpx=%.6g max_err_vs_cd=%.3g\n", newton, name, got[2], err)
            end

            # Failing ForwardDiff parameter derivatives (implicit.jl:232) and Dual/TPS length L (implicit.jl:259 or :306).
            reproduced |= check_case(() -> FD.derivative(k -> track_implicit(newton; k=k, proto=k), K),
                                     dk_ref, "CASE newton=$newton ForwardDiff_k_uniform")
            reproduced |= check_case(() -> FD.derivative(k -> track_implicit(newton; k=k, proto=k, f=quad_potential), 0.8),
                                     dk_quad_ref, "CASE newton=$newton ForwardDiff_k_quad")
            reproduced |= check_case(() -> FD.derivative(g -> track_implicit(newton; g=g, proto=g), 0.05),
                                     dg_ref, "CASE newton=$newton ForwardDiff_g_ref")
            reproduced |= check_case(() -> FD.derivative(s -> track_implicit(newton; R=s * R0, proto=s, tref=zero(s)), 1.0),
                                     dR_ref, "CASE newton=$newton ForwardDiff_R_ref")
            reproduced |= check_case(() -> FD.derivative(L -> track_implicit(newton; L=L, proto=L, tref=zero(L)), LEN),
                                     dL_cd, "CASE newton=$newton ForwardDiff_L")
            reproduced |= check_case(() -> tps_param_deriv(track_implicit(newton; L=LEN + DX[7], V=VT, tref=zero(DX[1]))),
                                     dL_cd, "CASE newton=$newton TPS_L")
        end

        for newton in (false, true)
            @assert abs(direct_step(K, LEN, newton) - (INITIAL[2] - K * LEN)) < 5e-16
            reproduced |= check_case(() -> [FD.derivative(k -> direct_step(k, LEN, newton), K)],
                                     [-LEN], "DIRECT newton=$newton ForwardDiff_k")
            reproduced |= check_case(() -> [FD.derivative(L -> direct_step(K, L, newton), LEN)],
                                     [-K], "DIRECT newton=$newton ForwardDiff_L")
            reproduced |= check_case(() -> [direct_step(K, LEN + DX[7], newton; is_tps_case=true)[7]],
                                     [-K], "DIRECT newton=$newton TPS_L")
        end

        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    run_all()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | BeamTracking main (`d8e45fdc25db`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | BeamTracking main (`d8e45fdc25db`), source, Julia 1.13.2, CPU, Float64, serial |

