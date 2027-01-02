---
title: "COL-21: IBS on an element makes find_closed_orbit and twiss fail"
hide:
  - toc
---

# COL-21 — IBS on an element makes `find_closed_orbit` and `twiss` fail

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [`ext/BeamTrackingBeamlinesExt/general_bl.jl:3–25`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L3-L25)<br>[`general_bl.jl:20`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L20)<br>[`general_bl.jl:18`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L18)<br>[`general_bl.jl:36–37`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L36-L37)<br>[`src/utils/beam_statistics.jl:16–23`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/beam_statistics.jl#L16-L23)<br>[`beam_statistics.jl:18`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/beam_statistics.jl#L18)<br>[`general_bl.jl:54`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L54)<br>[`src/kernels/ibs_kick.jl:5`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/ibs_kick.jl#L5)<br>[`unpack_bl.jl:281`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L281)<br>[`unpack_bl.jl:170`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L170)<br>[`src/utils/ibs_integrals.jl:14`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/utils/ibs_integrals.jl#L14)<br>[`julia/src/twiss/twiss.jl:318`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss.jl#L318)<br>[`twiss.jl:610–611`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss.jl#L610-L611)<br>[`julia/src/closed_orbit.jl:313`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L313)<br>[`closed_orbit.jl:144–148`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L144-L148)<br>[`169–172`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L169-L172)<br>[`SciBmad.jl/docs/src/collective.md:38–49`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/collective.md#L38-L49) |

Selecting an intrabeam-scattering (IBS) model on a positive-length element makes single-particle optics (`find_closed_orbit`, `twiss`, and one-turn Jacobians) and any `ForwardDiff.Dual` or `GTPSA.TPS` bunch throw during tracking, regardless of bunch size. The IBS builder forms and inverts the 6×6 coordinate covariance before the kernel checks coordinate types: a single-particle `Float64`, `Dual`, or current-descriptor `TPS` bunch has a singular covariance and throws `SingularException`, a `TPS` bunch with no current `Descriptor` or a different current `Descriptor` fails while forming weights or weighted means, and even a 200-particle `Dual` or `TPS` bunch with a regular covariance throws `MethodError` for `ldiv!` in the 6×6 inverse. Single-particle optics and non-primitive derivative coordinates are skipped by the IBS kernel and must return the IBS-free result, as they do when `ignore_params` excludes `IBSParams`. For a 16-cell electron FODO ring at 250.0 MeV/c with IBS on one 0.5000 m drift, one-turn orbit and Jacobian tracking fail with `SingularException` for the combined and damping-only models instead of returning the zero orbit and the fractional tunes 0.2411 and 0.1424 (matching the transfer-matrix tunes 2.241 and 1.142), and a 200-particle `Dual` or `TPS` bunch through that drift fails with `MethodError` while a 200-particle `Float64` bunch succeeds. IBS on a zero-length element leaves all cases unchanged.

Run `julia COL-21.jl`.

??? example "Reproducer: COL-21.jl"

    [Download COL-21.jl](COL-21.jl)

    ```julia
    # COL-21: IBS on an element makes `find_closed_orbit` and `twiss` fail
    #
    # Selecting an intrabeam-scattering (IBS) model on a positive-length element makes single-particle
    # optics (`find_closed_orbit`, `twiss`, and one-turn Jacobians) and any `ForwardDiff.Dual` or
    # `GTPSA.TPS` bunch throw during tracking, regardless of bunch size. The IBS builder forms and
    # inverts the 6×6 coordinate covariance before the kernel checks coordinate types: a
    # single-particle `Float64`, `Dual`, or current-descriptor `TPS` bunch has a singular covariance
    # and throws `SingularException`, a `TPS` bunch with no current `Descriptor` or a different current
    # `Descriptor` fails while forming weights or weighted means, and even a 200-particle `Dual` or
    # `TPS` bunch with a regular covariance throws `MethodError` for `ldiv!` in the 6×6 inverse.
    # Single-particle optics and non-primitive derivative coordinates are skipped by the IBS kernel and
    # must return the IBS-free result, as they do when `ignore_params` excludes `IBSParams`. For a
    # 16-cell electron FODO ring at 250.0 MeV/c with IBS on one 0.5000 m drift, one-turn orbit and
    # Jacobian tracking fail with `SingularException` for the combined and damping-only models instead
    # of returning the zero orbit and the fractional tunes 0.2411 and 0.1424 (matching the
    # transfer-matrix tunes 2.241 and 1.142), and a 200-particle `Dual` or `TPS` bunch through that
    # drift fails with `MethodError` while a 200-particle `Float64` bunch succeeds. IBS on a
    # zero-length element leaves all cases unchanged.
    #
    # The script tests `BeamTracking.track!` directly (without SciBmad): (1) 1-particle `Float64`,
    # `ForwardDiff.Dual` and `GTPSA.TPS` bunches (including prepared tracking, absent current
    # `Descriptor`, and mismatched current `Descriptor`) through a 0.5000 m IBS drift and quadrupole,
    # (2) 200-particle Gaussian `Float64`, `Dual` and `TPS` bunches with regular covariance, (3)
    # few-particle `Float64` bunches (`n = 2, 3, 5, 6, 7, 8, 10`), and (4) the 16-cell electron FODO
    # ring's one-turn `Float64` orbit and `ForwardDiff`/`GTPSA` Jacobians against hard-edge 2×2
    # transfer-matrix tunes, with `IBSModel.None`, `ignore_params = [IBSParams]` and a zero-length
    # `Marker` as controls.
    using BeamTracking, Beamlines, GTPSA, ForwardDiff, AtomicAndPhysicalConstants
    using LinearAlgebra, Random, Printf

    const BT = BeamTracking
    const FD = ForwardDiff
    const EXT = Base.get_extension(BT, :BeamTrackingBeamlinesExt)
    const NODESC = GTPSA.desc_current  # capture before creating any Descriptor

    BLAS.set_num_threads(1)
    Threads.nthreads() == 1 || error("Run with JULIA_NUM_THREADS=1")

    const SP = Species("electron")
    const PC = 250e6
    const NCELL = 16
    const LD, LQ, LB = 0.50, 0.28, 0.85
    const KF, KD = 1.40, -1.26
    const ANGLE = pi / 16
    const ACTIVE_MODELS = (IBSModel.Gaussian, IBSModel.GaussianDampingOnly, IBSModel.GaussianFluctuationsOnly)

    function describe(err::Exception)
        msg = first(split(sprint(showerror, err), '\n'))
        name = string(nameof(typeof(err)))
        return startswith(msg, name) ? msg : string(name, ": ", msg)
    end
    describe(x) = string(x)

    function attempt(f)
        try
            return f()
        catch err
            return err
        end
    end

    val(x::FD.Dual) = FD.value(x)
    val(x::GTPSA.TPS64) = x[0]
    val(x) = x

    function duals(x)
        T = FD.Dual{FD.Tag{typeof(duals),Float64},Float64,6}
        return T[T(x[i, j], FD.Partials(ntuple(k -> k == j ? 1.0 : 0.0, 6))) for i in axes(x, 1), j in 1:6]
    end

    function tps_mat(x, d)
        dx = GTPSA.vars(d)
        return GTPSA.TPS64{GTPSA.Dynamic}[x[i, j] + dx[j] for i in axes(x, 1), j in 1:6]
    end

    function drift_quad_line(model; ignored=false, L=LD)
        d = Drift(name="ibs_drift", L=L, ibs_model=model)
        ignored && (d.ignore_params = [IBSParams])
        return Beamline([d, Quadrupole(name="qf", L=LQ, Kn1=KF)]; species_ref=SP, pc_ref=PC)
    end

    function track_line(v, model; ignored=false, L=LD, prepared=false, w=nothing)
        bl = drift_quad_line(model; ignored, L)
        b = Bunch(v=copy(v), species=SP, p_over_q_ref=bl.p_over_q_ref, weight=w)
        if prepared
            BT.track!(b, EXT.prepare(b, bl; notify=false); use_explicit_SIMD=false)
        else
            BT.track!(b, bl; use_explicit_SIMD=false, notify=false)
        end
        return b.coords.v
    end

    function ring(model; ignored=false, on_marker=false)
        marker = Marker(name="entrance")
        entrance = Drift(name="ibs_drift", L=LD)
        selected = on_marker ? marker : entrance
        selected.ibs_model = model
        ignored && (selected.ignore_params = [IBSParams])
        d = Drift(name="d", L=LD)
        qf = Quadrupole(name="qf", L=LQ, Kn1=KF)
        qd = Quadrupole(name="qd", L=LQ, Kn1=KD)
        b = SBend(name="b", L=LB, angle=ANGLE)
        line = LatElement[marker, entrance, qf, b, d, qd, b]
        for _ in 2:NCELL
            append!(line, [d, qf, b, d, qd, b])
        end
        return Beamline(line; species_ref=SP, pc_ref=PC)
    end

    # Hard-edge paraxial transfer matrices: quadrupole of strength k, and sector bend focusing with
    # k = (angle/L)^2 horizontally and not vertically. Cell tune is acos(tr(M)/2)/(2pi).
    function transfer(k, len)
        k == 0 && return [1.0 len; 0.0 1.0]
        t = sqrt(abs(k)) * len
        c, s = k > 0 ? (cos(t), sin(t)) : (cosh(t), sinh(t))
        return [c s / sqrt(abs(k)); -k * s / sqrt(abs(k)) c]
    end

    function matrix_tune(plane)
        kb = plane == 1 ? (ANGLE / LB)^2 : 0.0
        sgn = plane == 1 ? 1 : -1
        m = Matrix{Float64}(I, 2, 2)
        for (k, len) in ((0.0, LD), (sgn * KF, LQ), (kb, LB), (0.0, LD), (sgn * KD, LQ), (kb, LB))
            m = transfer(k, len) * m
        end
        return NCELL * acos(tr(m) / 2) / (2 * pi)
    end

    function frac_tune(M, plane)
        k = 2 * plane - 1
        c = (M[k, k] + M[k + 1, k + 1]) / 2
        q = acos(c) / (2 * pi)
        return M[k, k + 1] < 0 ? 1 - q : q
    end

    function one_turn(v, bl)
        b = Bunch(v=copy(v), species=SP, p_over_q_ref=bl.p_over_q_ref)
        BT.track!(b, bl; scalar_params=true, use_explicit_SIMD=false, notify=false)
        return vec(b.coords.v[1, :])
    end

    jac_fd(bl) = FD.jacobian(x -> one_turn(collect(reshape(x, 1, 6)), bl), zeros(6))
    function jac_tps(bl, d)
        dx = GTPSA.vars(d)
        r = one_turn(GTPSA.TPS64{GTPSA.Dynamic}[t for _ in 1:1, t in dx], bl)
        return [r[i][j] for i in 1:6, j in 1:6]
    end

    function main()
        @printf("ENV Julia=%s BeamTracking=%s Beamlines=%s GTPSA=%s ForwardDiff=%s threads=%d\n",
                VERSION, pkgversion(BT), pkgversion(Beamlines), pkgversion(GTPSA),
                pkgversion(FD), Threads.nthreads())
        reproduced = true

        # Part 1: 1-particle Float64, Dual and TPS bunches (including prepared tracking and Descriptor checks).
        x0 = [1e-4 2e-5 -1e-4 1e-5 1e-3 1e-4]
        D1 = GTPSA.Descriptor(6, 1)
        D3 = GTPSA.Descriptor(6, 3)
        vt3 = tps_mat(x0, D3)

        one_particle_sets = (
            ("1p_Float64", x0, D1),
            ("1p_Dual6", duals(x0), D1),
            ("1p_TPS_ord1_current_desc", tps_mat(x0, D1), D1),
            ("1p_TPS_ord3_no_current_desc", vt3, NODESC),
            ("1p_TPS_ord3_other_current_desc", vt3, D1),
        )

        for (tag, v, cur_desc) in one_particle_sets
            GTPSA.desc_current = cur_desc
            ref = track_line(v, IBSModel.None)
            ref0 = track_line(v, IBSModel.None; L=0.0)
            for model in ACTIVE_MODELS
                r = attempt(() -> track_line(v, model))
                println("SINGLE tag=$tag model=$model mode=direct observed=", describe(r))
                reproduced &= r isa Exception
            end
            rp = attempt(() -> track_line(v, IBSModel.Gaussian; prepared=true))
            println("SINGLE tag=$tag model=Gaussian mode=prepared observed=", describe(rp))
            reproduced &= rp isa Exception

            r_ign = track_line(v, IBSModel.Gaussian; ignored=true)
            r_l0 = track_line(v, IBSModel.Gaussian; L=0.0)
            @assert all(val.(r_ign) .== val.(ref)) && all(val.(r_l0) .== val.(ref0))
            println("CONTROL tag=$tag ignore_IBSParams_equal_to_IBS_free=true L0_equal_to_IBS_free=true")
        end

        # Part 2: 200-particle Gaussian bunch with regular 6x6 covariance (weight 1e6 each).
        GTPSA.desc_current = D1
        Random.seed!(3)
        N = 200
        big = randn(N, 6) .* [1e-4 1e-5 1e-4 1e-5 1e-3 1e-4]
        ref_f64 = track_line(big, IBSModel.None; w=1e6)
        ibs_f64 = track_line(big, IBSModel.GaussianDampingOnly; w=1e6)
        max_dv = maximum(abs, ibs_f64 - ref_f64)
        @assert isfinite(max_dv) && max_dv > 0
        @printf("CONTROL tag=200p_Float64 model=GaussianDampingOnly max_abs_dv=%.6e finite=true\n", max_dv)

        for (tag, v) in (("200p_Dual6", duals(big)), ("200p_TPS_ord1", tps_mat(big, D1)))
            GTPSA.desc_current = D1
            ref = track_line(v, IBSModel.None; w=1e6)
            ref0 = track_line(v, IBSModel.None; L=0.0, w=1e6)
            r_ign = track_line(v, IBSModel.GaussianDampingOnly; ignored=true, w=1e6)
            r_l0 = track_line(v, IBSModel.GaussianDampingOnly; L=0.0, w=1e6)
            @assert all(val.(r_ign) .== val.(ref)) && all(val.(r_l0) .== val.(ref0))
            r = attempt(() -> track_line(v, IBSModel.GaussianDampingOnly; w=1e6))
            println("MULTI tag=$tag model=GaussianDampingOnly observed=", describe(r),
                    " ignore_IBSParams_equal_to_IBS_free=true L0_equal_to_IBS_free=true")
            reproduced &= r isa MethodError
        end

        # Part 3: few-particle Float64 bunches (n = 2, 3, 5 throw DomainError; n >= 6 succeed).
        for n in (2, 3, 5, 6, 7, 8, 10)
            r = attempt(() -> track_line(big[1:n, :], IBSModel.GaussianDampingOnly; w=1e6))
            status = r isa Exception ? describe(r) : "ok finite=$(all(isfinite, r))"
            println("FEW_FLOAT64 n=$n model=GaussianDampingOnly observed=$status")
            if n in (2, 3, 5)
                @assert r isa DomainError
            else
                @assert !(r isa Exception) && all(isfinite, r)
            end
        end

        # Part 4: 16-cell electron FODO ring one-turn orbit and ForwardDiff/GTPSA Jacobians.
        GTPSA.desc_current = D1
        q_full_ref = (matrix_tune(1), matrix_tune(2))
        q_frac_ref = (mod(q_full_ref[1], 1.0), mod(q_full_ref[2], 1.0))

        bl_none = ring(IBSModel.None)
        orb_ref = one_turn(zeros(1, 6), bl_none)
        jfd_ref = jac_fd(bl_none)
        jtps_ref = jac_tps(bl_none, D1)
        q_fd_ref = (frac_tune(jfd_ref, 1), frac_tune(jfd_ref, 2))
        q_tps_ref = (frac_tune(jtps_ref, 1), frac_tune(jtps_ref, 2))
        @assert all(iszero, orb_ref)
        @assert maximum(abs, q_fd_ref .- q_frac_ref) < 1e-9
        @assert maximum(abs, q_tps_ref .- q_frac_ref) < 1e-9
        @printf("RING_CONTROL model=None orbit_max=%.1g fd_frac_tunes=(%.12f, %.12f) tps_frac_tunes=(%.12f, %.12f) matrix_full_tunes=(%.12f, %.12f) derivation=hard-edge_2x2_transfer_matrices\n",
                maximum(abs, orb_ref), q_fd_ref[1], q_fd_ref[2], q_tps_ref[1], q_tps_ref[2],
                q_full_ref[1], q_full_ref[2])

        for (model, ignored, on_marker) in ((IBSModel.Gaussian, true, false),
                                            (IBSModel.GaussianDampingOnly, true, false),
                                            (IBSModel.Gaussian, false, true))
            bl = ring(model; ignored, on_marker)
            orb = one_turn(zeros(1, 6), bl)
            jfd = jac_fd(bl)
            jtps = jac_tps(bl, D1)
            same = isequal(orb, orb_ref) && isequal(jfd, jfd_ref) && isequal(jtps, jtps_ref)
            println("RING_CONTROL model=$model ignore_IBSParams=$ignored zero_length_element=$on_marker equal_to_IBS_free=$same")
            same || error("ring control differs from IBS-free optics")
        end

        for model in (IBSModel.Gaussian, IBSModel.GaussianDampingOnly)
            bl = ring(model)
            r_orb = attempt(() -> one_turn(zeros(1, 6), bl))
            r_fd = attempt(() -> jac_fd(bl))
            r_tps = attempt(() -> jac_tps(bl, D1))
            println("RING_CASE model=$model op=Float64_orbit observed=", describe(r_orb), " expected=zero_orbit")
            println("RING_CASE model=$model op=ForwardDiff_jacobian observed=", describe(r_fd),
                    " expected=", q_fd_ref)
            println("RING_CASE model=$model op=GTPSA_jacobian observed=", describe(r_tps),
                    " expected=", q_tps_ref)
            reproduced &= (r_orb isa SingularException) && (r_fd isa SingularException) && (r_tps isa SingularException)
        end

        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

