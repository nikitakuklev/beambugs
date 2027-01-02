---
title: "OPT-41: find_closed_orbit accepts lost particles as converged"
hide:
  - toc
---

# OPT-41 — `find_closed_orbit` accepts lost particles as converged

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SciBmad commit [`10ee7eb`](https://github.com/bmad-sim/SciBmad.jl/commit/10ee7ebb700e), committed 2026-12-30 |
| Source | [`julia/src/closed_orbit.jl:131-151`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L131-L151)<br>[`julia/src/closed_orbit.jl:153-176`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L153-L176)<br>[`julia/src/closed_orbit.jl:198-216`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L198-L216)<br>[`julia/src/closed_orbit.jl:372-377`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L372-L377)<br>[`julia/src/twiss/twiss.jl:610-616`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss.jl#L610-L616)<br>[`julia/src/dynamic_aperture.jl:233-252`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/dynamic_aperture.jl#L233-L252)<br>[`julia/src/dynamic_aperture.jl:471`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/dynamic_aperture.jl#L471)<br>[`:486`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/dynamic_aperture.jl#L486)<br>[`julia/src/closed_orbit.jl:223-235`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/closed_orbit.jl#L223-L235)<br>[`docs/src/co.md:63-73`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/co.md#L63-L73) |

`find_closed_orbit` never checks particle survival after tracking, and `twiss` and `dynamic_aperture` check only its Newton return code. Because a lost particle retains its coordinates from loss, the one-turn residual vanishes at the truncated prefix's fixed point whenever that fixed point lies outside the aperture, reporting success for a lost particle and returning silent truncated-ring optics from `twiss`. In an 18.00 GeV electron FODO ring with a ±40.00 mm aperture, `find_closed_orbit` succeeds at horizontal orbit x = −98.08 mm (lost) and `twiss` gives horizontal tune Q₁ = 0.04494 and beta function β₁ = 13.48 m instead of the full ring's −50.63 mm, 0.08819 and 13.73 m. Batched searches, off-center guesses on a valid ±55.00 mm ring, and upstream RF-ring losses (silently reclassified as coasting) fail identically; iterates clearing all apertures or truncated fixed points inside the aperture do not.

Run `julia OPT-41.jl`.

??? example "Reproducer: OPT-41.jl"

    [Download OPT-41.jl](OPT-41.jl)

    ```julia
    # OPT-41: `find_closed_orbit` accepts lost particles as converged
    #
    # `find_closed_orbit` never checks particle survival after tracking, and `twiss` and
    # `dynamic_aperture` check only its Newton return code. Because a lost particle retains its
    # coordinates from loss, the one-turn residual vanishes at the truncated prefix's fixed point
    # whenever that fixed point lies outside the aperture, reporting success for a lost particle and
    # returning silent truncated-ring optics from `twiss`. In an 18.00 GeV electron FODO ring with a
    # ±40.00 mm aperture, `find_closed_orbit` succeeds at horizontal orbit x = −98.08 mm (lost) and
    # `twiss` gives horizontal tune Q₁ = 0.04494 and beta function β₁ = 13.48 m instead of the full
    # ring's −50.63 mm, 0.08819 and 13.73 m. Batched searches, off-center guesses on a valid ±55.00 mm
    # ring, and upstream RF-ring losses (silently reclassified as coasting) fail identically; iterates
    # clearing all apertures or truncated fixed points inside the aperture do not.
    #
    # Builds two electron rings (an 18.00 GeV two-cell coasting FODO ring and a 3.000 GeV eight-cell
    # 6D RF ring) with horizontal marker apertures and compares `find_closed_orbit`, `twiss`, and
    # `dynamic_aperture` against an independent central-difference Newton and tracked-Jacobian oracle
    # on both the full and truncated rings. Exercises single-particle scraping, a valid-aperture ring
    # with an off-center initial guess, batched momentum-offset orbits, and upstream RF-ring loss that
    # reclassifies the ring as coasting. Wide-aperture runs and a reordered ring whose truncated fixed
    # point lies inside the aperture serve as controls.
    using SciBmad, LinearAlgebra, Logging, Printf
    using SciBmad.BeamTracking: track!, STATE_ALIVE

    const BS = SciBmad.BatchSolve

    mutable struct WarnCounter <: AbstractLogger
        count::Int
    end
    Logging.min_enabled_level(::WarnCounter) = Logging.Warn
    Logging.shouldlog(::WarnCounter, level, _module, group, id) = level >= Logging.Warn
    Logging.handle_message(c::WarnCounter, args...; kwargs...) = (c.count += 1; nothing)

    # Independent central-difference Newton solver on one-turn `track!`.
    function fd_newton_co(bl, x0; coast::Bool=true, h::Float64=1e-7, tol::Float64=1e-13, maxiter::Int=50)
        n = coast ? 4 : 6
        delta = length(x0) == 6 ? x0[6] : 0.0
        function residual(u)
            v = zeros(1, 6)
            if coast
                v[1, 1:4] .= u
                v[1, 6] = delta
            else
                v[1, :] .= u
            end
            b = Bunch(copy(v))
            track!(b, bl; notify=false)
            out = coast ? vec(b.coords.v[1, 1:4]) : vec(b.coords.v[1, :])
            return out .- u, b.coords.state[1]
        end
        u = copy(x0[1:n])
        for iter in 1:maxiter
            f, st = residual(u)
            norm(f) < tol && return u, norm(f), st, iter - 1
            J = zeros(n, n)
            for j in 1:n
                e = zeros(n); e[j] = h
                fp, _ = residual(u .+ e)
                fm, _ = residual(u .- e)
                J[:, j] = (fp .- fm) ./ (2h)
            end
            u .-= J \ f
        end
        f, st = residual(u)
        return u, norm(f), st, maxiter
    end

    # Independent central-difference one-turn Jacobian around v0.
    function fd_jacobian(bl, v0; h::Float64=1e-7)
        J = zeros(6, 6)
        for j in 1:6
            vp = copy(v0); vp[1, j] += h
            vm = copy(v0); vm[1, j] -= h
            bp = Bunch(vp); track!(bp, bl; notify=false)
            bm = Bunch(vm); track!(bm, bl; notify=false)
            J[:, j] = vec(bp.coords.v .- bm.coords.v) ./ (2h)
        end
        return J
    end

    # Uncoupled 2x2 plane tune and beta function from M = [[cos μ + α sin μ, β sin μ], ...].
    function plane_twiss(M2)
        c = 0.5 * (M2[1, 1] + M2[2, 2])
        mu = acos(clamp(c, -1.0, 1.0))
        if M2[1, 2] < 0
            mu = 2pi - mu
        end
        return mu / (2pi), M2[1, 2] / sin(mu)
    end

    # Ring A: 18 GeV electrons, two FODO cells with HKicker before a Marker aperture.
    # `trunc` is the exact sub-line upstream of the aperture.
    function make_ring_A(; xlimit=nothing, kicker_after_aper::Bool=false)
        qf1 = Quadrupole(Kn1=0.36, L=0.5)
        d1  = Drift(L=1.2)
        qd1 = Quadrupole(Kn1=-0.36, L=0.5)
        d2  = Drift(L=1.2)
        hk  = HKicker(Kn0L=2e-3)
        aper = isnothing(xlimit) ? Marker() :
               Marker(x1_limit=-xlimit, x2_limit=xlimit, y1_limit=-1.0, y2_limit=1.0)
        qf2 = Quadrupole(Kn1=0.36, L=0.5)
        d3  = Drift(L=1.2)
        qd2 = Quadrupole(Kn1=-0.36, L=0.5)
        d4  = Drift(L=1.2)
        if kicker_after_aper
            full = Beamline([qf1, d1, qd1, d2, aper, qf2, d3, qd2, d4, hk];
                            species_ref=Species("electron"), E_ref=18e9)
            trunc = Beamline([qf1, d1, qd1, d2];
                             species_ref=Species("electron"), E_ref=18e9)
        else
            full = Beamline([qf1, d1, qd1, d2, hk, aper, qf2, d3, qd2, d4];
                            species_ref=Species("electron"), E_ref=18e9)
            trunc = Beamline([qf1, d1, qd1, d2, hk];
                             species_ref=Species("electron"), E_ref=18e9)
        end
        return full, trunc
    end

    # Ring B: 3 GeV electrons, eight FODO cells with sector bends, HKicker in cell 1,
    # Marker aperture at entrance of cell 3, and RFCavity in cell 7.
    function make_ring_B(; xlimit=nothing)
        n_cells = 8
        theta = 2pi / (2 * n_cells)
        L_b = 1.5
        g = theta / L_b
        elems = LatElement[]
        idx_aper = 0
        for c in 1:n_cells
            if c == 3
                aper = isnothing(xlimit) ? Marker() :
                       Marker(x1_limit=-xlimit, x2_limit=xlimit, y1_limit=-1.0, y2_limit=1.0)
                push!(elems, aper)
                idx_aper = length(elems)
            end
            push!(elems,
                  Quadrupole(Kn1=0.65, L=0.4), Drift(L=0.3), SBend(L=L_b, g=g, Kn0=g), Drift(L=0.3),
                  Quadrupole(Kn1=-0.65, L=0.4), Drift(L=0.3), SBend(L=L_b, g=g, Kn0=g), Drift(L=0.3))
            if c == 1
                push!(elems, HKicker(Kn0L=1e-3))
            end
            if c == 7
                push!(elems, RFCavity(L=0.5, voltage=2e6, rf_frequency=500e6, phi0=0.0))
            end
        end
        full = Beamline(elems; species_ref=Species("electron"), E_ref=3e9)
        trunc = Beamline(elems[1:idx_aper-1]; species_ref=Species("electron"), E_ref=3e9)
        return full, trunc
    end

    function state_after_one_turn(bl, v0)
        b = Bunch(copy(v0))
        track!(b, bl; notify=false)
        return copy(b.coords.state)
    end

    function main()
        println("SciBmad ", pkgversion(SciBmad),
                ", BeamTracking ", pkgversion(SciBmad.BeamTracking),
                ", BatchSolve ", pkgversion(BS),
                ", Julia ", VERSION)

        # --- Part 1: Coasting FODO ring (Ring A) ---
        bl_free, bl_trunc = make_ring_A()
        u_free, res_free, st_free, _ = fd_newton_co(bl_free, zeros(6); coast=true)
        u_trunc, res_trunc, st_trunc, _ = fd_newton_co(bl_trunc, zeros(6); coast=true)
        @assert res_free < 1e-13 && st_free == STATE_ALIVE
        @assert res_trunc < 1e-13 && st_trunc == STATE_ALIVE

        v_free = [u_free[1] u_free[2] u_free[3] u_free[4] 0.0 0.0]
        v_trunc = [u_trunc[1] u_trunc[2] u_trunc[3] u_trunc[4] 0.0 0.0]
        q1_free, b1_free = plane_twiss(fd_jacobian(bl_free, v_free)[1:2, 1:2])
        q1_trunc, b1_trunc = plane_twiss(fd_jacobian(bl_trunc, v_trunc)[1:2, 1:2])

        b_aper_free = Bunch(copy(v_free)); track!(b_aper_free, bl_trunc; notify=false)
        x_aper_free = b_aper_free.coords.v[1, 1]
        b_aper_trunc = Bunch(copy(v_trunc)); track!(b_aper_trunc, bl_trunc; notify=false)
        x_aper_trunc = b_aper_trunc.coords.v[1, 1]

        @printf("ORACLE Ring A full ring (FD Newton + FD Jacobian):  x0=%+.4f mm, x@aper=%+.4f mm, Q1=%.5f, beta1=%.4f m\n",
                1e3 * u_free[1], 1e3 * x_aper_free, q1_free, b1_free)
        @printf("ORACLE Ring A trunc line (FD Newton + FD Jacobian): x0=%+.4f mm, x@aper=%+.4f mm, Q1=%.5f, beta1=%.4f m\n",
                1e3 * u_trunc[1], 1e3 * x_aper_trunc, q1_trunc, b1_trunc)

        # Control 1: wide ±90 mm aperture (both full orbit and zero guess clear)
        bl_wide, _ = make_ring_A(; xlimit=0.09)
        co_wide = find_closed_orbit(bl_wide)
        st_wide = state_after_one_turn(bl_wide, co_wide.v0)[1]
        tw_wide = twiss(bl_wide)
        ctrl_wide_ok = (co_wide.sol.retcode == BS.RETCODE_SUCCESS && st_wide == STATE_ALIVE &&
                        abs(co_wide.v0[1, 1] - u_free[1]) < 1e-11 &&
                        abs(tw_wide.q1 - q1_free) < 1e-8 && abs(tw_wide.beta1[1] - b1_free) < 1e-6)
        @printf("CONTROL Ring A wide ±90 mm: ret=%d state=%d x0=%+.4f mm Q1=%.5f beta1=%.4f m (matches full oracle: %s)\n",
                co_wide.sol.retcode, st_wide, 1e3 * co_wide.v0[1, 1], tw_wide.q1, tw_wide.beta1[1], ctrl_wide_ok)

        # Defect 1: tight ±40 mm aperture (true orbit -48.72 mm and trunc fixed point -98.08 mm both outside)
        bl_scrap, _ = make_ring_A(; xlimit=0.04)
        wc_scrap = WarnCounter(0)
        co_scrap, tw_scrap = with_logger(wc_scrap) do
            c = find_closed_orbit(bl_scrap)
            t = twiss(bl_scrap)
            c, t
        end
        st_scrap = state_after_one_turn(bl_scrap, co_scrap.v0)[1]
        scrap_hit = (co_scrap.sol.retcode == BS.RETCODE_SUCCESS && st_scrap != STATE_ALIVE &&
                     wc_scrap.count == 0 &&
                     abs(co_scrap.v0[1, 1] - u_trunc[1]) < 1e-11 &&
                     abs(tw_scrap.q1 - q1_trunc) < 1e-8 && abs(tw_scrap.beta1[1] - b1_trunc) < 1e-6)
        @printf("DEFECT  Ring A ±40 mm scraping: ret=%d state=%d warns=%d x0=%+.4f mm Q1=%.5f beta1=%.4f m (expected failure/error; matches trunc oracle: %s)\n",
                co_scrap.sol.retcode, st_scrap, wc_scrap.count,
                1e3 * co_scrap.v0[1, 1], tw_scrap.q1, tw_scrap.beta1[1], scrap_hit)

        # Defect 2: valid ±55 mm aperture (true orbit -48.72 mm clears aperture) with off-center guess x0 = -100 mm
        bl_valid, _ = make_ring_A(; xlimit=0.055)
        co_v0 = find_closed_orbit(bl_valid; v0=zeros(1, 6))
        st_v0 = state_after_one_turn(bl_valid, co_v0.v0)[1]
        tw_v0 = twiss(bl_valid; v0=zeros(1, 6))
        ctrl_valid_zero_ok = (co_v0.sol.retcode == BS.RETCODE_SUCCESS && st_v0 == STATE_ALIVE &&
                              abs(co_v0.v0[1, 1] - u_free[1]) < 1e-11)
        @printf("CONTROL Ring A valid ±55 mm, guess x0=0:      ret=%d state=%d x0=%+.4f mm Q1=%.5f (clears aperture: %s)\n",
                co_v0.sol.retcode, st_v0, 1e3 * co_v0.v0[1, 1], tw_v0.q1, ctrl_valid_zero_ok)

        wc_bad = WarnCounter(0)
        guess_bad = [-0.10 0.0 0.0 0.0 0.0 0.0]
        co_bad, tw_bad = with_logger(wc_bad) do
            c = find_closed_orbit(bl_valid; v0=copy(guess_bad))
            t = twiss(bl_valid; v0=copy(guess_bad))
            c, t
        end
        st_bad = state_after_one_turn(bl_valid, co_bad.v0)[1]
        bad_guess_hit = (co_bad.sol.retcode == BS.RETCODE_SUCCESS && st_bad != STATE_ALIVE &&
                         wc_bad.count == 0 &&
                         abs(co_bad.v0[1, 1] - u_trunc[1]) < 1e-11 &&
                         abs(tw_bad.q1 - q1_trunc) < 1e-8)
        @printf("DEFECT  Ring A valid ±55 mm, guess x0=-100mm: ret=%d state=%d warns=%d x0=%+.4f mm Q1=%.5f (expected x0=%+.4f mm alive; matches trunc oracle: %s)\n",
                co_bad.sol.retcode, st_bad, wc_bad.count,
                1e3 * co_bad.v0[1, 1], tw_bad.q1, 1e3 * u_free[1], bad_guess_hit)

        # Defect 3: batched delta-dependent closed orbits on ±20 mm Ring A
        bl_batch, _ = make_ring_A(; xlimit=0.02)
        deltas = [0.0, 1e-3, 2e-3]
        v_batch = zeros(3, 6); v_batch[:, 6] .= deltas
        wc_batch = WarnCounter(0)
        co_batch = with_logger(wc_batch) do
            find_closed_orbit(bl_batch; v0=copy(v_batch))
        end
        st_batch = state_after_one_turn(bl_batch, co_batch.v0)
        x_trunc_lanes = [fd_newton_co(bl_trunc, [0.0, 0.0, 0.0, 0.0, 0.0, d]; coast=true)[1][1] for d in deltas]
        x_free_lanes  = [fd_newton_co(bl_free,  [0.0, 0.0, 0.0, 0.0, 0.0, d]; coast=true)[1][1] for d in deltas]
        batch_hit = (all(==(BS.RETCODE_SUCCESS), co_batch.sol.retcode) &&
                     all(!=(STATE_ALIVE), st_batch) &&
                     wc_batch.count == 0 &&
                     maximum(abs.(co_batch.v0[:, 1] .- x_trunc_lanes)) < 1e-11)
        @printf("DEFECT  Ring A batched ±20 mm (δ=[0,1e-3,2e-3]): retcodes=%s states=%s warns=%d x0=%s mm (trunc oracle=%s mm, full oracle=%s mm)\n",
                string(Int.(vec(co_batch.sol.retcode))), string(Int.(st_batch)), wc_batch.count,
                string(round.(1e3 .* co_batch.v0[:, 1]; digits=3)),
                string(round.(1e3 .* x_trunc_lanes; digits=3)),
                string(round.(1e3 .* x_free_lanes; digits=3)))

        # Defect 4: dynamic_aperture bypasses its closed-orbit error guard on scraping Ring A
        da_scrap = dynamic_aperture(bl_scrap; n_r=2, n_theta=3, deltas=[0.0, 1e-3],
                                    max_sig_x=10.0, max_sig_y=10.0, emit_1=1e-9, emit_2=1e-9,
                                    n_turns=2, verbose=false)
        da_hit = all(da_scrap.orbit_lost) && all(==(0.0), da_scrap.area)
        println("DEFECT  Ring A dynamic_aperture ±40 mm: bypassed closed-orbit error guard, orbit_lost=",
                da_scrap.orbit_lost, " area=", da_scrap.area)

        # Control 2: necessary condition — kicker placed AFTER aperture so truncated fixed point x=0
        # lies INSIDE ±40 mm while full closed orbit lies OUTSIDE ±40 mm -> loud failure.
        bl_loud, _ = make_ring_A(; xlimit=0.04, kicker_after_aper=true)
        co_loud = find_closed_orbit(bl_loud; warn=false)
        wc_loud = WarnCounter(0)
        tw_loud_threw = false
        with_logger(wc_loud) do
            try
                twiss(bl_loud)
            catch
                tw_loud_threw = true
            end
        end
        ctrl_loud_ok = (co_loud.sol.retcode != BS.RETCODE_SUCCESS && tw_loud_threw)
        @printf("CONTROL Ring A trunc fixed point x=0 inside ±40 mm: ret=%d (failure) warns=%d twiss_throws=%s (expected loud failure: %s)\n",
                co_loud.sol.retcode, wc_loud.count, tw_loud_threw, ctrl_loud_ok)

        # --- Part 2: 6D RF ring (Ring B) silently reclassified as coasting ---
        blB_free, blB_trunc = make_ring_B()
        uB_free, resB_free, stB_free, _ = fd_newton_co(blB_free, zeros(6); coast=false)
        uB_trunc, resB_trunc, stB_trunc, _ = fd_newton_co(blB_trunc, zeros(6); coast=true)
        @assert resB_free < 1e-12 && stB_free == STATE_ALIVE
        @assert resB_trunc < 1e-12 && stB_trunc == STATE_ALIVE
        coB_free = find_closed_orbit(blB_free)
        twB_free = twiss(blB_free)
        twB_trunc = twiss(blB_trunc)
        ctrl_rf_ok = (coB_free.sol.retcode == BS.RETCODE_SUCCESS && !coB_free.coasting_beam &&
                      abs(coB_free.v0[1, 1] - uB_free[1]) < 1e-11)
        @printf("CONTROL Ring B 6D RF no aperture:   ret=%d coast=%-5s state=1 x0=%+.4f mm Q1=%.5f Q2=%.5f Q3=%+.5f beta1=%.4f m\n",
                coB_free.sol.retcode, coB_free.coasting_beam, 1e3 * coB_free.v0[1, 1],
                twB_free.q1, twB_free.q2, twB_free.q3, twB_free.beta1[1])
        @printf("ORACLE  Ring B 2-cell trunc line:   coast=true  x0=%+.4f mm Q1=%.5f Q2=%.5f beta1=%.4f m\n",
                1e3 * uB_trunc[1], twB_trunc.q1, twB_trunc.q2, twB_trunc.beta1[1])

        blB_scrap, _ = make_ring_B(; xlimit=0.001)
        wc_rf = WarnCounter(0)
        coB_scrap, twB_scrap = with_logger(wc_rf) do
            c = find_closed_orbit(blB_scrap)
            t = twiss(blB_scrap)
            c, t
        end
        stB_scrap = state_after_one_turn(blB_scrap, coB_scrap.v0)[1]
        rf_hit = (coB_scrap.sol.retcode == BS.RETCODE_SUCCESS && coB_scrap.coasting_beam &&
                  stB_scrap != STATE_ALIVE && wc_rf.count == 0 &&
                  abs(coB_scrap.v0[1, 1] - uB_trunc[1]) < 1e-11 &&
                  abs(twB_scrap.q1 - twB_trunc.q1) < 1e-8 &&
                  abs(twB_scrap.beta1[1] - twB_trunc.beta1[1]) < 1e-6)
        @printf("DEFECT  Ring B 6D RF ±1.00 mm aper: ret=%d coast=%-5s state=%d warns=%d x0=%+.4f mm Q1=%.5f Q2=%.5f beta1=%.4f m (reclassified as coasting, matches trunc oracle: %s)\n",
                coB_scrap.sol.retcode, coB_scrap.coasting_beam, stB_scrap, wc_rf.count,
                1e3 * coB_scrap.v0[1, 1], twB_scrap.q1, twB_scrap.q2, twB_scrap.beta1[1], rf_hit)

        all_controls = ctrl_wide_ok && ctrl_valid_zero_ok && ctrl_loud_ok && ctrl_rf_ok
        all_defects = scrap_hit && bad_guess_hit && batch_hit && da_hit && rf_hit
        println(all_controls && all_defects ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SciBmad 0.9.4 (`10ee7ebb700e970bcab0971dcc884f95d131e383`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SciBmad 0.9.4 (`10ee7ebb700e970bcab0971dcc884f95d131e383`) |

