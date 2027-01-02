---
title: "COL-17: Bend radiation omits the field wedges at inclined faces"
hide:
  - toc
---

# COL-17 — Bend radiation omits the field wedges at inclined faces

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`ext/BeamTrackingBeamlinesExt/fringe_bl.jl:62–88`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/fringe_bl.jl#L62-L88)<br>[`src/kernels/fringe.jl:20–36,61–67`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/fringe.jl#L20-L67)<br>[`src/kernels/fringe.jl:372–476`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/fringe.jl#L372-L476)<br>[`448–451`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/fringe.jl#L448-L451)<br>[`src/kernels/bend_kick.jl:48–51,65–67`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L48-L67)<br>[`src/kernels/integrators.jl:20–22,33–35,40–42`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/integrators.jl#L20-L42)<br>[`src/kernels/radiation.jl:147–170`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/radiation.jl#L147-L170)<br>[`src/kernels/radiation.jl:263–294`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/radiation.jl#L263-L294)<br>[`ext/BeamTrackingBeamlinesExt/bendkick_bl.jl:72–83`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L72-L83)<br>[`Beamlines.jl/src/bend.jl:1–17`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/bend.jl#L1-L17)<br>[`28–36`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/bend.jl#L28-L36)<br>[`SciBmad.jl/docs/src/track.md:32–44`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/track.md#L32-L44)<br>[`bmad/doc/synchrotron-radiation.tex:340–351`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/bmad/doc/synchrotron-radiation.tex#L340-L351) |

With radiation enabled in a dipole with inclined hard-edge faces, tracking applies energy loss and quantum excitation only in the curved sector body and omits the field wedges between each physical face and the sector's end plane. In a 1.500 m, π/32 rad rectangular bend for 3.000 GeV/c electrons, rays displaced horizontally by ±10.00 mm lose momenta differing by the equivalent of 9.600 eV. Their field-filled trajectories are translations of each other along the parallel faces, and both independent physical-face integration and describing the same rectangular magnet in a straight frame (`g_ref = 0` between rigid frame changes) give equal losses (0.0000 eV difference). Along the nonradiating orbit, the excitation variance corresponds to field paths of 1.500 m ± 0.9825 mm instead of 1.500 m, and public stochastic tracking gives an off-axis variance ratio of 1.0145 ± 0.0014 instead of 1.000. Refining the integration, raising its order or subdividing the body preserves the discrepancy; perpendicular faces are unaffected.

Run `python COL-17.py` with [_scibmad.py](../helpers/_scibmad.py) in the same directory.

??? example "Reproducer: COL-17.py"

    [Download COL-17.py](COL-17.py)

    ```python
    """COL-17: Bend radiation omits the field wedges at inclined faces

    With radiation enabled in a dipole with inclined hard-edge faces, tracking applies energy loss and quantum excitation only in the curved sector body and omits the field wedges between each physical face and the sector's end plane. In a 1.500 m, π/32 rad rectangular bend for 3.000 GeV/c electrons, rays displaced horizontally by ±10.00 mm lose momenta differing by the equivalent of 9.600 eV. Their field-filled trajectories are translations of each other along the parallel faces, and both independent physical-face integration and describing the same rectangular magnet in a straight frame (`g_ref = 0` between rigid frame changes) give equal losses (0.0000 eV difference). Along the nonradiating orbit, the excitation variance corresponds to field paths of 1.500 m ± 0.9825 mm instead of 1.500 m, and public stochastic tracking gives an off-axis variance ratio of 1.0145 ± 0.0014 instead of 1.000. Refining the integration, raising its order or subdividing the body preserves the discrepancy; perpendicular faces are unaffected.

    Setup: `SCIBMAD_JULIA` set to a Julia launcher whose environment provides BeamTracking, Beamlines, AtomicAndPhysicalConstants and StaticArrays; the Python script runs its embedded Julia program through it.

    The script tracks fixed rays through a rectangular bend and a perpendicular-face control and compares the native mean-loss and excitation-variance path lengths, evaluated along the nonradiating orbit using the current `fringe!` and `order_two_integrator!` kernels, with independent Cartesian circle/face intersections. It checks direct `fringe!` energy preservation, public mean-loss translation symmetry across face geometries, integrators and marker-separated partitions, an in-package straight-frame vs curved-frame comparison of the identical rectangular magnet (matching orbit and spin to machine precision while contradicting the radiation loss), and public stochastic excitation variance at ±0.1 m.
    """

    from _scibmad import run_julia

    _PROGRAM = r'''
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, StaticArrays
    using LinearAlgebra, Random, Statistics, Printf

    const BT = BeamTracking
    const SP = Species("electron")
    const PC = 3e9
    const MC = massof(SP)
    const R = -PC / C_LIGHT
    const MU = MC / PC
    const E0 = hypot(PC, MC)
    const BETA0 = PC / E0
    const L = 1.5
    const TH = pi / 32
    const G = TH / L
    const A = 2 / (3 * 4pi * BT.EPS_0) * E0^3 / MC^4 * G^2
    const D = 55 / (24sqrt(3) * 4pi * BT.EPS_0) * BT.H_BAR * C_LIGHT * E0^5 / MC^7 * abs(G)^3
    const BAD = Ref(false)

    function check(label, got, want, tol, derivation; control = false)
        err = maximum(abs, got .- want)
        ok = isfinite(err) && err <= tol
        println(label, " observed=", got, " expected=", want, " max_error=", err,
                " atol=", tol, " derivation=", derivation)
        flush(stdout)
        control && !ok && error("control failed: $label")
        BAD[] |= !ok
    end

    coords(v) = Bunch(reshape(copy(v), 1, 6); species = SP, p_over_q_ref = R).coords

    function call_fringe!(c, e, sgn)
        BT.fringe!(1, c, nothing, MU, BETA0, e, (sin(e), cos(e)), nothing, G, nothing,
                   SA[1], SA[G], SA[0.0], false, 2, Val(sgn))
    end

    # Independent Cartesian geometry. At entrance the physical plane is Z = X * tan(e1).
    # Exit plane: n dot (r - r_ref) = 0, n = e_s + tan(e2) * e_x. Uniform vertical B gives
    # alpha(ell) = alpha0 - G * ell / P and a circle of radius P / G. Vacuum extrapolations
    # connect the input/output observation planes to the physical magnet faces.
    function oracle(v, e1, e2 = e1)
        P = 1 + v[6]
        @assert v[3] == 0 && v[4] == 0
        ps = sqrt(P^2 - v[2]^2)
        ux = v[2] / P
        uz = ps / P
        ellin = v[1] * tan(e1) / (uz - ux * tan(e1))
        xi = v[1] + ux * ellin
        zi = uz * ellin
        alpha = atan(v[2], ps)
        rho = P / G
        rx = (cos(TH) - 1) / G
        rz = sin(TH) / G
        nx = -sin(TH) + tan(e2) * cos(TH)
        nz = cos(TH) + tan(e2) * sin(TH)
        ray(ell) = (xi + rho * (cos(alpha - G * ell / P) - cos(alpha)),
                    zi + rho * (sin(alpha) - sin(alpha - G * ell / P)))
        ell = L
        for _ in 1:16
            x, z = ray(ell)
            a = alpha - G * ell / P
            ell -= (nx * (x - rx) + nz * (z - rz)) / (nx * sin(a) + nz * cos(a))
        end
        x, z = ray(ell)
        a = alpha - G * ell / P
        xe = cos(TH) * (x - rx) + sin(TH) * (z - rz)
        se = -sin(TH) * (x - rx) + cos(TH) * (z - rz)
        outangle = a + TH
        ellout = -se / cos(outangle)
        beta = P / hypot(P, MU)
        out = [xe + sin(outangle) * ellout, P * sin(outangle), 0.0, 0.0,
               v[5] + L * beta / BETA0 - ellin - ell - ellout, v[6]]
        return ell, out
    end

    # Probe the native deterministic coefficient on exact nonradiating body orbits.
    function frozen_mean(v, e, n)
        c0 = coords(v)
        call_fringe!(c0, e, 1)
        start = vec(copy(c0.v))
        ds = L / n
        weight = 0.0
        for j in 0:n
            c = coords(start)
            if j > 0
                s = j * ds
                bc = BT.exact_bend_constants(G * s, G, s)
                BT.exact_bend!(1, c, G * s, G, G, MU, BETA0, nothing, s, bc)
            end
            P = 1 + c.v[6]
            probe = vec(copy(c.v))
            probe[2] /= P
            probe[4] /= P
            probe[6] = 0.0
            h = (j == 0 || j == n) ? ds / 2 : ds
            r = coords(probe)
            BT.deterministic_radiation_multipole!(1, r, -1.0, MC, E0, G, SA[1], SA[G], SA[0.0], h)
            # Solve P_out = 1 / (1 + A * dl) for the length using its small stored delta.
            weight += -r.v[6] / (1 + r.v[6]) / A
        end
        return weight
    end

    # Record the actual Gaussian variance parameters, with no random trajectory kicks.
    # This measures frozen diffusion coefficients, not a full propagated covariance.
    mutable struct VarianceRecorder
        variance::Float64
        calls::Int
    end
    function BT.gaussian_random(rec::VarianceRecorder, sigma1, sigma2)
        rec.variance += sigma1^2
        rec.calls += 1
        return zero(sigma1), zero(sigma2)
    end

    function frozen_variance(v, e, n)
        rec = VarianceRecorder(0.0, 0)
        c = coords(v)
        params = (nothing, MU, BETA0, nothing, G, nothing, nothing, G, SA[1], SA[G], SA[0.0], nothing)
        photon = (rec, -1.0, MC, E0, G, nothing, nothing, SA[1], SA[G], SA[0.0])
        call_fringe!(c, e, 1)
        BT.order_two_integrator!(1, c, BT.bkb_multipole!, params, photon, L / n, n, Val(true), L)
        call_fringe!(c, e, -1)
        @assert rec.calls == n + 1 && c.v[6] == 0.0
        return rec.variance / D
    end

    function make_line(n, e1, e2 = e1; pieces = 1, rad = false, fluct = false,
                       tm = BendKick(order = 2), extra...)
        @assert n % pieces == 0
        eles = Any[]
        for i in 1:pieces
            fr = pieces == 1 ? Fringe.BothEnds :
                 i == 1 ? Fringe.EntranceEnd :
                 i == pieces ? Fringe.ExitEnd : Fringe.NoEnd
            push!(eles, SBend(; L = L / pieces, g_ref = G, Kn0 = G, e1 = e1, e2 = e2,
                              tracking_method = tm, n_steps = n ÷ pieces, fringe_at = fr,
                              rad_damping = rad, rad_fluctuations = fluct, extra...))
            i < pieces && push!(eles, Marker())
        end
        return Beamline(eles; species_ref = SP, pc_ref = PC)
    end

    function trk_vec(bl, v; simd = false)
        b = Bunch(reshape(copy(v), 1, 6); species = SP, p_over_q_ref = R)
        BT.track!(b, bl; use_explicit_SIMD = simd, notify = false)
        @assert all(==(BT.STATE_ALIVE), b.coords.state) && all(isfinite, b.coords.v)
        return vec(b.coords.v)
    end

    function trk_mat(ele, v, sp, pc; spin = false, simd = false)
        rig = pc / (chargeof(sp) * C_LIGHT)
        b = Bunch(v = copy(v), spin = spin, species = sp, p_over_q_ref = rig)
        BT.track!(b, Beamline([ele]; species_ref = sp, p_over_q_ref = rig);
                  use_explicit_SIMD = simd, notify = false)
        @assert all(==(BT.STATE_ALIVE), b.coords.state) && all(isfinite, b.coords.v)
        return copy(b.coords.v), spin ? copy(b.coords.q) : nothing
    end

    # Exact rigid rotation about y by angle th between z = 0 observation planes (same origin).
    Ry(t) = [cos(t) 0.0 sin(t); 0.0 1.0 0.0; -sin(t) 0.0 cos(t)]
    qmul(p, q) = [p[1] * q[1] - p[2] * q[2] - p[3] * q[3] - p[4] * q[4],
                  p[1] * q[2] + p[2] * q[1] + p[3] * q[4] - p[4] * q[3],
                  p[1] * q[3] - p[2] * q[4] + p[3] * q[1] + p[4] * q[2],
                  p[1] * q[4] + p[2] * q[3] - p[3] * q[2] + p[4] * q[1]]

    function rigid_turn(v, q, th)
        o = copy(v)
        p2 = isnothing(q) ? nothing : copy(q)
        Q = Ry(th)
        for i in axes(v, 1)
            P = 1 + v[i, 6]
            p = Q' * [v[i, 2], v[i, 4], sqrt(P^2 - v[i, 2]^2 - v[i, 4]^2)]
            r = Q' * [v[i, 1], v[i, 3], 0.0]
            ell = -r[3] / p[3]
            r += ell * p
            o[i, 1:5] = [r[1], p[1], r[2], p[2], v[i, 5] - P * ell]
            if !isnothing(p2)
                p2[i, :] = qmul([cos(th / 2), 0.0, -sin(th / 2), 0.0], q[i, :])
            end
        end
        return o, p2
    end

    # Identical rectangular magnet: (A) curved frame with e1 = e2 = th/2, (B) straight chord frame
    # (g_ref = 0, no faces) between rigid frame rotations by -th/2 about y.
    function curved_vs_straight(v, sp, pc; th, L_arc, K, spin = false, kw...)
        g = th / L_arc
        Lc = 2 * sin(th / 2) / g
        hf = HardEdge(cylindrical_dipole = false)
        q0 = spin ? repeat([1.0 0.0 0.0 0.0], size(v, 1), 1) : nothing

        a, qa = trk_mat(SBend(; L = L_arc, g_ref = g, Kn0 = K, e1 = th / 2, e2 = th / 2, kw...),
                        v, sp, pc; spin = spin)
        w, _ = rigid_turn(v, q0, -th / 2)
        b, qb = trk_mat(LatElement(; L = Lc, Kn0 = K, fringe_in = hf, fringe_out = hf, kw...),
                        w, sp, pc; spin = spin)
        if spin
            qb = reduce(vcat, [qmul(qb[i, :], [cos(th / 4), 0.0, sin(th / 4), 0.0])' for i in axes(v, 1)])
        end
        b, qb = rigid_turn(b, qb, -th / 2)
        mu = massof(sp) / pc
        for i in axes(v, 1)
            u = 1 + b[i, 6]
            b[i, 5] += (L_arc - Lc) * u / sqrt(u^2 + mu^2) * sqrt(1 + mu^2)
        end
        return a, qa, b, qb
    end

    function main()
        BLAS.set_num_threads(1)
        @assert Threads.nthreads() == 1 && BLAS.get_num_threads() == 1
        println("ENV Julia=", VERSION, " BeamTracking=", pkgversion(BT),
                " Beamlines=", pkgversion(Beamlines), " numerical_threads=1")
        println("COEFFICIENTS A=", A, " D=", D, " derivation=unit_charge_ultrarelativistic_uniform_field")

        # Part 1: frozen mean-loss and excitation-variance path lengths vs independent Cartesian oracle.
        rectangular_lengths = Float64[]
        for (label, e) in (("perpendicular", 0.0), ("rectangular", TH / 2))
            geometry_error = 0.0
            for x in (-0.01, 0.0, 0.01)
                v = [x, 0.0, 0.0, 0.0, 0.0, 0.0]
                ell, out = oracle(v, e)
                geometry_error = max(geometry_error, maximum(abs, trk_vec(make_line(1, e), v) - out))
                means = [frozen_mean(v, e, n) for n in (64, 128, 256)]
                variances = [frozen_variance(v, e, n) for n in (64, 128, 256)]
                mean_val = (4 * means[3] - means[2]) / 3
                var_val = (4 * variances[3] - variances[2]) / 3
                refinement = abs(var_val - (4 * variances[2] - variances[1]) / 3)
                @assert refinement < 5e-13
                control = (e == 0.0 || x == 0.0)
                check("MEAN $label x=$x", mean_val, ell, 5e-13,
                      "Cartesian circle between physical faces; Richardson body coefficient"; control = control)
                check("DIFFUSION $label x=$x", var_val, ell, 5e-13,
                      "sum native sigma^2/D; Richardson physical-field-length comparison"; control = control)
                e != 0.0 && push!(rectangular_lengths, mean_val)
            end
            @assert geometry_error < 8e-15
            println("GEOMETRY_CONTROL ", label, " max_coordinate_error=", geometry_error,
                    " expected=0 atol=8e-15 derivation=Cartesian_circle_and_face_intersections")
        end
        slope = (rectangular_lengths[3] - rectangular_lengths[1]) / (0.02 * L)
        check("RECTANGULAR_X_SLOPE_per_m", slope, 0.0, 3e-10,
              "parallel physical faces give translation-invariant field length")

        # Part 2: direct fringe! leaves delta unchanged across the entrance wedge.
        for e in (TH / 2, 0.2)
            c = coords([0.01, 0.0, 0.0, 0.0, 0.0, 0.0])
            call_fringe!(c, e, 1)
            @printf("FRINGE_KERNEL e=%.4f delta_after=%.3e missing_path_m=%.6e expected_loss=%.3e\n",
                    e, c.v[1, 6], 0.01 * tan(e), A * 0.01 * tan(e))
            BAD[] |= (c.v[1, 6] == 0.0)
        end

        # Part 3: public mean-loss checks across face angles, methods and partitions.
        rays = [[x, 0.0, 0.0, 0.0, 0.0, 0.0] for x in (-0.01, 0.01)]
        for (fname, e1, e2) in (("rectangular", TH / 2, TH / 2), ("perpendicular", 0.0, 0.0),
                                ("entrance_only", TH / 2, 0.0), ("exit_only", 0.0, TH / 2),
                                ("asymmetric", 0.2, -0.1))
            ell_m, _ = oracle(rays[1], e1, e2)
            ell_p, _ = oracle(rays[2], e1, e2)
            want_eV = A * PC * (ell_p - ell_m)
            diffs = [(-trk_vec(make_line(n, e1, e2; rad = true), rays[2])[6] +
                       trk_vec(make_line(n, e1, e2; rad = true), rays[1])[6]) * PC for n in (128, 256, 512)]
            @printf("PUBLIC_FACES %-14s n=128/256/512_eV=(%.4f, %.4f, %.4f) expected_eV=%.4f\n",
                    fname, diffs..., want_eV)
            if fname == "perpendicular"
                @assert abs(diffs[3] - want_eV) < 1e-3
            else
                BAD[] |= abs(diffs[3] - want_eV) > 1.0
            end
        end
        for n in (128, 256, 512)
            losses = [-trk_vec(make_line(n, TH / 2; rad = true), v)[6] for v in rays]
            diff_eV = (losses[2] - losses[1]) * PC
            println("PUBLIC n=", n, " loss_minus=", losses[1], " loss_plus=", losses[2],
                    " difference_eV=", diff_eV, " expected_difference_eV=0 derivation=translation_symmetry_of_parallel_faces")
            BAD[] |= abs(diff_eV) > 1e-6
            if n == 512
                for pieces in (2, 4)
                    residual = maximum(maximum(abs, trk_vec(make_line(n, TH / 2; pieces = pieces, rad = true), v) -
                                                    trk_vec(make_line(n, TH / 2; rad = true), v)) for v in rays)
                    @assert residual < 5e-15
                    println("PARTITION_CONTROL pieces=", pieces, " max_coordinate_difference=", residual,
                            " expected=0 atol=5e-15 derivation=same_body_steps_and_only_outer_physical_faces")
                end
            end
        end
        for (mname, kw) in (("Exact_256", (; tm = Exact(), n = 256)),
                            ("BendKick_order4", (; tm = BendKick(order = 4), n = 64)),
                            ("BendKick_order10", (; tm = BendKick(order = 10), n = 16)),
                            ("HardEdge_default", (; n = 128, fringe_in = HardEdge(), fringe_out = HardEdge())),
                            ("max_bmultipole_m1", (; n = 128, fringe_in = HardEdge(max_bmultipole = -1),
                                                     fringe_out = HardEdge(max_bmultipole = -1))))
            bl = make_line(kw.n, TH / 2; rad = true, tm = get(kw, :tm, BendKick(order = 2)),
                           (k => v for (k, v) in pairs(kw) if k ∉ (:tm, :n))...)
            diff_eV = (-trk_vec(bl, rays[2])[6] + trk_vec(bl, rays[1])[6]) * PC
            @printf("PUBLIC_METHOD %-18s difference_eV=%.4f expected_eV=0\n", mname, diff_eV)
            BAD[] |= abs(diff_eV) > 1e-6
        end

        # Part 4: in-package contradiction — identical rectangular magnet in curved vs straight frame.
        pr = Species("proton")
        v_pr = [0.013 0.021 -0.009 -0.017 0.025 0.08;
               -0.020 -0.010 0.015  0.020 0.000 -0.10;
                0.000  0.000 0.010  0.000 0.000  0.00;
                0.030  0.000 0.000  0.005 0.010  0.20]
        max_orb_err = 0.0
        max_spin_err = 0.0
        for tm in (BendKick(), Exact()), (th_c, L_c, K_c) in ((0.3, 1.2, 0.25), (0.3, 1.2, 0.19), (-0.5, 0.9, -0.5))
            a, qa, b, qb = curved_vs_straight(v_pr, pr, 2 * massof(pr);
                                              th = th_c, L_arc = L_c, K = K_c, spin = true, tracking_method = tm)
            max_orb_err = max(max_orb_err, maximum(abs, a - b))
            max_spin_err = max(max_spin_err, maximum(min(norm(qa[i, :] - qb[i, :]), norm(qa[i, :] + qb[i, :])) for i in 1:4))
        end
        v_el = [-0.01 0.0 0.0 0.0 0.0 0.0; 0.01 0.0 0.0 0.0 0.0 0.0]
        a0, qa0, b0, qb0 = curved_vs_straight(v_el, SP, PC; th = TH, L_arc = L, K = G, spin = true,
                                              tracking_method = BendKick(order = 2), n_steps = 1, rad_damping = false)
        el_orb_err = maximum(abs, a0 - b0)
        el_spin_err = maximum(min(norm(qa0[i, :] - qb0[i, :]), norm(qa0[i, :] + qb0[i, :])) for i in 1:2)
        @printf("STRAIGHT_FRAME_NORAD proton_max_orbit_err=%.2e proton_max_spin_err=%.2e electron_orbit_err=%.2e electron_spin_err=%.2e\n",
                max_orb_err, max_spin_err, el_orb_err, el_spin_err)
        @assert max_orb_err < 1e-15 && max_spin_err < 1e-15 && el_orb_err < 1e-15 && el_spin_err < 1e-15
        for (mname, tm) in (("BendKick_order2", BendKick(order = 2)), ("Exact", Exact()))
            a, _, b, _ = curved_vs_straight(v_el, SP, PC; th = TH, L_arc = L, K = G, spin = false,
                                            tracking_method = tm, n_steps = 256, rad_damping = true)
            curved_eV = (a[1, 6] - a[2, 6]) * PC
            straight_eV = (b[1, 6] - b[2, 6]) * PC
            @assert abs(straight_eV) < 1e-9
            @printf("STRAIGHT_FRAME_RAD %-16s curved_diff_eV=%.4f straight_diff_eV=%.4f curved_loss_m=%.6e straight_loss_m=%.6e\n",
                    mname, curved_eV, straight_eV, -a[1, 6], -b[1, 6])
            BAD[] |= abs(curved_eV - straight_eV) > 1e-6
        end

        # Part 5: public stochastic excitation variance ratio at x = ±0.1 m (2e6 particles, 8 steps).
        Random.seed!(20270102)
        N_MC = 2_000_000
        se = 2 / sqrt(N_MC)
        for (fname, e) in (("perpendicular", 0.0), ("rectangular", TH / 2))
            bl = make_line(8, e; rad = false, fluct = true)
            vars = Float64[]
            for x in (-0.1, 0.1)
                vm = zeros(N_MC, 6)
                vm[:, 1] .= x
                b = Bunch(vm; species = SP, p_over_q_ref = R)
                BT.track!(b, bl; notify = false)
                @assert all(==(BT.STATE_ALIVE), b.coords.state)
                push!(vars, var(b.coords.v[:, 6]))
            end
            ratio = vars[2] / vars[1]
            phys = oracle([0.1, 0.0, 0.0, 0.0, 0.0, 0.0], e)[1] / oracle([-0.1, 0.0, 0.0, 0.0, 0.0, 0.0], e)[1]
            body = fname == "rectangular" ?
                frozen_variance([0.1, 0.0, 0.0, 0.0, 0.0, 0.0], e, 256) / frozen_variance([-0.1, 0.0, 0.0, 0.0, 0.0, 0.0], e, 256) :
                phys
            @printf("PUBLIC_FLUCT %-14s var_plus_over_minus=%.5f se=%.5f physical=%.5f body_only=%.5f\n",
                    fname, ratio, se, phys, body)
            if fname == "perpendicular"
                @assert abs(ratio - phys) < 5 * se
            else
                BAD[] |= abs(ratio - phys) > 5 * se
            end
        end

        println(BAD[] ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()
    '''


    if __name__ == "__main__":
        run_julia(_PROGRAM)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | BeamTracking main (`d8e45fdc25db`), source (SciBmad 5f0fb83ac889, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, one thread |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | BeamTracking main (`d8e45fdc25db`), source (SciBmad 5f0fb83ac889, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, one thread |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | BeamTracking main (`d8e45fdc25db`), source (SciBmad 5f0fb83ac889, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, one thread |

