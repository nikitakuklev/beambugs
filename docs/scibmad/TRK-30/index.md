---
title: "TRK-30: RK4 applies no orbital solenoid hard edge"
hide:
  - toc
---

# TRK-30 — `RK4` applies no orbital solenoid hard edge

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [src/kernels/runge_kutta.jl:32](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/runge_kutta.jl#L32)<br>[:86–87](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/runge_kutta.jl#L86-L87)<br>[ext/BeamTrackingBeamlinesExt/rk4_bl.jl:34](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L34)<br>[ext/BeamTrackingBeamlinesExt/rk4_bl.jl:4](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L4)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:429–431](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L429-L431)<br>[ext/BeamTrackingBeamlinesExt/fringe_bl.jl:12–29](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/fringe_bl.jl#L12-L29)<br>[src/kernels/fringe.jl:19–68](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/fringe.jl#L19-L68)<br>[:38–40](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/fringe.jl#L38-L40)<br>[:57–59](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/fringe.jl#L57-L59)<br>[:220–265](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/fringe.jl#L220-L265)<br>[src/element_kinds.jl:11–26](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element_kinds.jl#L11-L26)<br>[src/universal.jl:35–44](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/universal.jl#L35-L44)<br>[docs/src/tracking-methods.md:171–174](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/tracking-methods.md#L171-L174)<br>[:204–219](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/tracking-methods.md#L204-L219) |

Tracking a `Solenoid` with `RK4` and `HardEdge` fringes applies no orbital edge kick, matching the body-only mechanical helix regardless of step count or `fringe_at`. `RK4` integrates mechanical momenta in a bare axial field, while the shared fringe kernel assumes canonical momenta and uses the solenoid strength `Ksol` only for spin, which `RK4` rejects. Under the `HardEdge` contract and the zero-fringe-length limit of Maxwell's equations, the ends must give linear focusing R₂₁ = ∂pₓ/∂x = −(Ksol/4) sin(Ksol L) for normalized horizontal momentum pₓ, position x, and length L. For a 3.000 GeV/c electron in a 0.6000 m solenoid (`Ksol = 0.9000 m⁻¹`), `RK4` yields R₂₁ = 0 instead of −0.1157 m⁻¹ (transfer-matrix error 0.5598) and leaves a parallel ray undeflected; `SolenoidKick`, `Exact`, and `RK4` on quadrupoles are unaffected.

Run `julia TRK-30.jl`.

??? example "Reproducer: TRK-30.jl"

    [Download TRK-30.jl](TRK-30.jl)

    ```julia
    # TRK-30: `RK4` applies no orbital solenoid hard edge
    #
    # Tracking a `Solenoid` with `RK4` and `HardEdge` fringes applies no orbital edge kick, matching the
    # body-only mechanical helix regardless of step count or `fringe_at`. `RK4` integrates mechanical
    # momenta in a bare axial field, while the shared fringe kernel assumes canonical momenta and uses
    # the solenoid strength `Ksol` only for spin, which `RK4` rejects. Under the `HardEdge` contract and
    # the zero-fringe-length limit of Maxwell's equations, the ends must give linear focusing
    # R₂₁ = ∂pₓ/∂x = −(Ksol/4) sin(Ksol L) for normalized horizontal momentum pₓ, position x, and length
    # L. For a 3.000 GeV/c electron in a 0.6000 m solenoid (`Ksol = 0.9000 m⁻¹`), `RK4` yields R₂₁ = 0
    # instead of −0.1157 m⁻¹ (transfer-matrix error 0.5598) and leaves a parallel ray undeflected;
    # `SolenoidKick`, `Exact`, and `RK4` on quadrupoles are unaffected.
    #
    # The script tracks a 3.000 GeV/c electron through a 0.6000 m solenoid (Ksol = 0.9000 m⁻¹) under
    # RK4 with default HardEdge fringes, explicit HardEdge(max_bmultipole = -1), and Fringe.NoEnd,
    # across 10, 100 and 1000 steps. It extracts the 4×4 transverse transfer matrix and compares
    # against the analytic hard-edge solenoid matrix, the analytic body-only mechanical helix matrix,
    # a smooth tanh-fringe mechanical Lorentz RK4 integration at shrinking fringe widths (20, 5 and
    # 1.25 mm), SolenoidKick and Exact controls, and RK4 with the entrance and exit radial kicks
    # applied explicitly; a quadrupole tracked by RK4 serves as a fringe-dispatch control.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const sp = Species("electron")
    const pc_ref = 3.0e9         # reference momentum times c [eV]
    const mc2 = massof(sp)       # [eV]
    const L = 0.6                # solenoid length [m]
    const Ks = 0.9               # normalized solenoid strength Bz / Bρ0 [m^-1]
    const v_ray = [2.0e-3, 3.0e-4, -1.5e-3, -2.0e-4, 0.0, 1.5e-3]

    # Analytic linear 4x4 transverse transfer matrix of a hard-edge solenoid (canonical outside = mechanical).
    # With Larmor wavenumber k = K/2 and rotation angle phi = k L = K L / 2:
    #   R11 = R22 = R33 = R44 = cos^2(phi) = (1 + cos(K L))/2,
    #   R12 = R34 = sin(phi) cos(phi) / k = sin(K L) / K,
    #   R13 = R24 = -R31 = -R42 = sin(phi) cos(phi) = sin(K L) / 2,
    #   R14 = -R32 = sin^2(phi) / k = (1 - cos(K L)) / K,
    #   R21 = R43 = -k sin(phi) cos(phi) = -(K/4) sin(K L),
    #   R23 = -R41 = -k sin^2(phi) = -(K/4) (1 - cos(K L)).
    function analytic_hard_edge_matrix(K, len)
        th = K * len
        c, s = cos(th), sin(th)
        c2 = (1.0 + c) / 2.0
        cs = s / 2.0
        omc = 1.0 - c
        return [
             c2            s / K       cs            omc / K
            -K * s / 4     c2         -K * omc / 4   cs
            -cs           -omc / K     c2            s / K
             K * omc / 4  -cs         -K * s / 4     c2
        ]
    end

    # Analytic linear 4x4 matrix of the uniform-Bz mechanical helix without radial edge kicks.
    function analytic_body_only_matrix(K, len)
        th = K * len
        c, s = cos(th), sin(th)
        return [
            1.0   s / K       0.0  (1.0 - c) / K
            0.0   c           0.0   s
            0.0  -(1.0 - c)/K 1.0   s / K
            0.0  -s           0.0   c
        ]
    end

    # Independent mechanical Lorentz RK4 integration through a Maxwell-consistent tanh solenoid fringe:
    # Bz_axis(s) = (Ks/2)(tanh(s/a) - tanh((s - L)/a)), Bz(r, s) = Bz_axis - (r^2/4) Bz_axis'',
    # Br(r, s) = -(r/2) Bz_axis' + (r^3/16) Bz_axis'''. Integrated over [-pad, L + pad] and drifted back.
    function lorentz_tanh_solenoid(v_in, a_fringe; nsteps=40000)
        pad = max(14.0 * a_fringe, 0.1)
        s_start = -pad
        s_end = L + pad
        ds = (s_end - s_start) / nsteps

        # Back-drift from s = 0 to s = s_start in free space.
        x0, px0, y0, py0, z0, d = v_in
        rel_p = 1.0 + d
        ps0 = sqrt(rel_p^2 - px0^2 - py0^2)
        u = (x0 + s_start * px0 / ps0, px0, y0 + s_start * py0 / ps0, py0)

        @inline function tanh_derivs(s, s0, a)
            t = tanh((s - s0) / a)
            sech2 = 1.0 - t^2
            f0 = t
            f1 = sech2 / a
            f2 = -2.0 * t * sech2 / a^2
            f3 = (4.0 * t^2 - 2.0 * sech2) * sech2 / a^3
            return f0, f1, f2, f3
        end

        @inline function field_sol(x, y, s)
            a0, a1, a2, a3 = tanh_derivs(s, 0.0, a_fringe)
            b0, b1, b2, b3 = tanh_derivs(s, L, a_fringe)
            bz0 = 0.5 * Ks * (a0 - b0)
            bz1 = 0.5 * Ks * (a1 - b1)
            bz2 = 0.5 * Ks * (a2 - b2)
            bz3 = 0.5 * Ks * (a3 - b3)
            r2 = x^2 + y^2
            bz = bz0 - 0.25 * r2 * bz2
            br_over_r = -0.5 * bz1 + (r2 / 16.0) * bz3
            return br_over_r * x, br_over_r * y, bz
        end

        @inline function rhs(st, s)
            x, px, y, py = st
            ps = sqrt(rel_p^2 - px^2 - py^2)
            bx, by, bz = field_sol(x, y, s)
            return (px / ps, (py * bz) / ps - by, py / ps, bx - (px * bz) / ps)
        end

        s = s_start
        for _ in 1:nsteps
            k1 = rhs(u, s)
            k2 = rhs(u .+ (0.5 * ds) .* k1, s + 0.5 * ds)
            k3 = rhs(u .+ (0.5 * ds) .* k2, s + 0.5 * ds)
            k4 = rhs(u .+ ds .* k3, s + ds)
            u = u .+ (ds / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
            s += ds
        end

        # Back-drift from s = L + pad to s = L in free space.
        xf, pxf, yf, pyf = u
        psf = sqrt(rel_p^2 - pxf^2 - pyf^2)
        return [xf - pad * pxf / psf, pxf, yf - pad * pyf / psf, pyf]
    end

    function track_vec(ele, v_in)
        bl = Beamline([ele]; species_ref=sp, pc_ref=pc_ref)
        b = Bunch(reshape(copy(v_in), 1, 6); species=sp, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
        return vec(copy(b.coords.v))
    end

    # Extract 4x4 transverse transfer matrix by central finite differences at eps = 1e-7.
    function linear_matrix(push4)
        eps_fd = 1.0e-7
        R = zeros(4, 4)
        for j in 1:4
            vp = zeros(6); vp[j] = eps_fd
            vm = zeros(6); vm[j] = -eps_fd
            R[:, j] .= (push4(vp) .- push4(vm)) ./ (2.0 * eps_fd)
        end
        return R
    end

    frob(A) = sqrt(sum(abs2, A))

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        R_hard = analytic_hard_edge_matrix(Ks, L)
        R_body = analytic_body_only_matrix(Ks, L)

        @printf("Analytic hard-edge   : R21=%+.6f R11=%.6f R31=%+.6f R41=%+.6f |dBody|=%.4f\n",
                R_hard[2,1], R_hard[1,1], R_hard[3,1], R_hard[4,1], frob(R_hard - R_body))
        @printf("Analytic body-only   : R21=%+.6f R11=%.6f R31=%+.6f R41=%+.6f |dHard|=%.4f\n",
                R_body[2,1], R_body[1,1], R_body[3,1], R_body[4,1], frob(R_body - R_hard))

        # Smooth tanh-fringe Lorentz oracle convergence.
        errs_tanh = Float64[]
        for a_mm in (20.0, 5.0, 1.25)
            a_m = a_mm * 1e-3
            R_t = linear_matrix(v -> lorentz_tanh_solenoid(v, a_m; nsteps=40000))
            e_h = frob(R_t - R_hard)
            push!(errs_tanh, e_h)
            @printf("Lorentz tanh a=%5.2fmm: R21=%+.6f R11=%.6f R31=%+.6f R41=%+.6f |dHard|=%.3e\n",
                    a_mm, R_t[2,1], R_t[1,1], R_t[3,1], R_t[4,1], e_h)
        end

        # Controls: SolenoidKick (default) and Exact.
        R_sk = linear_matrix(v -> track_vec(Solenoid(L=L, Ksol=Ks), v)[1:4])
        R_ex = linear_matrix(v -> track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=Exact()), v)[1:4])
        @printf("SolenoidKick (def)   : R21=%+.6f |dHard|=%.3e |dBody|=%.4f\n",
                R_sk[2,1], frob(R_sk - R_hard), frob(R_sk - R_body))
        @printf("Exact                : R21=%+.6f |dHard|=%.3e |dBody|=%.4f\n",
                R_ex[2,1], frob(R_ex - R_hard), frob(R_ex - R_body))

        # RK4 with HardEdge (default BothEnds), explicit HardEdge(max_bmultipole=-1), and NoEnd.
        R_rk_def = linear_matrix(v -> track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=100), v)[1:4])
        R_rk_m1  = linear_matrix(v -> track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=100,
                                                         fringe_in=HardEdge(max_bmultipole=-1),
                                                         fringe_out=HardEdge(max_bmultipole=-1)), v)[1:4])
        R_rk_no  = linear_matrix(v -> track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=100,
                                                         fringe_at=Fringe.NoEnd), v)[1:4])
        @printf("RK4 HardEdge default : R21=%+.6f |dHard|=%.4f |dBody|=%.3e\n",
                R_rk_def[2,1], frob(R_rk_def - R_hard), frob(R_rk_def - R_body))
        @printf("RK4 HardEdge(max=-1) : R21=%+.6f |dHard|=%.4f |dBody|=%.3e\n",
                R_rk_m1[2,1], frob(R_rk_m1 - R_hard), frob(R_rk_m1 - R_body))
        @printf("RK4 Fringe.NoEnd     : R21=%+.6f |dHard|=%.4f |dBody|=%.3e\n",
                R_rk_no[2,1], frob(R_rk_no - R_hard), frob(R_rk_no - R_body))

        # Parallel ray at x = 2 mm: analytic focusing vs RK4.
        v_par = [2.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0]
        vp_sk = track_vec(Solenoid(L=L, Ksol=Ks), v_par)[1:4]
        vp_rk = track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=100), v_par)[1:4]
        @printf("Parallel x=2mm SK    : x=%+.6e px=%+.6e y=%+.6e py=%+.6e\n", vp_sk...)
        @printf("Parallel x=2mm RK4   : x=%+.6e px=%+.6e y=%+.6e py=%+.6e\n", vp_rk...)

        # Finite-amplitude ray across step counts and by-hand radial edge kicks control.
        vr_sk = track_vec(Solenoid(L=L, Ksol=Ks), v_ray)[1:4]
        vr_tanh = lorentz_tanh_solenoid(v_ray, 1.25e-3; nsteps=40000)
        vr_rk10   = track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=10), v_ray)[1:4]
        vr_rk100  = track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=100), v_ray)[1:4]
        vr_rk1000 = track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=1000), v_ray)[1:4]
        vr_rk_no  = track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=100,
                                       fringe_at=Fringe.NoEnd), v_ray)[1:4]

        # By-hand radial edge kicks: entrance px += +Ks*y/2, py -= Ks*x/2; exit opposite sign.
        v_in_k = copy(v_ray)
        v_in_k[2] += 0.5 * Ks * v_in_k[3]
        v_in_k[4] -= 0.5 * Ks * v_in_k[1]
        vr_rk_hand = track_vec(Solenoid(L=L, Ksol=Ks, tracking_method=RK4(), n_steps=1000,
                                        fringe_at=Fringe.NoEnd), v_in_k)[1:4]
        vr_rk_hand[2] -= 0.5 * Ks * vr_rk_hand[3]
        vr_rk_hand[4] += 0.5 * Ks * vr_rk_hand[1]

        @printf("Ray SolenoidKick     : x=%+.6e px=%+.6e y=%+.6e py=%+.6e\n", vr_sk...)
        @printf("Ray Lorentz a=1.25mm : x=%+.6e px=%+.6e y=%+.6e py=%+.6e |dSK|=%.3e\n",
                vr_tanh..., frob(vr_tanh - vr_sk))
        @printf("Ray RK4 10/100/1000  : |10-1000|=%.3e |100-NoEnd|=%.3e |1000-SK|=%.3e\n",
                frob(vr_rk10 - vr_rk1000), frob(vr_rk100 - vr_rk_no), frob(vr_rk1000 - vr_sk))
        @printf("Ray RK4 + hand kicks : x=%+.6e px=%+.6e y=%+.6e py=%+.6e |dSK|=%.3e\n",
                vr_rk_hand..., frob(vr_rk_hand - vr_sk))

        # Control: RK4 DOES apply HardEdge on a Quadrupole (fringe! runs for RK4).
        vq_rk_both = track_vec(Quadrupole(L=L, Kn1=3.0, tracking_method=RK4(), n_steps=100,
                                          fringe_at=Fringe.BothEnds), v_ray)
        vq_rk_no   = track_vec(Quadrupole(L=L, Kn1=3.0, tracking_method=RK4(), n_steps=100,
                                          fringe_at=Fringe.NoEnd), v_ray)
        vq_mk_both = track_vec(Quadrupole(L=L, Kn1=3.0, tracking_method=MatrixKick(), n_steps=100,
                                          fringe_at=Fringe.BothEnds), v_ray)
        @printf("CONTROL Quad RK4     : |BothEnds-NoEnd|=%.3e |RK4-MK BothEnds|=%.3e\n",
                frob(vq_rk_both[1:4] - vq_rk_no[1:4]), frob(vq_rk_both[1:4] - vq_mk_both[1:4]))

        controls_ok = frob(R_sk - R_hard) < 1e-13 &&
                      frob(R_ex - R_hard) < 1e-13 &&
                      errs_tanh[3] < errs_tanh[2] < errs_tanh[1] && errs_tanh[3] < 2e-3 &&
                      frob(vr_rk_hand - vr_sk) < 1e-11 &&
                      frob(vq_rk_both[1:4] - vq_rk_no[1:4]) > 1e-8 &&
                      frob(vq_rk_both[1:4] - vq_mk_both[1:4]) < 1e-11

        reproduced = abs(R_rk_def[2,1]) < 1e-13 && abs(R_hard[2,1]) > 0.1 &&
                     frob(R_rk_def - R_body) < 1e-10 && frob(R_rk_def - R_hard) > 0.5 &&
                     frob(R_rk_m1 - R_body) < 1e-10 &&
                     frob(R_rk_def - R_rk_no) < 1e-15 &&
                     vp_rk[2] == 0.0 && abs(vp_sk[2]) > 2e-4 &&
                     frob(vr_rk1000 - vr_sk) > 5e-4

        println(controls_ok && reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |

