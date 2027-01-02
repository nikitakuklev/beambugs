---
title: "TRK-29: MatrixKick and BendKick drop a magnet's sole multipole when it is not the primary order"
hide:
  - toc
---

# TRK-29 — `MatrixKick` and `BendKick` drop a magnet's sole multipole when it is not the primary order

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [src/kernels/quadrupole_kick.jl:21](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/quadrupole_kick.jl#L21)<br>[src/kernels/quadrupole_kick.jl:34–36](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/quadrupole_kick.jl#L34-L36)<br>[:65–67](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/quadrupole_kick.jl#L65-L67)<br>[:43–45](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/quadrupole_kick.jl#L43-L45)<br>[:57–59](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/quadrupole_kick.jl#L57-L59)<br>[:38–41](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/quadrupole_kick.jl#L38-L41)<br>[:61–63](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/quadrupole_kick.jl#L61-L63)<br>[src/kernels/bend_kick.jl:27](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L27)<br>[src/kernels/bend_kick.jl:44–46](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L44-L46)<br>[:69–71](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L69-L71)<br>[:53–55](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L53-L55)<br>[:61–63](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L61-L63)<br>[:48–51](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L48-L51)<br>[:65–67](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/bend_kick.jl#L65-L67)<br>[ext/BeamTrackingBeamlinesExt/matrixkick_bl.jl:38–59](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/matrixkick_bl.jl#L38-L59)<br>[ext/BeamTrackingBeamlinesExt/bendkick_bl.jl:37](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L37)<br>[:52](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L52)<br>[:77](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L77)<br>[:28](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L28)<br>[docs/src/tracking-methods.md:121–128](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/tracking-methods.md#L121-L128)<br>[:48–50](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/tracking-methods.md#L48-L50)<br>[src/element_kinds.jl:11–14](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element_kinds.jl#L11-L14)<br>[src/bend.jl:2–3](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/bend.jl#L2-L3)<br>[:29–33](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/bend.jl#L29-L33)<br>[src/virtual.jl:282–316](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L282-L316) |

Tracking a magnet whose sole stored multipole is not the method's primary order—non-quadrupole under `MatrixKick` or non-dipole under `BendKick`—omits all multipole orbit kicks and spin rotations while still radiating in that field under `rad_damping`. This reaches explicit method overrides and default tracking on `SBend(g_ref=…, Kn1=…)` without `Kn0` or `Quadrupole(Kn2=…)`, whereas every stored multipole must deflect the orbit and precess spin. For a 1.500 GeV/c electron in a 0.5000 m sextupole (`Kn2 = 300.0 m⁻³`), both methods leave normalized horizontal momentum pₓ at +1.000 × 10⁻⁴ instead of −2.645 × 10⁻⁴ and spin unrotated (vs 4.313 × 10⁻³ rad), while shifting relative momentum deviation δ by −8.989 × 10⁻¹¹. `DriftKick`, `SolenoidKick`, `RK4`, multi-order elements, and `SBend` built with `g` or `angle` are unaffected.

Run `julia TRK-29.jl`.

??? example "Reproducer: TRK-29.jl"

    [Download TRK-29.jl](TRK-29.jl)

    ```julia
    # TRK-29: `MatrixKick` and `BendKick` drop a magnet's sole multipole when it is not the primary order
    #
    # Tracking a magnet whose sole stored multipole is not the method's primary order—non-quadrupole
    # under `MatrixKick` or non-dipole under `BendKick`—omits all multipole orbit kicks and spin
    # rotations while still radiating in that field under `rad_damping`. This reaches explicit method
    # overrides and default tracking on `SBend(g_ref=…, Kn1=…)` without `Kn0` or `Quadrupole(Kn2=…)`,
    # whereas every stored multipole must deflect the orbit and precess spin. For a 1.500 GeV/c electron
    # in a 0.5000 m sextupole (`Kn2 = 300.0 m⁻³`), both methods leave normalized horizontal momentum pₓ
    # at +1.000 × 10⁻⁴ instead of −2.645 × 10⁻⁴ and spin unrotated (vs 4.313 × 10⁻³ rad), while shifting
    # relative momentum deviation δ by −8.989 × 10⁻¹¹. `DriftKick`, `SolenoidKick`, `RK4`, multi-order
    # elements, and `SBend` built with `g` or `angle` are unaffected.
    #
    # The script tracks a 1.500 GeV/c electron with spin through 0.5000 m magnets carrying a single
    # multipole order (Kn2 = 300.0 m⁻³, Kn1 = 2.000 m⁻², Kn0 = 0.02000 m⁻¹) and through a default
    # SBend(g_ref = 0.1000 m⁻¹, Kn1 = 2.000 m⁻²) without Kn0, comparing MatrixKick and BendKick against
    # an independent 4000-step RK4 integration of the straight-multipole Hamiltonian and Thomas-BMT
    # spin equations. It also checks deterministic synchrotron radiation damping (rad_damping = true)
    # on the pure sextupole and pure dipole, alongside controls with DriftKick, standard SBend(g, Kn1),
    # Quadrupole(Kn1), Sextupole(Kn2), and two stored orders (including Kn0 = 1e-300 and Kn1 = 0.0).
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const sp = Species("electron")
    const pc_ref = 1.5e9         # reference momentum times c [eV]
    const mc2 = massof(sp)       # [eV]
    const q_e = chargeof(sp)     # [e]
    const a_anom = gyromagnetic_anomaly(sp)
    const L = 0.5                # magnet length [m]
    const v0 = [3.0e-3, 1.0e-4, -2.0e-3, 2.0e-4, 0.0, 1.0e-3]
    const q0 = [1.0, 0.0, 0.0, 0.0]

    # Normalized straight multipole field (Bx, By) from B_y + i B_x = sum_n (Kn + i Ks) (x + i y)^n / n!.
    function mult_field(x, y; Kn0=0.0, Kn1=0.0, Kn2=0.0)
        by = Kn0 + Kn1 * x + 0.5 * Kn2 * (x^2 - y^2)
        bx = Kn1 * y + Kn2 * x * y
        return bx, by
    end

    # Independent 4000-step RK4 oracle for the straight-multipole curvilinear Hamiltonian
    # H = -(1 + g x) sqrt((1 + δ)² - px² - py²) + Re[sum_n Kn (x + i y)^(n+1) / (n + 1)!]
    # and Thomas-BMT spin evolution dS/ds = Ω × S for S(0) = (0, 0, 1).
    function rk4_oracle(v_in; g=0.0, Kn0=0.0, Kn1=0.0, Kn2=0.0, nsteps=4000)
        tilde_m = mc2 / pc_ref
        beta0 = 1.0 / hypot(1.0, tilde_m)
        ds = L / nsteps

        function rhs(u)
            x, px, y, py, z, d, sx, sy, sz = u
            rel_p = 1.0 + d
            ps = sqrt(rel_p^2 - px^2 - py^2)
            h = 1.0 + g * x
            bx, by = mult_field(x, y; Kn0=Kn0, Kn1=Kn1, Kn2=Kn2)

            dx = h * px / ps
            dy = h * py / ps
            dpx = g * ps - (1.0 + g * x) * Kn0 - (by - Kn0)
            dpy = bx
            beta = rel_p / hypot(rel_p, tilde_m)
            dz = beta / beta0 - h * rel_p / ps

            # Thomas-BMT spin precession Ω in the local frame of curvature g.
            gamma = hypot(rel_p, tilde_m) / tilde_m
            ux, uy, uz = px / rel_p, py / rel_p, ps / rel_p
            bdotu = bx * ux + by * uy
            c_perp = -(h / ps) * (1.0 + a_anom * gamma)
            c_para = -(h / ps) * (1.0 + a_anom)
            ox = c_perp * (bx - bdotu * ux) + c_para * bdotu * ux
            oy = c_perp * (by - bdotu * uy) + c_para * bdotu * uy + g
            oz = c_perp * (-bdotu * uz) + c_para * bdotu * uz

            dsx = oy * sz - oz * sy
            dsy = oz * sx - ox * sz
            dsz = ox * sy - oy * sx
            return (dx, dpx, dy, dpy, dz, 0.0, dsx, dsy, dsz)
        end

        u = (v_in[1], v_in[2], v_in[3], v_in[4], v_in[5], v_in[6], 0.0, 0.0, 1.0)
        for _ in 1:nsteps
            k1 = rhs(u)
            k2 = rhs(u .+ (0.5 * ds) .* k1)
            k3 = rhs(u .+ (0.5 * ds) .* k2)
            k4 = rhs(u .+ ds .* k3)
            u = u .+ (ds / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
        end
        return [u[1], u[2], u[3], u[4], u[5], u[6]], [u[7], u[8], u[9]]
    end

    # Rotate initial spin e_z = (0, 0, 1) by quaternion q = (q0, qx, qy, qz).
    function spin_from_quat(q)
        w, x, y, z = q
        return [2.0 * (x * z + w * y), 2.0 * (y * z - w * x), w^2 - x^2 - y^2 + z^2]
    end

    # Analytic synchrotron radiation energy loss Δδ for a small-angle transverse field over length L:
    # dδ/ds = -(2/3) r_e γ^3 (1 + δ)^2 (B_⊥ / Bρ0)^2 with r_e = e^2 / (4π ε0 m c^2).
    function analytic_rad_ddelta(v_in; Kn0=0.0, Kn1=0.0, Kn2=0.0)
        r_e = 2.8179403262e-15
        gamma = hypot(pc_ref, mc2) / mc2
        bx, by = mult_field(v_in[1], v_in[3]; Kn0=Kn0, Kn1=Kn1, Kn2=Kn2)
        b2 = bx^2 + by^2
        return -(2.0 / 3.0) * r_e * gamma^3 * (1.0 + v_in[6])^2 * b2 * L
    end

    function run_ele(ele; spin=false)
        bl = Beamline([ele]; species_ref=sp, pc_ref=pc_ref)
        if spin
            b = Bunch(reshape(copy(v0), 1, 6), reshape(copy(q0), 1, 4);
                      species=sp, p_over_q_ref=bl.p_over_q_ref)
        else
            b = Bunch(reshape(copy(v0), 1, 6); species=sp, p_over_q_ref=bl.p_over_q_ref)
        end
        track!(b, bl)
        @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
        return vec(copy(b.coords.v)), (spin ? vec(copy(b.coords.q)) : nothing)
    end

    dist4(a, b) = sqrt(sum((a[k] - b[k])^2 for k in 1:4))

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        v_drift, _ = rk4_oracle(v0)
        v_arc, _ = rk4_oracle(v0; g=0.1)

        # 1. Pure sextupole Kn2 = 300 m^-3 (default Quadrupole uses MatrixKick; also explicit BendKick).
        v_s_orc, S_s_orc = rk4_oracle(v0; Kn2=300.0)
        v_s_dk, q_s_dk = run_ele(Sextupole(L=L, Kn2=300.0, fringe_at=Fringe.NoEnd, n_steps=20); spin=true)
        v_s_mk, q_s_mk = run_ele(Quadrupole(L=L, Kn2=300.0, fringe_at=Fringe.NoEnd, n_steps=20); spin=true)
        v_s_bk, q_s_bk = run_ele(Sextupole(L=L, Kn2=300.0, fringe_at=Fringe.NoEnd, n_steps=20,
                                           tracking_method=BendKick()); spin=true)
        v_s_2ord, _ = run_ele(Quadrupole(L=L, Kn1=0.0, Kn2=300.0, fringe_at=Fringe.NoEnd, n_steps=20))

        @printf("Kn2=300 oracle        : x=%+.6e px=%+.6e y=%+.6e py=%+.6e\n", v_s_orc[1:4]...)
        @printf("Kn2=300 drift (K=0)   : x=%+.6e px=%+.6e y=%+.6e py=%+.6e\n", v_drift[1:4]...)
        @printf("Kn2=300 Sextupole(DK) : err_orc=%.3e err_drift=%.3e (control)\n",
                dist4(v_s_dk, v_s_orc), dist4(v_s_dk, v_drift))
        @printf("Kn2=300 Quad(MK def)  : err_orc=%.3e err_drift=%.3e px=%+.6e\n",
                dist4(v_s_mk, v_s_orc), dist4(v_s_mk, v_drift), v_s_mk[2])
        @printf("Kn2=300 Sext(BendKick): err_orc=%.3e err_drift=%.3e px=%+.6e\n",
                dist4(v_s_bk, v_s_orc), dist4(v_s_bk, v_drift), v_s_bk[2])
        @printf("Kn2=300 +Kn1=0.0 (MK) : err_orc=%.3e err_drift=%.3e (2-order control)\n",
                dist4(v_s_2ord, v_s_orc), dist4(v_s_2ord, v_drift))

        S_s_dk = spin_from_quat(q_s_dk)
        S_s_mk = spin_from_quat(q_s_mk)
        S_s_bk = spin_from_quat(q_s_bk)
        @printf("Kn2=300 spin oracle   : S=(%+.4e, %+.4e, %+.6f)\n", S_s_orc...)
        @printf("Kn2=300 spin DK (ctrl): S=(%+.4e, %+.4e, %+.6f) err=%.3e\n",
                S_s_dk..., sqrt(sum((S_s_dk .- S_s_orc).^2)))
        @printf("Kn2=300 spin MK       : q=(%.1f, %.1f, %.1f, %.1f) |S-S_orc|=%.3e\n",
                q_s_mk..., sqrt(sum((S_s_mk .- S_s_orc).^2)))
        @printf("Kn2=300 spin BK       : q=(%.1f, %.1f, %.1f, %.1f) |S-S_orc|=%.3e\n",
                q_s_bk..., sqrt(sum((S_s_bk .- S_s_orc).^2)))

        # 2. Pure quadrupole Kn1 = 2.0 m^-2 under BendKick vs default MatrixKick.
        v_q_orc, _ = rk4_oracle(v0; Kn1=2.0)
        v_q_mk, _ = run_ele(Quadrupole(L=L, Kn1=2.0, fringe_at=Fringe.NoEnd, n_steps=20))
        v_q_bk, _ = run_ele(Quadrupole(L=L, Kn1=2.0, fringe_at=Fringe.NoEnd, n_steps=20,
                                       tracking_method=BendKick()))
        @printf("Kn1=2.0 Quad(MK def)  : err_orc=%.3e err_drift=%.3e (control)\n",
                dist4(v_q_mk, v_q_orc), dist4(v_q_mk, v_drift))
        @printf("Kn1=2.0 Quad(BendKick): err_orc=%.3e err_drift=%.3e px=%+.6e (orc %+.6e)\n",
                dist4(v_q_bk, v_q_orc), dist4(v_q_bk, v_drift), v_q_bk[2], v_q_orc[2])

        # 3. Pure dipole Kn0 = 0.02 m^-1 under MatrixKick vs BendKick.
        v_d_orc, _ = rk4_oracle(v0; Kn0=0.02)
        v_d_bk, _ = run_ele(HKicker(L=L, Kn0=0.02, fringe_at=Fringe.NoEnd, n_steps=20,
                                    tracking_method=BendKick()))
        v_d_mk, _ = run_ele(HKicker(L=L, Kn0=0.02, fringe_at=Fringe.NoEnd, n_steps=20,
                                    tracking_method=MatrixKick()))
        @printf("Kn0=0.02 HK(BendKick) : err_orc=%.3e err_drift=%.3e (control)\n",
                dist4(v_d_bk, v_d_orc), dist4(v_d_bk, v_drift))
        @printf("Kn0=0.02 HK(MatrixK)  : err_orc=%.3e err_drift=%.3e px=%+.6e (orc %+.6e)\n",
                dist4(v_d_mk, v_d_orc), dist4(v_d_mk, v_drift), v_d_mk[2], v_d_orc[2])

        # 4. Default SBend(g_ref=0.1, Kn1=2.0) without Kn0 vs controls with Kn0=1e-300 and standard g=0.1.
        v_sb_orc, _ = rk4_oracle(v0; g=0.1, Kn1=2.0)
        v_sb_std_orc, _ = rk4_oracle(v0; g=0.1, Kn0=0.1, Kn1=2.0)
        v_sb_def, _ = run_ele(SBend(L=L, g_ref=0.1, Kn1=2.0, fringe_at=Fringe.NoEnd, n_steps=20))
        v_sb_tiny, _ = run_ele(SBend(L=L, g_ref=0.1, Kn0=1e-300, Kn1=2.0, fringe_at=Fringe.NoEnd, n_steps=20))
        v_sb_std, _ = run_ele(SBend(L=L, g=0.1, Kn1=2.0, fringe_at=Fringe.NoEnd, n_steps=20))

        @printf("SBend(g_ref=0.1,Kn1=2) oracle : x=%+.6e px=%+.6e y=%+.6e py=%+.6e\n", v_sb_orc[1:4]...)
        @printf("SBend(g_ref=0.1,K=0)   arc    : x=%+.6e px=%+.6e y=%+.6e py=%+.6e\n", v_arc[1:4]...)
        @printf("SBend(g_ref,Kn1) default BK   : err_orc=%.3e err_arc=%.3e px=%+.6e py=%+.6e\n",
                dist4(v_sb_def, v_sb_orc), dist4(v_sb_def, v_arc), v_sb_def[2], v_sb_def[4])
        @printf("SBend(g_ref,Kn0=1e-300,Kn1)   : err_orc=%.3e err_arc=%.3e (2-order control)\n",
                dist4(v_sb_tiny, v_sb_orc), dist4(v_sb_tiny, v_arc))
        @printf("SBend(g=0.1,Kn1=2) default BK : err_orc=%.3e (standard combined-function control)\n",
                dist4(v_sb_std, v_sb_std_orc))

        # 5. Radiation contradiction: rad_damping=true loses energy in the field while the orbit is a drift.
        dd_s_an = analytic_rad_ddelta(v0; Kn2=300.0)
        v_s_dk_rad, _ = run_ele(Sextupole(L=L, Kn2=300.0, fringe_at=Fringe.NoEnd, n_steps=20, rad_damping=true))
        v_s_mk_rad, _ = run_ele(Quadrupole(L=L, Kn2=300.0, fringe_at=Fringe.NoEnd, n_steps=20, rad_damping=true))
        v_s_bk_rad, _ = run_ele(Sextupole(L=L, Kn2=300.0, fringe_at=Fringe.NoEnd, n_steps=20,
                                          tracking_method=BendKick(), rad_damping=true))
        dd_s_dk = v_s_dk_rad[6] - v_s_dk[6]
        dd_s_mk = v_s_mk_rad[6] - v_s_mk[6]
        dd_s_bk = v_s_bk_rad[6] - v_s_bk[6]
        @printf("Rad Kn2=300 analytic ddelta=%+.4e | DK=%+.4e | MK=%+.4e (dpx=%.3e) | BK=%+.4e (dpx=%.3e)\n",
                dd_s_an, dd_s_dk, dd_s_mk, abs(v_s_mk_rad[2] - v0[2]), dd_s_bk, abs(v_s_bk_rad[2] - v0[2]))

        controls_ok = dist4(v_s_dk, v_s_orc) < 1e-11 &&
                      dist4(v_s_2ord, v_s_orc) < 1e-11 &&
                      dist4(v_q_mk, v_q_orc) < 1e-11 &&
                      dist4(v_d_bk, v_d_orc) < 1e-11 &&
                      dist4(v_sb_tiny, v_sb_orc) < 1e-9 &&
                      dist4(v_sb_std, v_sb_std_orc) < 1e-9 &&
                      sqrt(sum((S_s_dk .- S_s_orc).^2)) < 1e-5

        reproduced = dist4(v_s_mk, v_drift) < 1e-12 && dist4(v_s_mk, v_s_orc) > 5e-4 &&
                     dist4(v_s_bk, v_drift) < 1e-12 && dist4(v_s_bk, v_s_orc) > 5e-4 &&
                     dist4(v_q_bk, v_drift) < 1e-12 && dist4(v_q_bk, v_q_orc) > 1e-3 &&
                     dist4(v_d_mk, v_drift) < 1e-12 && dist4(v_d_mk, v_d_orc) > 5e-3 &&
                     dist4(v_sb_def, v_arc) < 1e-12 && dist4(v_sb_def, v_sb_orc) > 5e-3 &&
                     q_s_mk == q0 && q_s_bk == q0 &&
                     isapprox(dd_s_mk, dd_s_dk; rtol=0.05) && abs(v_s_mk_rad[2] - v0[2]) < 1e-12 &&
                     isapprox(dd_s_bk, dd_s_dk; rtol=0.05) && abs(v_s_bk_rad[2] - v0[2]) < 1e-12

        println(controls_ok && reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |

