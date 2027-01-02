---
title: "COL-14: Sagan RF spin impulses omit the superimposed solenoid vector potential"
hide:
  - toc
---

# COL-14 — Sagan RF spin impulses omit the superimposed solenoid vector potential

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [`BeamTracking.jl/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:255-262`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L255-L262)<br>[`sagancavity_bl.jl:271-279`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L271-L279)<br>[`src/kernels/sagan_cavity.jl:35-63`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L35-L63)<br>[`sagan_cavity_thick!`, `:68-149`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L68-L149)<br>[`sagan_cavity_kick!`, `:207-246`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L207-L246)<br>[`sagan_cavity_fringe!`, `:270-315`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L270-L315)<br>[`:224`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L224)<br>[`:224-244`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L224-L244)<br>[`:297`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L297)<br>[`:297-313`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L297-L313)<br>[`src/kernels/spin.jl:79-80`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/spin.jl#L79-L80)<br>[`SciBmad.jl/docs/src/sagancavity-physics.md:9,32-35`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L9-L35)<br>[`sagancavity-physics.md:69`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L69)<br>[`166-167`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L166-L167)<br>[`sagancavity-physics.md:86-90`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L86-L90)<br>[`sagancavity-physics.md:104-107`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L104-L107) |

A `SaganCavity` with a superimposed solenoid computes the Thomas–BMT spin rotation of its RF energy and edge kicks from canonical transverse momenta, omitting the solenoid vector potential. At zero active RF length, longitudinally moving and polarized off-axis protons with reference momentum P₀ = 2mc (m the proton mass), solenoid strength 1.400 m⁻¹ and energy gain 1.877 keV acquire transverse spin up to 2.727 × 10⁻⁷, where the Thomas–BMT equation and exact solenoid transport give zero. For a 250.0 MeV/c proton 5.831 mm off axis in a 0.4000 m, 100.0 MHz cavity with finite active length and strength 0.3000 m⁻¹, the omission adds 31.03% to 31.47% of the correct linear response of transverse spin to voltage, from the linearized Lorentz and Thomas–BMT equations, for 0 to 256 RF cells. The energy kick's doubled spin rotation doubles this term.

Run `julia COL-14.jl`.

??? example "Reproducer: COL-14.jl"

    [Download COL-14.jl](COL-14.jl)

    ```julia
    # COL-14: Sagan RF spin impulses omit the superimposed solenoid vector potential
    #
    # A `SaganCavity` with a superimposed solenoid computes the Thomas–BMT spin rotation of its RF
    # energy and edge kicks from canonical transverse momenta, omitting the solenoid vector potential.
    # At zero active RF length, longitudinally moving and polarized off-axis protons with reference
    # momentum P₀ = 2mc (m the proton mass), solenoid strength 1.400 m⁻¹ and energy gain 1.877 keV
    # acquire transverse spin up to 2.727 × 10⁻⁷, where the Thomas–BMT equation and exact solenoid
    # transport give zero. For a 250.0 MeV/c proton 5.831 mm off axis in a 0.4000 m, 100.0 MHz cavity
    # with finite active length and strength 0.3000 m⁻¹, the omission adds 31.03% to 31.47% of the
    # correct linear response of transverse spin to voltage, from the linearized Lorentz and Thomas–BMT
    # equations, for 0 to 256 RF cells. The energy kick's doubled spin rotation doubles this term.
    #
    # The script tracks 16 off-axis particles whose canonical momenta equal the vector potential, so
    # that they move longitudinally, through zero-active-length Sagan RF cavities with a superimposed
    # solenoid, sweeping species, energy, solenoid strength, RF gain, length and the scalar and SIMD
    # paths, and compares the spin with a 256-bit oracle of the pure solenoid rotation; zero-field and
    # zero-gain cases are controls. A second test translates moving particles in a way that preserves
    # mechanical momentum, which must not change their spin. Local copies of the RF impulse show that
    # halving its spin strength alone leaves the error, while supplying the vector potential removes it.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, LinearAlgebra, Printf
    BLAS.set_num_threads(1)

    # These local impulse controls retain the pinned orbital arithmetic. The
    # first changes both spin lengths to one half; the second also supplies A.
    # They operate only in this module and never modify the loaded package.
    module ControlKicks
    using BeamTracking: Coords, STATE_ALIVE, STATE_LOST_PZ, PZI, ZI, XI, YI,
        c_light, rotate_spin_field!, to_energy_coords!, to_momentum_coords!, vifelse
    function half_kick!(i, coords::Coords, 
                                a, q_voltage, rf_omega, t_phi0, t_ref, mass, P0c)
      v = coords.v
      alive = (coords.state[i] == STATE_ALIVE)

      pz = v[i,PZI]
      Pc = (1 + pz) * P0c
      m_over_pc = mass / ((1 + v[i,PZI]) * P0c)
      beta = 1 / sqrt(1 + m_over_pc * m_over_pc)
      t = t_phi0 + t_ref - v[i,ZI] / (beta * c_light(eltype(coords.v)))
      dE = q_voltage * cos(rf_omega * t)

      # 

      if !isnothing(coords.q)
        e_field = (0, 0, dE * c_light(eltype(coords.v)) / P0c)
        b_field = (0, 0, 0)
        a_potential = 0
        g_bend = 0
        rotate_spin_field!(i, coords, a, g_bend, mass/P0c, a_potential, a_potential, e_field, b_field, 0.5)
      end

      # Energy kick

      to_energy_coords!(i, coords, beta)
      rad = dE*dE + 2*sqrt(Pc*Pc + mass^2) * dE + Pc*Pc
      coords.state[i] = vifelse(rad < 0, STATE_LOST_PZ, coords.state[i])
      alive = (coords.state[i] == STATE_ALIVE)
      sqrt_rad = vifelse(alive, sqrt(abs(rad)), one(rad))
      pz = vifelse(alive, pz + (sqrt_rad - Pc)/P0c, pz)  

      v[i,PZI] = vifelse(alive, v[i,PZI] + dE/P0c, v[i,PZI])
      to_momentum_coords!(i, coords, mass, P0c, pz)

      #

      if !isnothing(coords.q)
        rotate_spin_field!(i, coords, a, g_bend, mass/P0c, a_potential, a_potential, e_field, b_field, 0.5)
      end
    end

    function potential_kick!(i, coords::Coords, 
                                a, q_voltage, rf_omega, t_phi0, t_ref, mass, P0c, K)
      v = coords.v
      alive = (coords.state[i] == STATE_ALIVE)

      pz = v[i,PZI]
      Pc = (1 + pz) * P0c
      m_over_pc = mass / ((1 + v[i,PZI]) * P0c)
      beta = 1 / sqrt(1 + m_over_pc * m_over_pc)
      t = t_phi0 + t_ref - v[i,ZI] / (beta * c_light(eltype(coords.v)))
      dE = q_voltage * cos(rf_omega * t)

      # 

      if !isnothing(coords.q)
        e_field = (0, 0, dE * c_light(eltype(coords.v)) / P0c)
        b_field = (0, 0, 0)
        ax = -K*v[i,YI]/2
        ay = K*v[i,XI]/2
        g_bend = 0
        rotate_spin_field!(i, coords, a, g_bend, mass/P0c, ax, ay, e_field, b_field, 0.5)
      end

      # Energy kick

      to_energy_coords!(i, coords, beta)
      rad = dE*dE + 2*sqrt(Pc*Pc + mass^2) * dE + Pc*Pc
      coords.state[i] = vifelse(rad < 0, STATE_LOST_PZ, coords.state[i])
      alive = (coords.state[i] == STATE_ALIVE)
      sqrt_rad = vifelse(alive, sqrt(abs(rad)), one(rad))
      pz = vifelse(alive, pz + (sqrt_rad - Pc)/P0c, pz)  

      v[i,PZI] = vifelse(alive, v[i,PZI] + dE/P0c, v[i,PZI])
      to_momentum_coords!(i, coords, mass, P0c, pz)

      #

      if !isnothing(coords.q)
        rotate_spin_field!(i, coords, a, g_bend, mass/P0c, ax, ay, e_field, b_field, 0.5)
      end
    end

    end

    function initial(K; axis=false, moving=false, translated=false)
        v = zeros(16,6)
        for i in 1:16
            x = axis ? 0.0 : 0.006*(i-8.5)
            y = axis ? 0.0 : 0.013sin(i)
            if translated
                x += 0.021; y -= 0.017
            end
            v[i,1] = x; v[i,3] = y
            v[i,2] = -K*y/2 + (moving ? 0.014cos(i) : 0.0)
            v[i,4] = K*x/2 + (moving ? -0.009sin(i) : 0.0)
        end
        return v
    end

    # RF at the accelerating crest, 91 MHz, dE_ref = 0, radiation off; gain = 0 selects the pure
    # Exact-solenoid control.
    function cavity(sp, pc, K, L, gain)
        if gain == 0
            # Beamlines 0.12 moves `fringe_at` from the tracking method to the element.
            sol = hasfield(Exact, :fringe_at) ?
                Solenoid(L=L, Ksol=K, tracking_method=Exact(fringe_at=Fringe.NoEnd)) :
                Solenoid(L=L, Ksol=K, tracking_method=Exact(), fringe_at=Fringe.NoEnd)
            return Beamline([sol], species_ref=sp, pc_ref=pc)
        end
        # Accelerating phase adds pi for a negative species, making positive
        # voltage accelerate either sign of charge.
        rf = RFCavity(L=L, Ksol=K, voltage=gain/abs(chargeof(sp)), rf_frequency=9.1e7,
            zero_phase=PhaseRef.Accelerating, tracking_method=SaganCavity(L_active=0.0))
        # A zero-increment downstream Beamline keeps the reference fixed.
        br = Branch([Beamline([Marker()], species_ref=sp, pc_ref=pc), Beamline([rf], dE_ref=0.0)])
        return br.beamlines[2]
    end

    function make_bunch(v, sp, pc)
        return Bunch(v=copy(v), spin=true, species=sp, p_over_q_ref=pc/(chargeof(sp)*C_LIGHT))
    end

    function longitudinal_oracle(sp, pc, K, L, gain)
        return setprecision(256) do
            p = BigFloat(pc); m = BigFloat(massof(sp))
            uf = sqrt((sqrt(p*p + m*m) + BigFloat(gain))^2 - m*m)/p
            angle = -(1+BigFloat(gyromagnetic_anomaly(sp)))*BigFloat(K)*BigFloat(L)/2*(1+inv(uf))
            Float64(uf-1), Float64.([cos(angle/2), 0, 0, sin(angle/2)])
        end
    end

    function main()
        count = 0; max_orbit = 0.0; max_dp = 0.0; max_norm = 0.0; max_control = 0.0
        max_transverse = 0.0
        for species in ("proton", "electron"), bg in (0.6, 2.0, 8.0), K in (-1.4, 0.0, 1.4),
            fraction in (-2e-6, 0.0, 2e-6, 2e-3), L in (0.43, 1e-8), simd in (false, true)
            sp = Species(species); m = massof(sp); pc = bg*m; gain = fraction*m
            v = initial(K)
            b = make_bunch(v, sp, pc)
            track!(b, cavity(sp, pc, K, L, gain); use_explicit_SIMD=simd)
            dp, q = longitudinal_oracle(sp, pc, K, L, gain)
            orbit = maximum(abs, b.v[:,1:4]-v[:,1:4])
            dp_error = maximum(abs, b.v[:,6].-dp)
            norm_error = maximum(abs, sum(abs2,b.q; dims=2).-1)
            transverse = maximum(2hypot(b.q[i,2],b.q[i,3])*hypot(b.q[i,1],b.q[i,4]) for i in 1:16)
            q_error = maximum(abs, b.q.-permutedims(q))
            @assert all(b.state .== BeamTracking.STATE_ALIVE)
            @assert orbit < 2e-16
            @assert dp_error < 2e-15
            @assert norm_error < 5e-15
            if K == 0 || gain == 0
                @assert q_error < 3e-15
                max_control = max(max_control, q_error)
            else
                @assert transverse > 1e-12
            end
            max_orbit = max(max_orbit,orbit); max_dp = max(max_dp,dp_error)
            max_norm = max(max_norm,norm_error); max_transverse = max(max_transverse,transverse)
            count += 1
            if bg == 2 && K == 1.4 && fraction in (-2e-6,2e-6,2e-3) && !simd
                @printf("longitudinal species=%s bg=%.1f K=%.1f L=%.3g gain=%.17g qx16=%.17g qy16=%.17g max_transverse_spin=%.17g q_error=%.17g\n", species,bg,K,L,gain,b.q[16,2],b.q[16,3],transverse,q_error)
            end
        end
        @printf("longitudinal sweep cases=%d max_orbit=%.17g max_delta_error=%.17g max_qnorm_error=%.17g zero_field_or_gain_qerror=%.17g max_transverse_spin=%.17g\n",count,max_orbit,max_dp,max_norm,max_control,max_transverse)

        for species in ("proton", "electron")
            sp = Species(species); m = massof(sp); pc = 2m; gain = 2e-3m; K = 1.4; L = 0.43
            bl = cavity(sp,pc,K,L,gain)
            v0 = initial(K; axis=true, moving=true)
            v1 = initial(K; axis=true, moving=true, translated=true)
            b0 = make_bunch(v0,sp,pc); b1 = make_bunch(v1,sp,pc)
            track!(b0,bl;use_explicit_SIMD=false); track!(b1,bl;use_explicit_SIMD=false)
            orbit_difference = maximum(abs, (b1.v-b0.v)-(v1-v0))
            spin_difference = maximum(abs,b1.q-b0.q)
            @assert all(b0.state .== BeamTracking.STATE_ALIVE) && all(b1.state .== BeamTracking.STATE_ALIVE)
            @assert orbit_difference < 2e-16
            @assert spin_difference > 1e-7
            @printf("translation species=%s dx=0.021 dy=-0.017 orbit_symmetry_error=%.17g spin_symmetry_error=%.17g\n",species,orbit_difference,spin_difference)

            # An impulse alone removes every magnetic transport approximation.
            stationary = initial(K)
            half_b = make_bunch(stationary,sp,pc)
            fixed_b = make_bunch(stationary,sp,pc)
            for i in 1:16
                ControlKicks.half_kick!(i,half_b.coords,gyromagnetic_anomaly(sp),gain,2pi*9.1e7,0.,0.,m,pc)
                ControlKicks.potential_kick!(i,fixed_b.coords,gyromagnetic_anomaly(sp),gain,2pi*9.1e7,0.,0.,m,pc,K)
            end
            half_error = maximum(abs,half_b.q[:,2:3])
            fixed_error = maximum(abs,fixed_b.q.-permutedims([1.,0.,0.,0.]))
            @assert half_error > 1e-7
            @assert fixed_error == 0
            @assert half_b.v == fixed_b.v
            @printf("COL11_half_only species=%s max_transverse_q=%.17g with_potential_qerror=%.17g orbital_difference=0\n",species,half_error,fixed_error)

            # Nonzero mechanical momentum checks that the supplied potential does
            # more than force a special zero-velocity branch to return zero.
            local0 = make_bunch(v0,sp,pc); local1 = make_bunch(v1,sp,pc)
            for i in 1:16
                ControlKicks.potential_kick!(i,local0.coords,gyromagnetic_anomaly(sp),gain,2pi*9.1e7,0.,0.,m,pc,K)
                ControlKicks.potential_kick!(i,local1.coords,gyromagnetic_anomaly(sp),gain,2pi*9.1e7,0.,0.,m,pc,K)
            end
            fixed_translation = maximum(abs,local0.q-local1.q)
            @assert fixed_translation < 2e-18
            @printf("corrected_impulse_translation species=%s spin_symmetry_error=%.17g nonzero_q=%.17g\n",species,fixed_translation,maximum(abs,local0.q[:,2:3]))
        end
        println("expected: longitudinal electric spin rotation=0; uniform-field translation preserves spin")
        println("DEFECT REPRODUCED")
    end
    main()

    ```

??? example "Reproducer: COL-14-b.jl"

    [Download COL-14-b.jl](COL-14-b.jl)

    ```julia
    # COL-14: finite active RF length and RF edge (fringe) spin
    #
    # For 250.0 MeV/c protons in a 0.4000 m, 100.0 MHz `SaganCavity` with normalized solenoid strength
    # K = −0.3000, 0 and +0.3000 m⁻¹, accelerating crest, fixed reference energy and finite active
    # length, the script checks two Thomas–BMT oracles: a single RF entrance or exit kick at x = 5.000 mm,
    # y = 0, whose radial electric field restricts the spin rotation axis to y, and the derivative of the
    # transverse spin with respect to voltage at zero voltage through the whole cavity at
    # (x, y) = (5.000, 3.000) mm, from an analytic solution of the linearized Lorentz and BMT equations,
    # for 0 to 256 RF cells. Particles start with canonical momenta equal to the vector potential, so
    # they move longitudinally. A replay of the same upstream kernels that subtracts the vector
    # potential only around the RF calls meets the edge oracle; the difference between public tracking
    # and this replay is the vector-potential term, compared with its analytic value and with the
    # correct derivative. K = 0, the on-axis particle and a standing-wave cavity are controls, and
    # scalar and explicit SIMD tracking are compared.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, LinearAlgebra, Printf
    using BeamTracking: SA
    import BeamTracking as BT
    BLAS.set_num_threads(1)

    const sp = Species("proton")
    const m = massof(sp)
    const a = gyromagnetic_anomaly(sp)
    const P = 250e6                 # reference momentum times c, eV
    const L = 0.4
    const omega = 2pi * 100e6
    const r = 0.005 + 0.003im       # x + iy, m
    const K0 = 0.3                  # normalized solenoid strength, 1/m
    const gamma0 = sqrt(1 + (P / m)^2)
    const beta0 = (P / m) / gamma0
    # Spin-impulse coefficient of a transverse momentum kick from an electric field (BMT):
    # C = (P/mc²) [a + 1/(1 + γ)].
    const C = (P / m) * (a + 1 / (1 + gamma0))

    # Symmetric gauge A⊥ = (−Ky/2, Kx/2); canonical p⊥ = A⊥ makes the mechanical motion longitudinal.
    function bunch(K; radius=r, rows=1)
        v = zeros(rows, 6)
        v[:, 1] .= real(radius); v[:, 3] .= imag(radius)
        v[:, 2] .= -K * imag(radius) / 2
        v[:, 4] .= K * real(radius) / 2
        Bunch(v=v, spin=true, species=sp, p_over_q_ref=P / C_LIGHT)
    end

    function public_run(V, K, n; simd=false, rows=1, radius=r, traveling_wave=true)
        rf = RFCavity(L=L, Ksol=K, voltage=V, rf_frequency=omega / 2pi,
                      zero_phase=PhaseRef.Accelerating, traveling_wave=traveling_wave,
                      tracking_method=SaganCavity(n_cells=n, L_active=L))
        br = Branch([Beamline([Marker()], species_ref=sp, pc_ref=P), Beamline([rf], dE_ref=0.0)])
        b = bunch(K; rows, radius)
        track!(b, br.beamlines[2]; use_explicit_SIMD=simd)
        all(b.state .== BT.STATE_ALIVE) || error("particle lost")
        b
    end

    # RF orbital impulses add to px, py, so converting to mechanical momenta around an RF call leaves
    # the orbital map unchanged and supplies the spin evaluation with the mechanical momentum.
    function rf_call!(fun, b, K, subtract, args...)
        ax = -K * b.v[1, 3] / 2; ay = K * b.v[1, 1] / 2
        subtract && (b.v[1, 2] -= ax; b.v[1, 4] -= ay)
        fun(1, b.coords, args...)
        subtract && (b.v[1, 2] += ax; b.v[1, 4] += ay)
    end

    # Replay of the traveling-wave cavity with active length L from the upstream kernels.
    function replay(V, K, n; subtract, radius=r)
        b = bunch(K; radius)
        drift(ds) = BT.sagan_cavity_outside_drift!(1, b.coords, Val(false), nothing, Val(true), Val(true),
                                                   SA[0], SA[K], SA[0.0], 1, a, m, P, ds)
        edge(e) = rf_call!(BT.sagan_cavity_fringe!, b, K, subtract, a, V / L, omega, 0.0, 0.0, m, P, e)
        kick(dV) = rf_call!(BT.sagan_cavity_kick!, b, K, subtract, a, dV, omega, 0.0, 0.0, m, P)
        edge(1)
        if n == 0
            drift(L / 2); kick(V); drift(L / 2)
        else
            for j in 0:n
                kick(V / (n * (j == 0 || j == n ? 2 : 1)))
                j == n || drift(L / n)
            end
        end
        edge(-1)
        b
    end

    # Transverse spin Sx + iSy of an initially longitudinal unit spin rotated by quaternion q.
    function transverse(b)
        q0, qx, qy, qz = b.q[1, :]
        2 * (q0 * qy + qx * qz) + 2im * (qy * qz - q0 * qx)
    end

    # With u = (ux + iuy)/P₀ the mechanical transverse momentum and w = Sx + iSy, first order in voltage
    # in a uniform solenoid gives u′ = −iKu and w′ = −i(1+a)Kw − i a(γ−1)K u. On crest the model's field
    # is a forward wave synchronous with the particle, whose body forces vanish at this order. The
    # entrance edge field ∫E⊥ds = −(V/L) r/2 acts for the crossing time ds/(βc), so u₀/V = −r/(2βP₀cL);
    # its spin impulse depends on ∫E⊥ds alone (BMT per unit length: the 1/β of dt/ds cancels the β of
    # β × E), w₀/V = −r[a + 1/(1+γ)]/(2mc²L) = βC u₀/V. The exit edge gives −w₀. The longitudinal electric
    # torque vanishes at this order because the unperturbed motion is longitudinal.
    function oracle(K, u0)
        w0 = -r * (a + 1 / (1 + gamma0)) / (2m * L)
        exp(-im * (1 + a) * K * L) * (w0 - (gamma0 - 1) * u0 * expm1(im * a * K * L)) - w0
    end
    physical_derivative(K) = oracle(K, -r / (2beta0 * P * L))
    # The kernels' edge kick is −r V/(2P₀cL), the β = 1 limit of the Lorentz impulse; this oracle is what
    # they give with mechanical momenta, and the mechanical-momentum replay converges to it.
    model_derivative(K) = oracle(K, -r / (2P * L))
    # Canonical momenta equal to A give each energy impulse's spin evaluation a false transverse
    # direction A/P₀: its two full-strength evaluations add, to first order,
    # δ = −iCKr/[P₀c√(1 − K²|r|²/4)] Σⱼ κⱼ exp[−i(1+a)K(L − sⱼ)], with impulse positions sⱼ and voltage
    # weights κⱼ (one central impulse for n = 0, else 1/(2n) at the ends and 1/n inside). One
    # evaluation at the correct strength adds δ/2. The edge spin evaluations add no first-order term.
    function potential_term(K, n)
        s = n == 0 ? [L / 2] : collect(0:n) .* (L / n)
        k = n == 0 ? [1.0] : [j == 0 || j == n ? 1 / (2n) : 1 / n for j in 0:n]
        -im * C * K * r / (P * sqrt(1 - K^2 * abs2(r) / 4)) * sum(k .* exp.(-im * (1 + a) * K .* (L .- s)))
    end
    derivative(run, h) = (transverse(run(h)) - transverse(run(-h))) / (2h)

    println("Julia=", VERSION, " BeamTracking=", pkgversion(BT), " threads=", Threads.nthreads())
    defect = false

    # (1) Single edge kick at y = 0: the mechanical motion stays in the x–s plane and E is along x, so
    # β × E points along y before and after the kick: the quaternion is (cos θ/2, 0, sin θ/2, 0) with
    # θ = −edge · G x C / (2P₀c), edge = +1 at the entrance, G the charge times voltage gradient in V/m.
    for K in (-K0, 0.0, K0), edge in (1, -1), G in (1e6, 5e6)
        b = bunch(K; radius=0.005 + 0im); bm = bunch(K; radius=0.005 + 0im)
        args = (a, G, omega, 0.0, 0.0, m, P, edge)
        BT.sagan_cavity_fringe!(1, b.coords, args...)
        rf_call!(BT.sagan_cavity_fringe!, bm, K, true, args...)
        theta = -edge * G * 0.005 / (2P) * C
        q_expected = [cos(theta / 2), 0.0, sin(theta / 2), 0.0]
        err = maximum(abs, b.q[1, :] - q_expected)
        maximum(abs, bm.q[1, :] - q_expected) < 3e-16 || error("mechanical-momentum replay misses the fringe oracle")
        K == 0 && err > 3e-16 && error("K = 0 fringe control misses the oracle")
        global defect |= err > 1e-12
        @printf("fringe K=%+.4g edge=%+d G=%.4g V/m: qz=%.4g expected 0; quaternion error %.4g (replay with mechanical momenta %.4g)\n",
                K, edge, G, b.q[1, 4], err, maximum(abs, bm.q[1, :] - q_expected))
    end

    # (2) Voltage derivative of the transverse spin through the whole cavity, central step ±100 V.
    for K in (-K0, 0.0, K0), n in (0, 1, 4, 16, 64, 256)
        measured = derivative(v -> public_run(v, K, n), 100.0)
        replayed = derivative(v -> replay(v, K, n; subtract=true), 100.0)
        expected = physical_derivative(K)
        term = measured - replayed
        # The replay's residual is the solenoid spin quadrature of the drift steps; it falls as n grows.
        n >= 64 && abs(replayed - model_derivative(K)) > 3e-18 && error("mechanical-momentum replay misses the model oracle")
        K == 0 && abs(measured - expected) > 2e-20 && error("K = 0 control misses the analytic derivative")
        abs(term - potential_term(K, n)) > 1e-21 && error("vector-potential term misses its analytic value")
        global defect |= K != 0 && abs(term) > 1e-13
        @printf("derivative K=%+.4g n_cells=%d dS/dV=(%.4g, %.4g)/V expected (%.4g, %.4g)/V; vector-potential term %.4g/V (analytic value differs by %.4g/V) = %.4g%% of expected, %.4g%% at single impulse strength; remainder from the kernels' β = 1 edge kick %.4g/V (replay minus its oracle %.4g/V)\n",
                K, n, real(measured), imag(measured), real(expected), imag(expected), abs(term),
                abs(term - potential_term(K, n)), K == 0 ? 0.0 : 100abs(term) / abs(expected),
                K == 0 ? 0.0 : 50abs(term) / abs(expected), abs(model_derivative(K) - expected),
                abs(replayed - model_derivative(K)))
    end
    # The standing-wave cavity adds only the ponderomotive kick, quadratic in voltage.
    sw = derivative(v -> public_run(v, K0, 4; traveling_wave=false), 100.0)
    tw = derivative(v -> public_run(v, K0, 4), 100.0)
    @printf("standing wave K=+0.3 n_cells=4: dS/dV differs from the traveling wave by %.4g/V\n", abs(sw - tw))

    # Magnitude at 1 MV, four cells: final transverse spin with and without the vector potential.
    pub = public_run(1e6, K0, 4)
    mech = replay(1e6, K0, 4; subtract=true)
    @printf("1 MV, 4 cells, K=+0.3: transverse spin %.4g vs %.4g with mechanical momenta, difference %.4g\n",
            abs(transverse(pub)), abs(transverse(mech)), abs(transverse(pub) - transverse(mech)))
    for (K, radius) in ((0.0, r), (K0, 0.0im))
        d = maximum(abs, public_run(1e6, K, 4; radius).q - replay(1e6, K, 4; subtract=true, radius).q)
        d < 3e-15 || error("zero-field or on-axis control differs")
        @printf("control K=%.4g, offset %.4g m: quaternion difference from mechanical-momentum replay %.4g\n", K, abs(radius), d)
    end
    bs = public_run(1e6, K0, 4; rows=16, simd=false)
    bv = public_run(1e6, K0, 4; rows=16, simd=true)
    @printf("16 particles scalar vs explicit SIMD: quaternion difference %.4g\n", maximum(abs, bs.q - bv.q))
    println(defect ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | BeamTracking main (`d8e45fdc25db`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | BeamTracking main (`d8e45fdc25db`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed<br><small class="bb-scope">finite active length and RF edge kicks</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | BeamTracking main (`0bf3585fdc9c`), BeamTracking 0.8.7 pin with SciBmad ae9423d703b4, Julia 1.13.2, CPU, Float64, scalar and explicit SIMD, one thread |

