---
title: "TRK-25: CrabCavity with voltage is tracked as an accelerating RFCavity"
hide:
  - toc
---

# TRK-25 — `CrabCavity` with voltage is tracked as an accelerating `RFCavity`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Discussed in | [[gh:https://github.com/bmad-sim/BeamTracking.jl/issues/221]] |
| Source | [ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl:27–47](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl#L27-L47)<br>[ext/BeamTrackingBeamlinesExt/driftkick_bl.jl:28–48](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl#L28-L48)<br>[src/kernels/rfcavity_kick.jl:119–141](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/rfcavity_kick.jl#L119-L141)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:236–281](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L236-L281)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:207–213](https://github.com/bmad-sim/BeamTracking.jl/blob/65e343f9afda8a208fdfaeb487d615b0ca5a408e/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L207-L213)<br>[:442–443](https://github.com/bmad-sim/BeamTracking.jl/blob/65e343f9afda8a208fdfaeb487d615b0ca5a408e/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L442-L443)<br>[src/element_kinds.jl:54](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element_kinds.jl#L54)<br>[src/rf.jl:25](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L25)<br>[:42](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L42)<br>[docs/src/ring-design/interaction-region.md:67–68](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/ring-design/interaction-region.md#L67-L68)<br>[bmad/doc/elements.tex:1201–1217](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/doc/elements.tex#L1201-L1217)<br>[bmad/low_level/track_a_crab_cavity.f90:84–95](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/low_level/track_a_crab_cavity.f90#L84-L95) |

A `CrabCavity` with nonzero voltage tracks exactly like an `RFCavity` with the same settings under its default `SolenoidKick` method, `DriftKick` and `SaganCavity`: it accelerates and never deflects. The dipole mode of a crab cavity gives an on-axis particle a transverse kick of amplitude A = qV/(P₀c), for charge q, voltage V and reference momentum P₀, and no energy change, as in Bmad's crab-cavity model. For 100.0 GeV/c protons in a 4.000 m, 394.0 MHz, 1.000 MV crab cavity, an on-axis particle receives no kick at any phase instead of A = 1.000×10⁻⁵, and its relative momentum deviation δ rises by 1.000×10⁻⁵ at zero phase instead of staying zero. At zero voltage the element tracks correctly as a drift.

Run `julia TRK-25.jl`.

??? example "Reproducer: TRK-25.jl"

    [Download TRK-25.jl](TRK-25.jl)

    ```julia
    # TRK-25: `CrabCavity` with voltage is tracked as an accelerating `RFCavity`
    #
    # A `CrabCavity` with nonzero voltage tracks exactly like an `RFCavity` with the same settings under
    # its default `SolenoidKick` method, `DriftKick` and `SaganCavity`: it accelerates and never
    # deflects. The dipole mode of a crab cavity gives an on-axis particle a transverse kick of
    # amplitude A = qV/(P₀c), for charge q, voltage V and reference momentum P₀, and no energy change,
    # as in Bmad's crab-cavity model. For 100.0 GeV/c protons in a 4.000 m, 394.0 MHz, 1.000 MV crab
    # cavity, an on-axis particle receives no kick at any phase instead of A = 1.000×10⁻⁵, and its
    # relative momentum deviation δ rises by 1.000×10⁻⁵ at zero phase instead of staying zero. At zero
    # voltage the element tracks correctly as a drift.
    #
    # The script tracks five 100.0 GeV/c protons with offsets x ∈ {0, 1.000 mm} and z ∈ {0, ±10.00 mm}
    # through a `CrabCavity` and an identical `RFCavity` under `SolenoidKick`, `DriftKick` and
    # `SaganCavity` at φ₀ = 0 and π/2 via `BeamTracking.track!`, comparing coordinates bit for bit and
    # against Bmad's thin dipole-mode kick. It also checks an on-axis 2.000 GeV/c proton at z = 10.00 mm
    # and uses a zero-voltage crab cavity, which must track as a drift, as the control.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const proton = Species("proton")
    const pc0 = 100e9            # reference momentum times c [eV]
    const L = 4.0                # cavity length [m]
    const f = 394e6              # RF frequency [Hz]
    const V = 1e6                # voltage [V]
    # Rows (x, px, y, py, z, pz): x in {0, 1 mm}, z in {0, ±10 mm}, zero momenta. Row 1 is on axis.
    const V0 = [0.0   0 0 0  0.0  0;
                0.0   0 0 0  0.01 0;
                0.0   0 0 0 -0.01 0;
                0.001 0 0 0  0.0  0;
                0.001 0 0 0  0.01 0]

    # The cavity follows a Marker: at index 1 of a stand-alone Beamline with a reference energy,
    # `SaganCavity` reads the line's reference-energy increment, which only a Branch defines.
    line(ele; pc=pc0) = Beamline([Marker(), ele]; species_ref=proton, pc_ref=pc)
    function exit_coords(ele; v0=V0, pc=pc0)
        R = pc / (C_LIGHT * chargeof(proton))
        b = Bunch(copy(v0); species=proton, p_over_q_ref=R)
        track!(b, line(ele; pc); use_explicit_SIMD=false)
        @assert all(==(BeamTracking.STATE_ALIVE), b.coords.state)
        return copy(b.coords.v)
    end

    # Bmad's dipole-mode crab cavity (bmad/low_level/track_a_crab_cavity.f90) applies at the centre
    #   Δpx = A sin φ,  ΔE = q V k x cos φ,  A = qV/(P₀c), k = ω/c, φ = φ₀ + ω z/(β c),
    # so Δδ = ΔE/(β P₀c) to first order. The energy change vanishes on axis (E_z ∝ x for the dipole
    # mode; Panofsky–Wenzel ties the z-dependent transverse kick to the transverse gradient of ΔE).
    # With zero initial momenta the half-length drifts leave x and z unchanged.
    const beta = pc0 / hypot(pc0, massof(proton))
    const A = chargeof(proton) * V / pc0
    const k = 2pi * f / C_LIGHT
    dipole(x, z, phi0) = (phi = phi0 + k * z / beta;
                          (A * sin(phi), A * k * x * cos(phi) / beta))

    samebits(a, b) = reinterpret(UInt64, vec(a)) == reinterpret(UInt64, vec(b))

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)
        @printf("proton P0c=%.4g eV, L=%g m, f=%.4g Hz, V=%.4g V: A=qV/(P0c)=%.4e, beta=%.10f\n",
                pc0, L, f, V, A, beta)
        all_identical = true
        worst_amplitude = 0.0
        worst_onaxis_delta = 0.0
        for (name, method) in (("SolenoidKick (default)", nothing), ("DriftKick", DriftKick()),
                               ("SaganCavity", SaganCavity()))
            opts = isnothing(method) ? (;) : (; tracking_method=method)
            onaxis_px = Float64[]
            for phi0 in (0.0, pi/2)
                crab = CrabCavity(; L, rf_frequency=f, voltage=V, phi0, opts...)
                @assert crab.is_crabcavity
                rf = RFCavity(; L, rf_frequency=f, voltage=V, phi0, opts...)
                vc, vr = exit_coords(crab), exit_coords(rf)
                identical = samebits(vc, vr)
                all_identical &= identical
                @printf("%s phi0=%.4f: CrabCavity and RFCavity coordinates bitwise identical = %s\n",
                        name, phi0, identical)
                for i in axes(V0, 1)
                    x, z = V0[i, 1], V0[i, 5]
                    dpx_exp, dd_exp = dipole(x, z, phi0)
                    @printf("  x=%+.3f mm z=%+.1f mm: dpx observed %+.4e expected %+.4e; ddelta observed %+.4e expected %+.4e\n",
                            1e3x, 1e3z, vc[i, 2], dpx_exp, vc[i, 6], dd_exp)
                end
                push!(onaxis_px, vc[1, 2])
                worst_onaxis_delta = max(worst_onaxis_delta, abs(vc[1, 6]))
            end
            # Any constant phase origin c gives on-axis kicks A sin(c) and A cos(c) at φ₀ = 0 and π/2,
            # so their quadrature sum is A whatever the origin.
            amplitude = hypot(onaxis_px...)
            worst_amplitude = max(worst_amplitude, amplitude)
            @printf("%s: on-axis kick amplitude over both phases observed %.4e expected %.4e\n",
                    name, amplitude, A)
        end
        @printf("ON_AXIS max |ddelta| observed %.4e expected 0 (no energy change on axis)\n", worst_onaxis_delta)

        # Probe-suite case: on-axis 2.000 GeV/c proton at z = 10.00 mm, phi0 = 0.
        v_probe = [0.0 0.0 0.0 0.0 0.01 0.0]
        vc2 = exit_coords(CrabCavity(; L, rf_frequency=f, voltage=V); v0=v_probe, pc=2e9)
        vr2 = exit_coords(RFCavity(; L, rf_frequency=f, voltage=V); v0=v_probe, pc=2e9)
        @printf("PROBE P0c=2.000e9 eV z=+10.0 mm: CrabCavity ddelta=%+.4e (bitwise identical to RFCavity = %s)\n",
                vc2[1, 6], samebits(vc2, vr2))

        # Control: at zero voltage the cavity must be a drift of length L.
        drift = exit_coords(Drift(; L))
        control = true
        for (name, method) in (("SolenoidKick (default)", nothing), ("DriftKick", DriftKick()))
            opts = isnothing(method) ? (;) : (; tracking_method=method)
            v = exit_coords(CrabCavity(; L, rf_frequency=f, voltage=0.0, opts...))
            err = maximum(abs, v .- drift)
            control &= err <= 1e-15
            @printf("CONTROL %s voltage=0: max |crab - Drift(L)| = %.3e\n", name, err)
        end

        reproduced = all_identical && samebits(vc2, vr2) && worst_amplitude < 1e-3A && worst_onaxis_delta > 0.5A
        println(control && reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

