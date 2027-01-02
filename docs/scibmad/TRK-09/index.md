---
title: "TRK-09: SaganCavity with voltage but no frequency returns NaN coordinates"
hide:
  - toc
---

# TRK-09 — `SaganCavity` with voltage but no frequency returns NaN coordinates

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/411]], fix |
| Source | [src/rf.jl:152](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L152)<br>[src/rf.jl:27–30](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L27-L30)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:337–345](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L337-L345)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:223](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L223)<br>[src/kernels/sagan_cavity.jl:215–216](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L215-L216)<br>[src/kernels/sagan_cavity.jl:279–280](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L279-L280)<br>[src/kernels/sagan_cavity.jl:232](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L232)<br>[ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl:34–35](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl#L34-L35)<br>[ext/BeamTrackingBeamlinesExt/driftkick_bl.jl:35–36](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl#L35-L36)<br>[src/kernels/rfcavity_kick.jl:125–128](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/rfcavity_kick.jl#L125-L128) |

Tracking an active `RFCavity` with nonzero voltage and an omitted or zero frequency (`rf_frequency = 0` or `harmon = 0`) under `SaganCavity` returns NaN coordinates without raising an error. Such a cavity must either model the zero-frequency limit or reject the input; instead the builder divides the phase by the zero angular frequency, yielding NaN in the kicks. For a 1.000 m, 1.000 MV cavity and a proton at reference momentum p₀c = 2mc², twice its rest energy, thick and `L_active = 0` tracking return NaN with `STATE_LOST`, whereas `L = 0` returns `STATE_ALIVE` with NaN in longitudinal position z and relative momentum offset δ. `SolenoidKick` and `DriftKick` track the same zero-frequency cavity as a finite DC accelerator, and nonzero-frequency `SaganCavity` tracking remains finite and alive.

Run `julia TRK-09.jl`.

??? example "Reproducer: TRK-09.jl"

    [Download TRK-09.jl](TRK-09.jl)

    ```julia
    # TRK-09: `SaganCavity` with voltage but no frequency returns NaN coordinates
    #
    # Tracking an active `RFCavity` with nonzero voltage and an omitted or zero frequency (`rf_frequency = 0`
    # or `harmon = 0`) under `SaganCavity` returns NaN coordinates without raising an error. Such a cavity
    # must either model the zero-frequency limit or reject the input; instead the builder divides the phase
    # by the zero angular frequency, yielding NaN in the kicks. For a 1.000 m, 1.000 MV cavity and a proton
    # at reference momentum p₀c = 2mc², twice its rest energy, thick and `L_active = 0` tracking return NaN
    # with `STATE_LOST`, whereas `L = 0` returns `STATE_ALIVE` with NaN in longitudinal position z and
    # relative momentum offset δ. `SolenoidKick` and `DriftKick` track the same zero-frequency cavity as a
    # finite DC accelerator, and nonzero-frequency `SaganCavity` tracking remains finite and alive.
    #
    # The script tracks one proton at p₀c = 2mc² through a 1.000 m, 1.000 MV `RFCavity` with omitted
    # frequency, `rf_frequency = 0`, and `harmon = 0` under `SaganCavity` across thick (`n_cells = -1` and
    # `4`), `L_active = 0`, and `L = 0` configurations. Controls compare zero-frequency `SolenoidKick` and
    # `DriftKick` and a 1.000 × 10⁻⁴ Hz `SaganCavity` against the exact relativistic DC energy gain, and a
    # helper recheck evaluates `rf_omega_calc` and `rf_phi0_calc / rf_omega` directly.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const sp = Species("proton")
    const m_p = massof(sp)
    const pc = 2 * m_p
    const R_p = pc / C_LIGHT
    const volt = 1e6
    const v_in = [0.001 0.0 0.0 0.0 0.001 0.0]

    # Exact on-crest relativistic DC momentum gain for a particle with px = py = 0, delta = 0.
    const E0 = hypot(pc, m_p)
    const delta_dc = (sqrt((E0 + volt)^2 - m_p^2) - pc) / pc

    function run_case(ele; branch = false, simd = false)
        if branch
            br = Branch([Beamline([Marker()], species_ref = sp, pc_ref = pc),
                         Beamline([ele], dE_ref = 0.0)])
            bl = br.beamlines[2]
        else
            bl = Beamline([ele], species_ref = sp, pc_ref = pc)
        end
        b = Bunch(copy(v_in), species = sp, p_over_q_ref = R_p)
        try
            track!(b, bl; use_explicit_SIMD = simd)
            return copy(vec(b.coords.v)), Int(b.coords.state[1]), nothing
        catch err
            return nothing, nothing, sprint(showerror, err)
        end
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)
        @printf("Analytic on-crest DC delta: %+.6e\n", delta_dc)

        controls = true
        for (label, ele, branch) in (
            ("CONTROL SolenoidKick omitted freq", RFCavity(L = 1.0, voltage = volt), false),
            ("CONTROL DriftKick omitted freq", RFCavity(L = 1.0, voltage = volt, tracking_method = DriftKick()), false),
            ("CONTROL SolenoidKick rf_frequency=0", RFCavity(L = 1.0, voltage = volt, rf_frequency = 0.0), false),
            ("CONTROL SaganCavity() rf_frequency=1e-4 Hz",
                RFCavity(L = 1.0, voltage = volt, rf_frequency = 1e-4, tracking_method = SaganCavity()), true),
            ("CONTROL SaganCavity L=0 rf_frequency=1e-4 Hz",
                RFCavity(L = 0.0, voltage = volt, rf_frequency = 1e-4, tracking_method = SaganCavity()), true),
        )
            v, st, err = run_case(ele; branch)
            ok = isnothing(err) && st == Int(BeamTracking.STATE_ALIVE) && all(isfinite, v) && abs(v[6] - delta_dc) < 1e-12
            controls &= ok
            if isnothing(err)
                @printf("%-46s: state=%d delta=%+.6e |delta-dc|=%.3e ok=%s\n",
                        label, st, v[6], abs(v[6] - delta_dc), ok)
            else
                println(rpad(label, 46), ": raised ", err)
            end
        end

        reproduced = true
        for (label, ele, expect_state) in (
            ("SaganCavity() omitted freq",
                RFCavity(L = 1.0, voltage = volt, tracking_method = SaganCavity()), Int(BeamTracking.STATE_LOST)),
            ("SaganCavity(n_cells=4) omitted freq",
                RFCavity(L = 1.0, voltage = volt, tracking_method = SaganCavity(n_cells = 4)), Int(BeamTracking.STATE_LOST)),
            ("SaganCavity() rf_frequency=0",
                RFCavity(L = 1.0, voltage = volt, rf_frequency = 0.0, tracking_method = SaganCavity()), Int(BeamTracking.STATE_LOST)),
            ("SaganCavity() harmon=0",
                RFCavity(L = 1.0, voltage = volt, harmon = 0.0, tracking_method = SaganCavity()), Int(BeamTracking.STATE_LOST)),
            ("SaganCavity(n_cells=0, L_active=0) omitted",
                RFCavity(L = 1.0, voltage = volt, tracking_method = SaganCavity(n_cells = 0, L_active = 0.0)), Int(BeamTracking.STATE_LOST)),
            ("SaganCavity() L=0 omitted freq",
                RFCavity(L = 0.0, voltage = volt, tracking_method = SaganCavity()), Int(BeamTracking.STATE_ALIVE)),
            ("SaganCavity() L=0 rf_frequency=0",
                RFCavity(L = 0.0, voltage = volt, rf_frequency = 0.0, tracking_method = SaganCavity()), Int(BeamTracking.STATE_ALIVE)),
        )
            @assert ele.tracking_method isa SaganCavity
            v, st, err = run_case(ele; branch = true)
            bad = isnothing(err) && any(isnan, v) && st == expect_state
            reproduced &= bad
            if isnothing(err)
                println(rpad(label, 46), ": state=", st, " v=", v, " has_nan=", any(isnan, v))
            else
                println(rpad(label, 46), ": raised ", err)
            end
        end

        # Independent recheck: the builder's phase-clock helpers for an omitted frequency.
        EXT = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)
        rp = RFCavity(L = 1.0, voltage = volt).RFParams
        om = EXT.rf_omega_calc(rp, nothing, nothing)
        phi_p = EXT.rf_phi0_calc(rp, sp)
        phi_e = EXT.rf_phi0_calc(rp, Species("electron"))
        println("recheck: isactive=", Beamlines.isactive(rp), ", rate_meaning=", rp.rate_meaning,
                ", omega=", om, ", t_phi0(proton)=", phi_p / om,
                ", t_phi0(electron)=", phi_e / om, ", omega*t_phi0(electron)=", om * (phi_e / om))

        println(controls && reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources (Beamlines 0.11.0 35fe0162c72d), Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources (Beamlines 0.11.0 35fe0162c72d), Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | BeamTracking 0.8.7 (`d8e45fdc25db`), source (SciBmad 5f0fb83ac889, BeamTracking d8e45fdc25db, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, one thread |

