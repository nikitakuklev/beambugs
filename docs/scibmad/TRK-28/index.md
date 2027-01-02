---
title: "TRK-28: SaganCavity rejects a cavity whose RF is off"
hide:
  - toc
---

# TRK-28 — `SaganCavity` rejects a cavity whose RF is off

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:43](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L43)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:165](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L165)<br>[:182](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L182)<br>[src/rf.jl:152](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/rf.jl#L152)<br>[:231](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L231)<br>[ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl:14–19](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl#L14-L19)<br>[ext/BeamTrackingBeamlinesExt/driftkick_bl.jl:15–20](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/driftkick_bl.jl#L15-L20)<br>[julia/src/track.jl:20–21](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/track.jl#L20-L21)<br>[:354–355](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/track.jl#L354-L355)<br>[julia/src/twiss/twiss.jl:90–91](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss.jl#L90-L91)<br>[:113–114](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss.jl#L113-L114)<br>[julia/test/runtests.jl:547–552](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/test/runtests.jl#L547-L552)<br>[Beamlines src/tracking_methods.jl:111–119](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/tracking_methods.jl#L111-L119)<br>[docs/src/sagancavity-tracking.md](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-tracking.md#L1-L58) |

Tracking an `RFCavity` that uses the `SaganCavity` method raises "SaganCavity Tracking through element … without RFParams is undefined" whenever its RF is off: at zero voltage, with `rf_on=false` in `track` or `twiss`, or with `RFParams` in the element's `ignore_params`. The documented `rf_on=false` option ignores the RF parameters of every cavity, and under `SolenoidKick` and `DriftKick` the same cavity then tracks as a field-free drift, agreeing with the analytic drift map to roundoff. A ring containing such a cavity therefore cannot compute the coasting-beam tunes or chromaticity, which the `twiss` documentation says require `rf_on=false`. With its RF on, the cavity tracks normally.

Run `julia TRK-28.jl`.

??? example "Reproducer: TRK-28.jl"

    [Download TRK-28.jl](TRK-28.jl)

    ```julia
    # TRK-28: `SaganCavity` rejects a cavity whose RF is off
    #
    # Tracking an `RFCavity` that uses the `SaganCavity` method raises "SaganCavity Tracking through
    # element … without RFParams is undefined" whenever its RF is off: at zero voltage, with
    # `rf_on=false` in `track` or `twiss`, or with `RFParams` in the element's `ignore_params`. The
    # documented `rf_on=false` option ignores the RF parameters of every cavity, and under
    # `SolenoidKick` and `DriftKick` the same cavity then tracks as a field-free drift, agreeing with
    # the analytic drift map to roundoff. A ring containing such a cavity therefore cannot compute the
    # coasting-beam tunes or chromaticity, which the `twiss` documentation says require `rf_on=false`.
    # With its RF on, the cavity tracks normally.
    #
    # The script uses `BeamTracking.track!` directly to place a 0.5000 m `RFCavity` after a 1.000 m
    # drift in a 5.000 GeV electron line and tracks one particle with the cavity at zero voltage, with
    # `track!(...; rf_on=false)` at 1.000 MV, with `RFParams` in `ignore_params`, and at zero voltage
    # with a superimposed quadrupole (`Kn1 = 0.1000 m⁻²`), under `SaganCavity()` (`n_cells = -1`),
    # `SaganCavity(n_cells=0)`, `SaganCavity(L_active=0.0)`, `SolenoidKick()` and `DriftKick()`. It
    # compares each field-free RF-off result with the analytic drift map over 1.500 m, checks a
    # 20-cell FODO ring containing the cavity with `rf_on=false` against the same ring with the cavity
    # replaced by a drift, and checks a linac `Branch` cavity with `dE_ref = 1.000 MeV` and
    # `rf_on=false`. Tracking the `SaganCavity` with RF on is the control.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const electron = Species("electron")
    const E_ref = 5e9       # total reference energy [eV]
    const Lc = 0.5          # cavity length [m]
    const Ld = 1.0          # drift before the cavity [m]
    const v_in = [1e-3 2e-4 -5e-4 1e-4 2e-3 1e-3]   # x px y py z pz

    cavity(tm; voltage, kw...) = RFCavity(; L=Lc, voltage=voltage, rf_frequency=5e8,
                                          zero_phase=PhaseRef.AboveTransition,
                                          tracking_method=tm, kw...)
    line(ele) = Beamline([Drift(L=Ld), ele]; E_ref=E_ref, species_ref=electron)

    const p_over_q_ref0 = Beamline([Marker()]; E_ref=E_ref, species_ref=electron).p_over_q_ref

    function exit_coords(target; kw...)
        b = Bunch(copy(v_in); species=electron, p_over_q_ref=p_over_q_ref0)
        for bl in (target isa Beamline ? (target,) : target.beamlines)
            track!(b, bl; kw...)
        end
        @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
        return vec(copy(b.coords.v))
    end

    # Field-free drift of length s in (x, px, y, py, z, pz) with pz = δ = P/P₀ − 1 and z = −βc(t − t₀):
    # x += s px/ps, y += s py/ps, z += s (β/β₀ − (1+δ)/ps), ps = √((1+δ)² − px² − py²).
    function drift_map(v, s)
        x, px, y, py, z, d = v
        m = Float64(massof(electron))
        P0 = sqrt(E_ref^2 - m^2)
        ps = sqrt((1 + d)^2 - px^2 - py^2)
        beta0 = P0 / E_ref
        beta = (1 + d) * P0 / hypot((1 + d) * P0, m)
        return [x + s * px / ps, px, y + s * py / ps, py, z + s * (beta / beta0 - (1 + d) / ps), d]
    end

    function attempt(f)
        try
            return f()
        catch err
            return String(first(split(sprint(showerror, err), '\n')))
        end
    end

    function ring(cell_end)
        qf, qd, d = Quadrupole(L=0.5, Kn1=0.36), Quadrupole(L=0.5, Kn1=-0.36), Drift(L=1.0)
        b = SBend(L=2.0, g_ref=2pi/40/2.0, Kn0=2pi/40/2.0)
        elements = Any[]
        for _ in 1:20
            append!(elements, [qf, d, b, d, qd, d, b, d])
        end
        push!(elements, cell_end)
        return Beamline(elements; E_ref=E_ref, species_ref=electron)
    end

    function linac_branch(tm)
        return Branch([Beamline([Marker()]; E_ref=E_ref, species_ref=electron),
                       Beamline([cavity(tm; voltage=1e6, dE_ref=1e6)])])
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking),
                ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)
        expected = drift_map(vec(v_in), Ld + Lc)
        sagan_methods = (("SaganCavity()", SaganCavity()),
                         ("SaganCavity(n_cells=0)", SaganCavity(n_cells=0)),
                         ("SaganCavity(L_active=0.0)", SaganCavity(L_active=0.0)))
        other_methods = (("SolenoidKick()", SolenoidKick()),
                         ("DriftKick()", DriftKick()))
        all_methods = (sagan_methods..., other_methods...)

        sagan_rejects = true
        others_drift = true
        drift_cases = (
            ("voltage=0", tm -> exit_coords(line(cavity(tm; voltage=0.0)))),
            ("voltage=1 MV, rf_on=false", tm -> exit_coords(line(cavity(tm; voltage=1e6)); rf_on=false)),
            ("voltage=1 MV, ignore_params=[RFParams]",
             tm -> (c = cavity(tm; voltage=1e6); push!(c.ignore_params, RFParams); exit_coords(line(c)))),
        )
        for (label, run) in drift_cases
            for (name, tm) in all_methods
                r = attempt(() -> run(tm))
                if r isa String
                    println("$label $name: ERROR $r")
                    sagan_rejects &= tm isa SaganCavity && occursin("without RFParams is undefined", r)
                    others_drift &= tm isa SaganCavity
                else
                    err = maximum(abs, r .- expected)
                    @printf("%s %s: max |v - analytic drift| = %.3e\n", label, name, err)
                    sagan_rejects &= !(tm isa SaganCavity)
                    others_drift &= err <= 1e-15
                end
            end
        end

        # Zero-voltage cavity with a superimposed quadrupole (Kn1 = 0.1 m^-2): SaganCavity still rejects,
        # while SolenoidKick and DriftKick match a pure quadrupole under the same method.
        quad_ok = true
        for (name, tm) in all_methods
            r = attempt(() -> exit_coords(line(cavity(tm; voltage=0.0, Kn1=0.1))))
            if r isa String
                println("voltage=0, Kn1=0.1 $name: ERROR $r")
                sagan_rejects &= tm isa SaganCavity && occursin("without RFParams is undefined", r)
                quad_ok &= tm isa SaganCavity
            else
                ref_q = exit_coords(line(Quadrupole(L=Lc, Kn1=0.1, tracking_method=tm)))
                err_q = maximum(abs, r .- ref_q)
                err_d = maximum(abs, r .- expected)
                @printf("voltage=0, Kn1=0.1 %s: max |v - Quadrupole| = %.3e (max |v - drift| = %.3e)\n",
                        name, err_q, err_d)
                sagan_rejects &= !(tm isa SaganCavity)
                quad_ok &= err_q <= 1e-15 && err_d > 1e-5
            end
        end

        # 20-cell FODO ring with rf_on=false: SaganCavity rejects; SolenoidKick and DriftKick match
        # the same ring with the cavity replaced by a 0.5000 m drift.
        v_ring_drift = exit_coords(ring(Drift(L=Lc)); rf_on=false)
        ring_ok = true
        for (name, tm) in all_methods
            r = attempt(() -> exit_coords(ring(cavity(tm; voltage=1e6)); rf_on=false))
            if r isa String
                println("FODO ring rf_on=false $name: ERROR $r")
                sagan_rejects &= tm isa SaganCavity && occursin("without RFParams is undefined", r)
                ring_ok &= tm isa SaganCavity
            else
                err = maximum(abs, r .- v_ring_drift)
                @printf("FODO ring rf_on=false %s: max |v - drift ring| = %.3e\n", name, err)
                sagan_rejects &= !(tm isa SaganCavity)
                ring_ok &= err <= 1e-15
            end
        end

        # Linac cavity with dE_ref = 1.000 MeV in a Branch with rf_on=false: SaganCavity rejects.
        for (name, tm) in sagan_methods
            r = attempt(() -> exit_coords(linac_branch(tm); rf_on=false))
            println("dE_ref=1 MeV, rf_on=false $name: ", r isa String ? "ERROR $r" : "unexpected success")
            sagan_rejects &= r isa String && occursin("without RFParams is undefined", r)
        end

        # Control: with RF on, the SaganCavity tracks and agrees with SolenoidKick on the energy gain.
        on = Dict(name => attempt(() -> exit_coords(line(cavity(tm; voltage=1e6))))
                  for (name, tm) in (("SaganCavity()", SaganCavity()), ("SolenoidKick()", SolenoidKick())))
        control = !(on["SaganCavity()"] isa String) &&
                  !(on["SolenoidKick()"] isa String) &&
                  isapprox(on["SaganCavity()"][6], on["SolenoidKick()"][6]; rtol=1e-5)
        @printf("CONTROL rf on, voltage=1 MV: pz SaganCavity %s, SolenoidKick %s\n",
                on["SaganCavity()"] isa String ? on["SaganCavity()"] : @sprintf("%.6e", on["SaganCavity()"][6]),
                on["SolenoidKick()"] isa String ? on["SolenoidKick()"] : @sprintf("%.6e", on["SolenoidKick()"][6]))

        println(sagan_rejects && others_drift && quad_ok && ring_ok && control ?
                "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

