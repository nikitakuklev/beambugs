---
title: "COL-03: SaganCavity fluctuations with multipoles throw MethodError"
hide:
  - toc
---

# COL-03 — SaganCavity fluctuations with multipoles throw `MethodError`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-05 on BeamTracking release [v0.10.4](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.10.4) (`6a11a33`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`BeamTracking.jl/src/kernels/sagan_cavity.jl:328-337`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/sagan_cavity.jl#L328-L337)<br>[`Beamlines.jl/src/universal.jl:19-20`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/universal.jl#L19-L20)<br>[`SciBmad.jl/docs/src/sagancavity-tracking.md:18-19`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/sagancavity-tracking.md#L18-L19)<br>[`sagan_cavity.jl:186-201`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/sagan_cavity.jl#L186-L201)<br>[`radiation.jl:242`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/radiation.jl#L242)<br>[`elsep.jl:115`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/elsep.jl#L115)<br>[`implicit.jl:765`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/implicit.jl#L765) |

Tracking a finite-length `SaganCavity` that carries magnetic multipoles with radiation fluctuations switched on raises `MethodError` instead of applying the random radiation kicks. The cavity's radiation helper calls `stochastic_radiation!` without the longitudinal-position and backend arguments that its multipole method requires. A 1.000 m two-cell cavity with normalized quadrupole strength `Kn1` = 0.05000 m⁻² tracks with fluctuations off and fails with them on, while the same call executes once the two missing arguments and a nonzero kick length are supplied. Source inspection extends the failure to cavities with a solenoid field and shows that pure-RF and zero-length cavities never reach this helper.

Run `julia COL-03.jl`.

??? example "Reproducer: COL-03.jl"

    [Download COL-03.jl](COL-03.jl)

    ```julia
    # COL-03: SaganCavity fluctuations with multipoles throw `MethodError`
    #
    # Tracking a finite-length `SaganCavity` that carries magnetic multipoles with radiation
    # fluctuations switched on raises `MethodError` instead of applying the random radiation kicks.
    # The cavity's radiation helper calls `stochastic_radiation!` without the longitudinal-position and
    # backend arguments that its multipole method requires. A 1.000 m two-cell cavity with normalized
    # quadrupole strength `Kn1` = 0.05000 m⁻² tracks with fluctuations off and fails with them on, while
    # the same call executes once the two missing arguments and a nonzero kick length are supplied.
    # Source inspection extends the failure to cavities with a solenoid field and shows that pure-RF and
    # zero-length cavities never reach this helper.
    #
    # The script tracks one electron through a 1 m `RFCavity` with `Kn1` = 0.05 m⁻² using
    # `SaganCavity(n_cells=2)` with radiation damping on, first with fluctuations off (a control that
    # must track) and then with them on, and reports the `MethodError`. It takes the failing call's
    # arguments from the error, checks that no method accepts them, inserts the missing position `s` and
    # backend after the coordinates, and executes that call with a fixed random seed and a 0.25 m
    # length. Because the arguments come from the error, the check stays valid if the helper's argument
    # list changes.
    using SciBmad, Random
    const BT = SciBmad.BeamTracking

    sp = Species("electron"); E0 = 1e9
    for fl in (false, true)
        m = Marker(E_ref = E0, species_ref = sp)
        # Up to BeamTracking 0.9 the radiation switches belong to the `SaganCavity` tracking method; from
        # BeamTracking 0.10 on they are element properties.
        kw = hasfield(SaganCavity, :radiation_fluctuations_on) ?
             (tracking_method = SaganCavity(n_cells = 2, radiation_damping_on = true, radiation_fluctuations_on = fl),) :
             (tracking_method = SaganCavity(n_cells = 2), rad_damping = true, rad_fluctuations = fl)
        c = RFCavity(; L = 1.0, voltage = 1e6, rf_frequency = 5e8, dE_ref = 0.0, Kn1 = 0.05, kw...)
        br = Branch([m, c])                      # same construction as BeamTracking's Sagan tests
        cav = br.beamlines[2].line[1]
        b = Bunch(v = [1e-3 0.0 1e-3 0.0 0.0 0.0], species = sp, p_over_q_ref = SciBmad.Beamlines.E_to_R(sp, E0))
        try
            BT.track!(b, cav)
            println("fluctuations=", fl, ": tracked, v = ", vec(b.coords.v))
        catch err
            msg = first(split(sprint(showerror, err), '\n'))
            println("fluctuations=", fl, ": ", typeof(err), ": ", msg[1:min(end, 70)], " ...")
            st = stacktrace(catch_backtrace())
            k = findfirst(f -> occursin("sagan_cavity.jl", string(f.file)), st)
            println("  thrown from ", st[k].func, " at ", basename(string(st[k].file)), ":", st[k].line)
            global failed = err
        end
    end
    if @isdefined(failed) && failed isa MethodError
        # The helper calls stochastic_radiation! without the `s` and `backend` arguments that the only
        # multipole method takes after the coordinates: 11 arguments against 13 before the radiation
        # rotation arguments were added, 12 against 14 after.
        call = failed.args                       # arguments of the failing call in multipole_kick_with_rad!
        println("applicable(stochastic_radiation!, ", length(call), "-argument call used by multipole_kick_with_rad!) = ",
                applicable(BT.stochastic_radiation!, call...))
        # Independent recheck: the same helper arguments with s and backend inserted after the coordinates. The
        # failing call passes a zero length for this cavity, which would make the kick vanish, so the control
        # uses a 0.25 m length.
        c = Bunch(v = [1e-3 0.0 1e-3 0.0 0.0 0.0]).coords
        args = (call[1], c, 0.0, BT.CPU(), call[3:end-1]..., 0.25)
        println("recheck: applicable with (s, backend) inserted = ", applicable(BT.stochastic_radiation!, args...))
        Random.seed!(1)
        BT.stochastic_radiation!(args...); println("recheck: ", length(args), "-argument call executes, dpz = ", c.v[1, 6])
    end
    println(@isdefined(failed) && failed isa MethodError ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), source, Julia 1.13.2, CPU, Float64, serial |

