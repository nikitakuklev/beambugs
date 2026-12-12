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
| Last reproduced | 2026-12-05 on BeamTracking release [v0.10.4](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.10.4) (`6a11a33`) |
| Source | [`ext/BeamTrackingBeamlinesExt/general_bl.jl:3–25`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L3-L25)<br>[`src/utils/beam_statistics.jl:16–23`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/utils/beam_statistics.jl#L16-L23)<br>[`general_bl.jl:52–54`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/general_bl.jl#L52-L54)<br>[`src/kernels/ibs_kick.jl:5`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/ibs_kick.jl#L5)<br>[`unpack_bl.jl:263`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L263)<br>[`unpack_bl.jl:172`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L172)<br>[`julia/src/twiss/twiss.jl:317–318`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L317-L318)<br>[`twiss.jl:592–593`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/twiss/twiss.jl#L592-L593)<br>[`julia/src/closed_orbit.jl:158–163`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/closed_orbit.jl#L158-L163)<br>[`closed_orbit.jl:104–107`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/closed_orbit.jl#L104-L107)<br>[`docs/src/collective.md:38–49`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/collective.md#L38-L49) |

Selecting an intrabeam-scattering (IBS) model on a positive-length element makes `find_closed_orbit` and `twiss` on the lattice throw `SingularException`. Both track a single particle, whose coordinate covariance is singular, and the IBS statistics invert that covariance. Closed-orbit and Twiss calculations follow single particles and must return the IBS-free result, as they do when the element's `ignore_params` excludes `IBSParams`. For a 16-cell electron FODO ring at 250.0 MeV/c with IBS on one 0.5000 m drift, both calls fail for the combined and damping-only models instead of returning the zero orbit and the tunes 2.241 and 1.142, which independent linear transfer matrices confirm. IBS on a zero-length element leaves both calls unchanged.

Run `julia COL-21.jl`.

??? example "Reproducer: COL-21.jl"

    [Download COL-21.jl](COL-21.jl)

    ```julia
    # COL-21: IBS on an element makes `find_closed_orbit` and `twiss` fail
    #
    # Selecting an intrabeam-scattering (IBS) model on a positive-length element makes `find_closed_orbit` and `twiss` on the lattice throw `SingularException`. Both track a single particle, whose coordinate covariance is singular, and the IBS statistics invert that covariance. Closed-orbit and Twiss calculations follow single particles and must return the IBS-free result, as they do when the element's `ignore_params` excludes `IBSParams`. For a 16-cell electron FODO ring at 250.0 MeV/c with IBS on one 0.5000 m drift, both calls fail for the combined and damping-only models instead of returning the zero orbit and the tunes 2.241 and 1.142, which independent linear transfer matrices confirm. IBS on a zero-length element leaves both calls unchanged.
    #
    # The script builds the ring with IBS on its first drift and runs `find_closed_orbit` and `twiss` with no IBS, with each active model, with the active drift excluding `IBSParams` through `ignore_params`, and with the model on a zero-length marker instead. It compares the tunes of the IBS-free ring with those of hard-edge 2×2 transfer matrices, and requires the excluded and zero-length cases to give the IBS-free results exactly.
    using SciBmad
    import BeamTracking
    using LinearAlgebra, Printf

    BLAS.set_num_threads(1)
    Threads.nthreads() == 1 || error("Run with JULIA_NUM_THREADS=1")

    const NCELL = 16
    const LD, LQ, LB = 0.50, 0.28, 0.85
    const KF, KD = 1.40, -1.26
    const ANGLE = pi / 16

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
        line = [marker, entrance, qf, b, d, qd, b]
        for _ in 2:NCELL
            append!(line, [d, qf, b, d, qd, b])
        end
        return Beamline(line; species_ref=Species("electron"), pc_ref=250e6)
    end

    # Hard-edge paraxial transfer matrices: a quadrupole of strength k, and a sector bend focusing with
    # k = (angle/L)^2 horizontally and not vertically. The cell tune is acos(tr(M)/2)/(2pi).
    function transfer(k, len)
        k == 0 && return [1.0 len; 0.0 1.0]
        t = sqrt(abs(k)) * len
        c, s = k > 0 ? (cos(t), sin(t)) : (cosh(t), sinh(t))
        return [c s/sqrt(abs(k)); -k*s/sqrt(abs(k)) c]
    end
    function matrix_tune(plane)
        kb = plane == 1 ? (ANGLE / LB)^2 : 0.0
        sgn = plane == 1 ? 1 : -1
        m = Matrix{Float64}(I, 2, 2)
        for (k, len) in ((0.0, LD), (sgn * KF, LQ), (kb, LB), (0.0, LD), (sgn * KD, LQ), (kb, LB))
            m = transfer(k, len) * m
        end
        return NCELL * acos(tr(m) / 2) / (2pi)
    end

    function optics(bl)
        out = Dict{String,Any}()
        for (op, f) in (("find_closed_orbit", () -> vec(find_closed_orbit(bl).v0)),
                        ("twiss", () -> (tw = twiss(bl); (tw.q1, tw.q2))))
            out[op] = try
                f()
            catch err
                err
            end
        end
        return out
    end
    function describe(x::Exception)
        msg = first(split(sprint(showerror, x), '\n'))
        name = string(nameof(typeof(x)))
        return startswith(msg, name) ? msg : string(name, ": ", msg)
    end
    describe(x) = string(x)

    function main()
        @printf("ENV Julia=%s SciBmad=%s BeamTracking=%s Beamlines=%s threads=%d\n", VERSION,
                pkgversion(SciBmad), pkgversion(BeamTracking), pkgversion(SciBmad.Beamlines), Threads.nthreads())
        q_ref = (matrix_tune(1), matrix_tune(2))
        control = optics(ring(IBSModel.None))
        any(x -> x isa Exception, values(control)) && error("IBS-free optics failed: $control")
        maximum(abs, control["twiss"] .- q_ref) < 1e-9 && all(iszero, control["find_closed_orbit"]) ||
            error("IBS-free optics differ from the transfer-matrix reference")
        for op in ("find_closed_orbit", "twiss")
            expected = op == "twiss" ? q_ref : zeros(6)
            println("CONTROL model=None op=$op observed=", describe(control[op]), " expected=", expected,
                    " derivation=", op == "twiss" ? "hard-edge 2x2 transfer matrices" : "zero orbit of an aligned ring")
        end
        for (model, ignored, on_marker) in ((IBSModel.Gaussian, true, false), (IBSModel.GaussianDampingOnly, true, false),
                                            (IBSModel.Gaussian, false, true))
            result = optics(ring(model; ignored, on_marker))
            for op in ("find_closed_orbit", "twiss")
                same = isequal(result[op], control[op])
                println("CONTROL model=$model ignore_IBSParams=$ignored zero_length_element=$on_marker op=$op observed=",
                        describe(result[op]), " equal_to_IBS_free=", same)
                same || error("control differs from the IBS-free optics")
            end
        end
        fails = true
        for model in (IBSModel.Gaussian, IBSModel.GaussianDampingOnly)
            result = optics(ring(model))
            for op in ("find_closed_orbit", "twiss")
                println("CASE model=$model op=$op observed=", describe(result[op]), " expected=",
                        describe(control[op]), " derivation=IBS-free single-particle optics")
                fails &= result[op] isa Exception
            end
        end
        println(fails ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

