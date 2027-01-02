---
title: "TRK-26: BendKick and Exact ignore the bend pole-face field integrals edge1_int and edge2_int"
hide:
  - toc
---

# TRK-26 — `BendKick` and `Exact` ignore the bend pole-face field integrals `edge1_int` and `edge2_int`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-05 on BeamTracking release [v0.10.4](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.10.4) (`6a11a33`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/349]], fix<br>[[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/411]], fix |
| Discussed in | [[gh:https://github.com/bmad-sim/BeamTracking.jl/issues/205]] |
| Source | [ext/BeamTrackingBeamlinesExt/bendkick_bl.jl:92](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L92)<br>[ext/BeamTrackingBeamlinesExt/exact_bl.jl:109](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L109)<br>[src/kernels/fringe.jl:1–18](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/fringe.jl#L1-L18)<br>[ext/BeamTrackingBeamlinesExt/rk4_bl.jl:17](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/rk4_bl.jl#L17)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:215–217](https://github.com/bmad-sim/BeamTracking.jl/blob/65e343f9afda8a208fdfaeb487d615b0ca5a408e/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L215-L217)<br>[src/bend.jl:10–13](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/bend.jl#L10-L13)<br>[src/element_kinds.jl:11–14](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/element_kinds.jl#L11-L14)<br>[bmad/modules/fringe_mod.f90:192–207](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/modules/fringe_mod.f90#L192-L207) |

Setting a bend's pole-face field integrals `edge1_int` or `edge2_int` (fint·hgap, the fringe-field integral times the half gap) has no effect under the default `BendKick` method or under `Exact`: tracking is bitwise identical to zero integrals. Each integral must weaken the linear vertical edge focusing by replacing the face angle e with e − ψ, where ψ = 2h·fint·hgap·(1 + sin²e)/cos e for curvature h, as in Bmad and MAD-X. For a 1.200 m sector dipole with h = 0.2500 m⁻¹, 0.05000 rad face angles and fint·hgap = 0.01250 m at both faces, the vertical edge focusing R₄₃ = ∂pᵧ/∂y, for normalized vertical momentum pᵧ and height y, is −0.02483 m⁻¹ instead of −0.02173 m⁻¹, 14.26% too strong. `RK4` rejects nonzero integrals.

Run `julia TRK-26.jl`.

??? example "Reproducer: TRK-26.jl"

    [Download TRK-26.jl](TRK-26.jl)

    ```julia
    # TRK-26: `BendKick` and `Exact` ignore the bend pole-face field integrals `edge1_int` and `edge2_int`
    #
    # Setting a bend's pole-face field integrals `edge1_int` or `edge2_int` (fint·hgap, the fringe-field
    # integral times the half gap) has no effect under the default `BendKick` method or under `Exact`:
    # tracking is bitwise identical to zero integrals. Each integral must weaken the linear vertical
    # edge focusing by replacing the face angle e with e − ψ, where ψ = 2h·fint·hgap·(1 + sin²e)/cos e
    # for curvature h, as in Bmad and MAD-X. For a 1.200 m sector dipole with h = 0.2500 m⁻¹, 0.05000
    # rad face angles and fint·hgap = 0.01250 m at both faces, the vertical edge focusing R₄₃ = ∂pᵧ/∂y,
    # for normalized vertical momentum pᵧ and height y, is −0.02483 m⁻¹ instead of −0.02173 m⁻¹, 14.26%
    # too strong. `RK4` rejects nonzero integrals.
    #
    # The script tracks four electrons at y = ±1.000 and ±0.5000 mm through a 1.200 m sector dipole of
    # matched field and curvature h = 0.2500 m⁻¹, with both fringes on, under the default `BendKick` and
    # under `Exact`, at face angles 0 and 0.05000 rad. It sets fint·hgap to 0.01250 and 0.05000 m at the
    # entrance, the exit or both, recording whether tracking raises an error or returns coordinates bitwise
    # equal to zero integrals, and checks the linear vertical response R₄₃ = ∂pᵧ/∂y against the linear
    # pole-face law used by Bmad and MAD-X. Zero-integral cases are the control, and `RK4` is shown for
    # reference.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const species = Species("electron")
    const R = -10.0      # signed reference rigidity p/q [T·m]
    const h = 0.25       # reference curvature and normalized dipole strength [1/m]
    const Lb = 1.2       # arc length [m]
    const y0 = 1e-3      # outer launch height [m]

    function exit_coords(method, e, I1, I2)
        opts = isnothing(method) ? (;) : (; tracking_method = method)
        ele = SBend(; L = Lb, g_ref = h, Kn0 = h, e1 = e, e2 = e, edge1_int = I1, edge2_int = I2, opts...)
        bl = Beamline([ele]; species_ref = species, p_over_q_ref = R)
        @assert only(bl.line).fringe_at == Fringe.BothEnds
        v = zeros(4, 6)
        v[:, 3] .= (y0, -y0, y0 / 2, -y0 / 2)
        b = Bunch(; v, species, p_over_q_ref = R)
        track!(b, bl)
        @assert all(==(BeamTracking.STATE_ALIVE), b.coords.state)
        return copy(b.coords.v)
    end

    # R43 = d(py_out)/d(y_in): antisymmetric differences at two amplitudes remove the cubic fringe term.
    function r43(v)
        outer = (v[1, 4] - v[2, 4]) / (2y0)
        inner = (v[3, 4] - v[4, 4]) / y0
        return (4inner - outer) / 3
    end

    # Linear pole-face law (Bmad `linear_bend_edge_kick` in bmad/modules/fringe_mod.f90, MAD-X `dipedge`): with
    # I = fint·hgap, a face kicks py ← py + k·y, k = −h·tan(e − ψ), ψ = 2hI(1 + sin²e)/cos e. In a matched
    # sector body py and y follow a drift vertically, so R43 = k1 + k2 + L·k1·k2 for py_in = 0.
    edge_k(e, I) = -h * tan(e - 2h * I * (1 + sin(e)^2) / cos(e))
    expected_r43(e, I1, I2) = (k1 = edge_k(e, I1); k2 = edge_k(e, I2); k1 + k2 + Lb * k1 * k2)

    samebits(a, b) = reinterpret(UInt64, vec(a)) == reinterpret(UInt64, vec(b))

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)
        any_ignored = false
        raised_count = 0
        control = true
        for (name, method) in (("BendKick (default)", nothing), ("Exact", Exact())), e in (0.0, 0.05)
            base = exit_coords(method, e, 0.0, 0.0)
            err0 = abs(r43(base) - expected_r43(e, 0.0, 0.0))
            control &= err0 < 1e-12
            @printf("CONTROL %s e=%.2f I=(0,0): R43 observed %+.6e expected %+.6e [1/m]\n",
                    name, e, r43(base), expected_r43(e, 0.0, 0.0))
            for I in (0.0125, 0.05), (I1, I2) in ((I, 0.0), (0.0, I), (I, I))
                try
                    v = exit_coords(method, e, I1, I2)
                    same = samebits(v, base)
                    any_ignored |= same
                    obs, exp = r43(v), expected_r43(e, I1, I2)
                    @printf("%s e=%.2f I=(%.4f,%.4f) m: bitwise equal to zero integrals = %s; R43 observed %+.6e expected %+.6e [1/m] (error %.2f%%)\n",
                            name, e, I1, I2, same, obs, exp, 100 * (obs - exp) / abs(exp))
                catch err
                    raised_count += 1
                    @printf("%s e=%.2f I=(%.4f,%.4f) m: raised %s\n",
                            name, e, I1, I2, sprint(showerror, err))
                end
            end
        end
        try
            exit_coords(RK4(), 0.0, 0.0125, 0.0125)
            println("RK4 accepted nonzero integrals")
        catch err
            println("RK4 I=(0.0125,0.0125): ", sprint(showerror, err))
        end
        @printf("summary: controls_ok=%s, raised=%d/24, any_ignored=%s\n",
                control, raised_count, any_ignored)
        @assert control "Zero-integral hard-edge control failed"
        println(any_ignored ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

