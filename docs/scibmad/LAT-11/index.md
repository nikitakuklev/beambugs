---
title: "LAT-11: Aperture kernels overwrite the state of particles that are not alive"
hide:
  - toc
---

# LAT-11 — Aperture kernels overwrite the state of particles that are not alive

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [`BeamTracking.jl/src/kernels/aperture.jl:4-7`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/aperture.jl#L4-L7)<br>[`BeamTracking.jl/src/kernels/aperture.jl:21-25`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/aperture.jl#L21-L25)<br>[`SciBmad.jl/docs/src/track.md:72-73`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/track.md#L72-L73)<br>[`BeamTracking.jl/src/types.jl:12-21`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L12-L21)<br>[`BeamTracking.jl/src/kernels/drift_kick.jl:68-69`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/drift_kick.jl#L68-L69)<br>[`BeamTracking.jl/test/RungeKuttaTracking_test.jl:309-314`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/test/RungeKuttaTracking_test.jl#L309-L314) |

Both rectangular and elliptical aperture kernels overwrite an already-lost particle's loss-side code when its frozen coordinates lie outside a later aperture, in scalar and explicit SIMD tracking alike. A particle at x = y = 0.2 m first lost at an `x2_limit = 0.1` m aperture has state 4 (`STATE_LOST_POS_X`), but a later `y2_limit = 0.1` m aperture changes it to state 6 (`STATE_LOST_POS_Y`), and particles arriving as `STATE_LOST_PZ` (7), `STATE_IMPLICIT_NONCONVERGENCE` (9) or `STATE_PREBORN` (0) are likewise relabelled 4 then 6. The state should remain 4: the drift kernel keeps an already-set loss state, and BeamTracking's Runge–Kutta tests assert that a lost particle keeps its state. Loss-side diagnostics are silently corrupted; surviving particles are unaffected.

Run `julia LAT-11.jl`.

??? example "Reproducer: LAT-11.jl"

    [Download LAT-11.jl](LAT-11.jl)

    ```julia
    # LAT-11: Aperture kernels overwrite the state of particles that are not alive
    #
    # Both rectangular and elliptical aperture kernels overwrite an already-lost particle's loss-side
    # code when its frozen coordinates lie outside a later aperture, in scalar and explicit SIMD
    # tracking alike. A particle at x = y = 0.2 m first lost at an `x2_limit = 0.1` m aperture has state
    # 4 (`STATE_LOST_POS_X`), but a later `y2_limit = 0.1` m aperture changes it to state 6
    # (`STATE_LOST_POS_Y`), and particles arriving as `STATE_LOST_PZ` (7),
    # `STATE_IMPLICIT_NONCONVERGENCE` (9) or `STATE_PREBORN` (0) are likewise relabelled 4 then 6. The
    # state should remain 4: the drift kernel keeps an already-set loss state, and BeamTracking's
    # Runge–Kutta tests assert that a lost particle keeps its state. Loss-side diagnostics are silently
    # corrupted; surviving particles are unaffected.
    #
    # The script tracks particles at x = y = 0.2 m (plus a surviving control at x = y = 0.05 m) through
    # an x aperture (`x2_limit = 0.1` m), a 1 m drift and a y aperture (`y2_limit = 0.1` m) for both
    # `ApertureShape.Rectangular` and `ApertureShape.Elliptical`, under scalar (`use_explicit_SIMD=false`)
    # and explicit SIMD (`use_explicit_SIMD=true`, 16 particles) launches. It also tracks particles
    # starting in `STATE_LOST_PZ`, `STATE_IMPLICIT_NONCONVERGENCE` and `STATE_PREBORN` through both
    # shapes, and verifies as a control that `exact_drift!` preserves a pre-set `STATE_LOST_POS_X`.
    using Beamlines, BeamTracking

    const BT = BeamTracking

    function run_line(shape, v0::Matrix{Float64}, init_states::Vector{UInt8}; simd::Bool=false)
        sp = Species("electron")
        a1 = Marker(x1_limit=-1.0, x2_limit=0.1, y1_limit=-1.0, y2_limit=1.0, aperture_shape=shape)
        a2 = Marker(x1_limit=-1.0, x2_limit=1.0, y1_limit=-1.0, y2_limit=0.1, aperture_shape=shape)
        bl = Beamline([a1, Drift(L=1.0), a2]; species_ref=sp, E_ref=1e9)
        b = Bunch(copy(v0); species=sp, p_over_q_ref=bl.p_over_q_ref)
        b.coords.state .= init_states
        track!(b, bl.line[1]; use_explicit_SIMD=simd); s1 = copy(b.coords.state)
        track!(b, bl.line[2]; use_explicit_SIMD=simd); s2 = copy(b.coords.state)
        track!(b, bl.line[3]; use_explicit_SIMD=simd); s3 = copy(b.coords.state)
        return s1, s2, s3, copy(b.coords.v)
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        p_out = [0.2 0.0 0.2 0.0 0.0 0.0]
        p_in  = [0.05 0.0 0.05 0.0 0.0 0.0]
        v_pair = vcat(p_out, p_in)
        st_pair = UInt8[BT.STATE_ALIVE, BT.STATE_ALIVE]

        # 1. Rectangular and elliptical apertures, scalar path (lost particle + survivor control)
        s1_r, s2_r, s3_r, v_r = run_line(ApertureShape.Rectangular, v_pair, st_pair; simd=false)
        s1_e, s2_e, s3_e, v_e = run_line(ApertureShape.Elliptical,  v_pair, st_pair; simd=false)

        println("Rectangular (scalar): lost particle states after a1/drift/a2 = ",
                (Int(s1_r[1]), Int(s2_r[1]), Int(s3_r[1])),
                ", coords frozen = ", v_r[1, :] == p_out[1, :],
                "; survivor control = ", (Int(s1_r[2]), Int(s2_r[2]), Int(s3_r[2])))
        println("Elliptical  (scalar): lost particle states after a1/drift/a2 = ",
                (Int(s1_e[1]), Int(s2_e[1]), Int(s3_e[1])),
                ", coords frozen = ", v_e[1, :] == p_out[1, :],
                "; survivor control = ", (Int(s1_e[2]), Int(s2_e[2]), Int(s3_e[2])))

        # 2. Explicit SIMD path (16 particles) for both shapes
        v16 = repeat(p_out, 16, 1)
        st16 = fill(BT.STATE_ALIVE, 16)
        s1_rs, s2_rs, s3_rs, v_rs = run_line(ApertureShape.Rectangular, v16, st16; simd=true)
        s1_es, s2_es, s3_es, v_es = run_line(ApertureShape.Elliptical,  v16, st16; simd=true)
        println("Rectangular (SIMD, 16 lanes): unique states after a1/drift/a2 = ",
                (Int.(unique(s1_rs)), Int.(unique(s2_rs)), Int.(unique(s3_rs))),
                ", all coords frozen = ", v_rs == v16)
        println("Elliptical  (SIMD, 16 lanes): unique states after a1/drift/a2 = ",
                (Int.(unique(s1_es)), Int.(unique(s2_es)), Int.(unique(s3_es))),
                ", all coords frozen = ", v_es == v16)

        # 3. Pre-set non-alive states (STATE_LOST_PZ, STATE_IMPLICIT_NONCONVERGENCE, STATE_PREBORN)
        preset = [
            ("STATE_LOST_PZ",                 BT.STATE_LOST_PZ),
            ("STATE_IMPLICIT_NONCONVERGENCE", BT.STATE_IMPLICIT_NONCONVERGENCE),
            ("STATE_PREBORN",                 BT.STATE_PREBORN),
        ]
        v_pre = repeat(p_out, length(preset), 1)
        st_pre = UInt8[s for (_, s) in preset]
        p1_r, _, p3_r, _ = run_line(ApertureShape.Rectangular, v_pre, st_pre; simd=false)
        p1_e, _, p3_e, _ = run_line(ApertureShape.Elliptical,  v_pre, st_pre; simd=false)
        for (idx, (nm, s0)) in enumerate(preset)
            println("Pre-set ", rpad(nm, 30), " (", Int(s0), "): ",
                    "Rectangular -> (", Int(p1_r[idx]), ", ", Int(p3_r[idx]), "); ",
                    "Elliptical -> (", Int(p1_e[idx]), ", ", Int(p3_e[idx]), ")")
        end

        # 4. Control: exact_drift! preserves a pre-set loss state even with invalid momentum px = 2.0
        sp = Species("electron")
        bl_d = Beamline([Drift(L=1.0)]; species_ref=sp, E_ref=1e9)
        bd = Bunch([0.0 2.0 0.0 0.0 0.0 0.0]; species=sp, p_over_q_ref=bl_d.p_over_q_ref)
        bd.coords.state[1] = BT.STATE_LOST_POS_X
        track!(bd, bl_d)
        drift_ok = (bd.coords.state[1] == BT.STATE_LOST_POS_X) && (bd.coords.v[1, 1] == 0.0)
        println("CONTROL drift with pre-set STATE_LOST_POS_X and px=2.0: final state = ",
                Int(bd.coords.state[1]), ", x = ", bd.coords.v[1, 1])

        println("expected: first-lost particles keep STATE_LOST_POS_X (4); pre-set lost states keep their initial code (7 or 9)")
        println("(STATE_PREBORN = 0 is also relabelled; no contract for preborn states is documented)")

        controls_ok = drift_ok &&
                      (s3_r[2] == BT.STATE_ALIVE) && (s3_e[2] == BT.STATE_ALIVE) &&
                      (s1_r[1] == BT.STATE_LOST_POS_X) && (s1_e[1] == BT.STATE_LOST_POS_X) &&
                      (v_r[1, :] == p_out[1, :]) && (v_e[1, :] == p_out[1, :])

        relabelled = (s3_r[1] != BT.STATE_LOST_POS_X) ||
                     (s3_e[1] != BT.STATE_LOST_POS_X) ||
                     any(s -> s != BT.STATE_LOST_POS_X, s3_rs) ||
                     any(s -> s != BT.STATE_LOST_POS_X, s3_es) ||
                     (p1_r[1] != BT.STATE_LOST_PZ) || (p1_e[1] != BT.STATE_LOST_PZ) ||
                     (p1_r[2] != BT.STATE_IMPLICIT_NONCONVERGENCE) ||
                     (p1_e[2] != BT.STATE_IMPLICIT_NONCONVERGENCE)

        println(controls_ok && relabelled ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

