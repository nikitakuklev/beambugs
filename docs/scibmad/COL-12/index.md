---
title: "COL-12: Sextupole spin fringes use twice the longitudinal field"
hide:
  - toc
---

# COL-12 — Sextupole spin fringes use twice the longitudinal field

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on BeamTracking commit [`d8e45fd`](https://github.com/bmad-sim/BeamTracking.jl/commit/d8e45fdc25db), committed 2026-10-23 |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/395]], fix |
| Source | [`BeamTracking.jl/src/kernels/fringe.jl:115-120`](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/fringe.jl#L115-L120)<br>[`219-224`](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/fringe.jl#L219-L224)<br>[`BeamTracking.jl/src/kernels/multipole.jl:44`](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/multipole.jl#L44) |

Normal and skew sextupole fringes apply twice the leading longitudinal-field spin rotation at both the entrance and the exit. Maxwell's equations fix the integrated longitudinal fringe field from the body field with its factorial normalization, and the gradient of an independently constructed scalar potential matches that body field. For a proton at x = 80.00 mm, y = 130.0 mm with zero transverse momentum, the derivative of the entrance spin angle with respect to the normalized normal-sextupole strength is −2.784 × 10⁻⁴ rad·m³ instead of −1.392 × 10⁻⁴ rad·m³. All four normal/skew and entrance/exit derivative checks give a factor 2.000.

Run `julia COL-12.jl`.

??? example "Reproducer: COL-12.jl"

    [Download COL-12.jl](COL-12.jl)

    ```julia
    # COL-12: Sextupole spin fringes use twice the longitudinal field
    #
    # Normal and skew sextupole fringes apply twice the leading longitudinal-field spin rotation at both
    # the entrance and the exit. Maxwell's equations fix the integrated longitudinal fringe field from
    # the body field with its factorial normalization, and the gradient of an independently constructed
    # scalar potential matches that body field. For a proton at x = 80.00 mm, y = 130.0 mm with zero
    # transverse momentum, the derivative of the entrance spin angle with respect to the normalized
    # normal-sextupole strength is −2.784 × 10⁻⁴ rad·m³ instead of −1.392 × 10⁻⁴ rad·m³. All four
    # normal/skew and entrance/exit derivative checks give a factor 2.000.
    #
    # The script first calls the straight-magnet `fringe!` kernel directly for a proton at x = 0.08 m,
    # y = 0.13 m with zero transverse momentum for normal and skew sextupole strengths at the entrance
    # and exit, taking central derivatives of the spin angle with respect to strength (±10⁻⁷) and
    # comparing with the Maxwell value −edge·(1 + a)·Ψ, while checking that the gradient of Ψ matches
    # `normalized_field`. It then tests public `BeamTracking.track!` for multipole orders 1–4 (normal
    # and skew, both ends, `DriftKick`, `BendKick` and `MatrixKick`), isolating a single hard edge by
    # subtracting the `Fringe.NoEnd` spin angle.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, LinearAlgebra, Printf
    const BT = BeamTracking
    BLAS.set_num_threads(1)

    function main()
        @printf("ENV Julia=%s BeamTracking=%s Beamlines=%s threads=%d\n",
                VERSION, pkgversion(BT), pkgversion(Beamlines), Threads.nthreads())
        sp = Species("proton")
        mass = massof(sp)
        pc = 3 * mass
        p_over_q = pc / (chargeof(sp) * C_LIGHT)
        anomaly = gyromagnetic_anomaly(sp)
        beta0 = 1 / sqrt(1 + (mass / pc)^2)
        xx, yy = 0.08, 0.13
        z = complex(xx, yy)
        ang(q) = 2 * atan(q[4], q[1])

        # Part 1: direct `fringe!` call on the original sextupole cases (order n = 2, mm = [3]).
        # Body b_y + i*b_x = (Kn2 + i*Ks2) * (x + i*y)^2 / 2!.
        # Scalar potential Psi has gradient (b_x, b_y), hence an entrance step has integral b_s ds = Psi.
        psi2(kn, ks) = kn * (xx^2 * yy - yy^3 / 3) / 2 + ks * (xx^3 / 3 - xx * yy^2) / 2
        function direct_fringe_angle(kn, ks, edge)
            b = Bunch(v = [xx 0.0 yy 0.0 0.0 0.0], spin = true, species = sp, p_over_q_ref = p_over_q)
            BT.fringe!(1, b.coords, anomaly, mass / pc, beta0, nothing, nothing, nothing,
                       nothing, nothing, BT.SA[3], (kn,), (ks,), false, 2, Val(edge))
            return ang(vec(b.coords.q))
        end

        reproduced = false
        for (kn, ks) in ((1.0, 0.0), (0.0, 1.0)), edge in (1, -1)
            epsk = 1e-7
            derivative = (direct_fringe_angle(epsk * kn, epsk * ks, edge) -
                          direct_fringe_angle(-epsk * kn, -epsk * ks, edge)) / (2 * epsk)
            expected = -edge * (1 + anomaly) * psi2(kn, ks)
            ratio = derivative / expected
            @printf("direct normal=%.0f skew=%.0f edge=%+d spin_derivative=%.17g Maxwell=%.17g ratio=%.17g\n",
                    kn, ks, edge, derivative, expected, ratio)
            reproduced |= abs(ratio - 1) > 1e-10
            bx, by = BT.normalized_field(BT.SA[3], (kn,), (ks,), xx, yy, 0)
            dxpsi = kn * xx * yy + ks * (xx^2 - yy^2) / 2
            dypsi = kn * (xx^2 - yy^2) / 2 - ks * xx * yy
            @assert abs(bx - dxpsi) < 1e-17 && abs(by - dypsi) < 1e-17
        end
        println("independent: body field equals the scalar-potential gradient at both edges for normal/skew sextupoles")

        # Part 2: public `BeamTracking.track!` across orders 1-4, normal and skew, both ends, three methods.
        v0 = [xx 0.0 yy 0.0 0.0 0.0]
        hh = HardEdge(max_bmultipole = 4)
        keys_by_order = ((:Kn1, :Ks1), (:Kn2, :Ks2), (:Kn3, :Ks3), (:Kn4, :Ks4))
        methods = (("DriftKick", DriftKick()), ("BendKick", BendKick()), ("MatrixKick", MatrixKick()))
        worst = 0.0
        count = 0
        for (mn, tm) in methods, n in 1:4, (isk, key) in enumerate(keys_by_order[n]),
            (en, fa, edge) in (("in", Fringe.EntranceEnd, 1), ("out", Fringe.ExitEnd, -1))
            function track_angle(K, f)
                ele = LatElement(; L = 0.01, key => K, tracking_method = tm,
                                 fringe_in = hh, fringe_out = hh, fringe_at = f)
                b = Bunch(v = copy(v0), spin = true, species = sp, p_over_q_ref = p_over_q)
                BT.track!(b, Beamline([ele]; species_ref = sp, p_over_q_ref = p_over_q);
                          use_explicit_SIMD = false, notify = false)
                @assert b.coords.state[1] == BT.STATE_ALIVE
                return ang(vec(b.coords.q))
            end
            epsk = 1e-5
            d = ((track_angle(epsk, fa) - track_angle(-epsk, fa)) -
                 (track_angle(epsk, Fringe.NoEnd) - track_angle(-epsk, Fringe.NoEnd))) / (2 * epsk)
            # Body b_y + i*b_x = (Kn + i*Ks) * z^n / n!; scalar potential Psi = Im[(Kn + i*Ks) * z^(n+1)] / (n+1)!.
            psi = imag((isk == 1 ? 1.0 : im) * z^(n + 1)) / factorial(n + 1)
            expected = -edge * (1 + anomaly) * psi
            ratio = d / expected
            err = abs(ratio - 1)
            worst = max(worst, err)
            count += 1
            reproduced |= err > 1e-10
            if mn == "DriftKick" && n == 2
                @printf("public %-10s %s %-3s spin_derivative=%.17g Maxwell=%.17g ratio=%.17g\n",
                        mn, key, en, d, expected, ratio)
            end
        end
        @printf("public sweep cases=%d methods=3 orders=1..4 normal_skew=2 ends=2 max_abs_ratio_minus_1=%.3e\n",
                count, worst)
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | BeamTracking main (`d8e45fdc25db`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | BeamTracking main (`d8e45fdc25db`), source, Julia 1.13.2, CPU, Float64, serial |

