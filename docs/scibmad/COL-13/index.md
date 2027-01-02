---
title: "COL-13: Automatic Float32 mesh bounds invalidate CIC cells for input particles"
hide:
  - toc
---

# COL-13 — Automatic Float32 mesh bounds invalidate CIC cells for input particles

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on SpaceCharge release [v1.3.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v1.3.0) (`ae30463`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) (head build) |
| Commit | [[gh:https://github.com/bmad-sim/SpaceCharge.jl/commit/2973a726c3824ad2ab548ae34f60a1d68f1c10fa]], fix |
| Source | [`SpaceCharge.jl/src/mesh.jl:155-178`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/mesh.jl#L155-L178)<br>[`src/deposition.jl:38-84`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/deposition.jl#L38-L84)<br>[`mesh.jl:99-117`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/mesh.jl#L99-L117)<br>[`test/test_mesh.jl:61-69`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/test/test_mesh.jl#L61-L69) |

The automatic `Mesh3D` constructor with Float32 precision can create bounds that leave its own input particles outside valid cloud-in-cell (CIC) deposition cells. The constructor promises padded bounds suitable for deposition, but exact rational arithmetic shows that Float32 rounding removes the required margin. For input horizontal positions 0 and 1.000 m on a 65×9×9 mesh, deposition addresses nodes 65 and 66 although only 65 exist, raising `BoundsError` instead of depositing the total 2.000 pC; a 17-node grid also fails even though its upper bound exceeds 1 m. Automatic Float64 bounds and sufficiently padded manual Float32 bounds deposit successfully.

Run `julia COL-13.jl`.

??? example "Reproducer: COL-13.jl"

    [Download COL-13.jl](COL-13.jl)

    ```julia
    # COL-13: Automatic Float32 mesh bounds invalidate CIC cells for input particles
    #
    # The automatic `Mesh3D` constructor with Float32 precision can create bounds that leave its own
    # input particles outside valid cloud-in-cell (CIC) deposition cells. The constructor promises
    # padded bounds suitable for deposition, but exact rational arithmetic shows that Float32 rounding
    # removes the required margin. For input horizontal positions 0 and 1.000 m on a 65×9×9 mesh,
    # deposition addresses nodes 65 and 66 although only 65 exist, raising `BoundsError` instead of
    # depositing the total 2.000 pC; a 17-node grid also fails even though its upper bound exceeds 1 m.
    # Automatic Float64 bounds and sufficiently padded manual Float32 bounds deposit successfully.
    #
    # The script builds automatic Float32 `IGF3D` meshes of 9, 17, 33, 65 and 129 × 9 × 9 nodes around
    # two particles at x = 0 and 1 m, exercising `solve!`, explicit `deposit!` and `field!` gather,
    # and checks charge conservation, boundary-plane placement and gathered fields. Controls run an
    # automatic Float64 mesh, a manually padded Float32 mesh and an independent pairwise Coulomb field
    # comparison, while exact rational arithmetic verifies that the 65-node automatic padding still
    # rounds away in Float32 and that closed upper-face cell mapping keeps deposition and gather valid.
    using SpaceCharge, LinearAlgebra, Printf

    const SC = SpaceCharge
    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)

    # Nondegenerate extents in every direction; only x uses the finer grid.
    const X = Float32[0, 1]
    const Y = Float32[-0.25, 0.25]
    const Z = Float32[0.5, -0.5]
    const Q = Float32[1.25e-12, 0.75e-12]
    const TOTAL = sum(Float64, Q)

    function pairwise_coulomb(x, y, z, q)
        # Two-charge rest-frame electric field at each particle from the other charge.
        dx, dy, dz = Float64(x[1] - x[2]), Float64(y[1] - y[2]), Float64(z[1] - z[2])
        invr3 = (dx * dx + dy * dy + dz * dz)^(-1.5)
        e1 = (K_COUL * Float64(q[2]) * dx * invr3,
              K_COUL * Float64(q[2]) * dy * invr3,
              K_COUL * Float64(q[2]) * dz * invr3)
        e2 = (-K_COUL * Float64(q[1]) * dx * invr3,
              -K_COUL * Float64(q[1]) * dy * invr3,
              -K_COUL * Float64(q[1]) * dz * invr3)
        return e1, e2
    end

    function run_case(nx::Int, ::Type{T}, label::String; method::Symbol=:potential_fd, bounds=nothing) where {T}
        xt, yt, zt, qt = T.(X), T.(Y), T.(Z), T.(Q)
        sc = IGF3D(; grid_size=(nx, 9, 9), T=T, field_method=method, fft_flags=SC.FFTW.ESTIMATE)
        try
            solve!(sc, xt, yt, zt, qt, one(T); bounds=bounds)
            # Re-deposit and re-solve through the explicit deposit! + solve!(sc, gamma) workflow.
            deposit!(sc, xt, yt, zt, qt)
            solve!(sc, one(T))
            ex, ey, ez = similar(xt), similar(yt), similar(zt)
            field!(ex, ey, ez, sc, xt, yt, zt)

            charge = sum(Float64, sc.rho)
            q_err = abs(charge - TOTAL)
            first_plane = sum(Float64, sc.rho[1, :, :])
            last_plane = sum(Float64, sc.rho[nx, :, :])
            u1 = (xt[1] - sc.min_bounds[1]) * inv(sc.delta[1])
            u_raw = (xt[2] - sc.min_bounds[1]) * inv(sc.delta[1])
            raw_lower = floor(Int, u_raw) + 1
            # Exact trilinear plane-charge expectation under closed-box mapping.
            exp_first = (1 - Float64(u1)) * Float64(qt[1])
            exp_last = min(Float64(u_raw) - (nx - 2), 1.0) * Float64(qt[2])
            finite_e = all(isfinite, ex) && all(isfinite, ey) && all(isfinite, ez)
            ok = q_err <= 4 * eps(T) * TOTAL &&
                 abs(first_plane - exp_first) <= 8 * eps(T) * TOTAL &&
                 abs(last_plane - exp_last) <= 8 * eps(T) * TOTAL &&
                 finite_e
            @printf("%s nx=%-3d min=%.9g max=%.9g u_raw=%.9g raw_lower=%d charge=%.10g expected=%.10g q_err=%.3g planes=(%.4g,%.4g) finite_E=%s ok=%s\n",
                    label, nx, sc.min_bounds[1], sc.max_bounds[1], u_raw, raw_lower,
                    charge, TOTAL, q_err, first_plane, last_plane, finite_e, ok)
            return ok, sc, (Float64.(ex), Float64.(ey), Float64.(ez))
        catch err
            err isa BoundsError || rethrow()
            println(label, " nx=", nx, " status=BoundsError indices=", err.i, " array_size=", size(err.a))
            return false, sc, nothing
        end
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        reproduced = false
        for nx in (9, 17, 33, 65, 129)
            ok, _, _ = run_case(nx, Float32, "auto_Float32")
            ok || (reproduced = true)
        end

        ok64, _, _ = run_case(65, Float64, "control_auto_Float64")
        @assert ok64

        lo = (-1e-5, -0.25 - 1e-5, -0.5 - 1e-5)
        hi = (1 + 1e-5, 0.25 + 1e-5, 0.5 + 1e-5)
        ok_man, _, _ = run_case(65, Float32, "control_manual_Float32"; bounds=(lo, hi))
        @assert ok_man

        # Gather check on the 65-node mesh (:direct removes face finite-difference self-fields).
        ok_d32, sc65, e32 = run_case(65, Float32, "direct_Float32"; method=:direct)
        ok_d64, _, e64 = run_case(65, Float64, "direct_Float64"; method=:direct)
        @assert ok_d32 && ok_d64
        _, e2_exact = pairwise_coulomb(X, Y, Z, Q)
        v32_2 = [e32[1][2], e32[2][2], e32[3][2]]
        v64_2 = [e64[1][2], e64[2][2], e64[3][2]]
        # Verify exact upper-face corner gather (x = X[2] = max_bounds[1] maps to node 65 with weight 1).
        cx, cy, cz = Float32[0], Float32[0], Float32[0]
        field!(cx, cy, cz, sc65, Float32[X[2]], Float32[sc65.max_bounds[2]], Float32[sc65.min_bounds[3]])
        node_upper = Float64.(vec(sc65.efield[65, 9, 1, :]))
        rel_corner = norm([cx[1], cy[1], cz[1]] .- node_upper) / norm(node_upper)
        vex_2 = collect(e2_exact)
        rel_f32_f64 = norm(v32_2 .- v64_2) / norm(v64_2)
        rel_f32_exact = norm(v32_2 .- vex_2) / norm(vex_2)
        @printf("GATHER_UPPER_FACE nx=65 rel_corner_vs_node=%.3g rel_F32_vs_F64=%.3g rel_F32_vs_Coulomb=%.3g exact_E2_V_per_m=%s derivation=upper_node_and_pairwise_Coulomb\n",
                rel_corner, rel_f32_f64, rel_f32_exact, string(vex_2))
        (rel_corner > 4 * eps(Float32) || rel_f32_f64 > 1e-2 || rel_f32_exact > 1e-2) && (reproduced = true)

        # Exact rational arithmetic oracle: 65-node automatic padding is below half an ulp at x = 1.
        pad = big(1) // (big(64) * 10^6)
        half_ulp_at_one = big(1) // big(2)^24
        @assert pad < half_ulp_at_one
        @assert sc65.max_bounds[1] == 1f0
        @assert (X[2] - sc65.min_bounds[1]) * inv(sc65.delta[1]) == 64f0
        @printf("RATIONAL_ORACLE nx=65 exact_padding=%.6g half_ulp_at_1=%.6g raw_u=64 upper_face_mapped_in_bounds=%s\n",
                Float64(pad), Float64(half_ulp_at_one), !reproduced)

        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float32 and Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float32 and Float64, serial |

