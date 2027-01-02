---
title: "COL-07: Degenerate automatic z bounds misplace the cathode image"
hide:
  - toc
---

# COL-07 — Degenerate automatic z bounds misplace the cathode image

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-22 on SpaceCharge release [v1.3.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v1.3.0) (`ae30463`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) (head build) |
| Commit | [[gh:https://github.com/bmad-sim/SpaceCharge.jl/commit/2973a726c3824ad2ab548ae34f60a1d68f1c10fa]], fix |
| Source | [`SpaceCharge.jl/src/mesh.jl:142-173`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/mesh.jl#L142-L173)<br>[`SpaceCharge.jl/src/solvers/free_space.jl:25-31`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/solvers/free_space.jl#L25-L31)<br>[`SpaceCharge.jl/src/fft/transforms.jl:26,38`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/fft/transforms.jl#L26-L38)<br>[`free_space.jl:12`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/solvers/free_space.jl#L12)<br>[`mesh.jl:233-244`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/mesh.jl#L233-L244)<br>[`mesh.jl:168-173`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/src/mesh.jl#L168-L173)<br>[`SpaceCharge.jl/examples/cathode_solver_example.jl:8-21`](https://github.com/bmad-sim/SpaceCharge.jl/blob/ae30463305729aec2f04d4687ffd547b94750cb2/examples/cathode_solver_example.jl#L8-L21) |

When every particle has the same longitudinal position z, the automatic `Mesh3D` bounds misplace the mirror image that `solve!(at_cathode=true)` uses to model a conducting cathode plane. Electrostatics puts an equal and opposite image charge at the mirror point across the cathode plane, and a mesh with consistent manual bounds reproduces that analytic field. For 1.000 nC at 100.0 µm from the cathode on a 32³ mesh, the computed axial field is 1.401 times the correct value, matching an image 31.00 µm closer than it should be. The shipped cathode example falls in this case, with a field 0.3106% high; inputs with distinct z values and consistent manual bounds avoid this displacement.

Run `julia COL-07.jl`.

??? example "Reproducer: COL-07.jl"

    [Download COL-07.jl](COL-07.jl)

    ```julia
    # COL-07: Degenerate automatic z bounds misplace the cathode image
    #
    # When every particle has the same longitudinal position z, the automatic `Mesh3D` bounds misplace
    # the mirror image that `solve!(at_cathode=true)` uses to model a conducting cathode plane.
    # Electrostatics puts an equal and opposite image charge at the mirror point across the cathode
    # plane, and a mesh with consistent manual bounds reproduces that analytic field. For 1.000 nC at
    # 100.0 µm from the cathode on a 32³ mesh, the computed axial field is 1.401 times the correct
    # value, matching an image 31.00 µm closer than it should be. The shipped cathode example falls in
    # this case, with a field 0.3106% high; inputs with distinct z values and consistent manual bounds
    # avoid this displacement.
    #
    # The script solves degenerate-z cathode cases on 32³ `IGF3D` meshes with automatic bounds for a
    # single 1 nC charge at z₀ = 100 µm, 1 mm and 1 cm under both `:potential_fd` and `:direct`,
    # checking bound-span consistency and comparing the isolated image field with the point-image limit
    # −Q/(4πε₀(2z₀)²) and an independent Gauss–Legendre mirrored-cell oracle. It also verifies a
    # 21×21 uniform sheet at z₀ = 2 mm against a direct pairwise mirrored-charge sum, along with
    # manual-bounds and nondegenerate-z controls.
    using SpaceCharge, LinearAlgebra, Printf

    const SC = SpaceCharge
    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)
    const Q = 1e-9
    const N = 32

    function gauss_legendre(order::Int)
        offdiag = [k / sqrt(4k * k - 1) for k in 1:order-1]
        rule = eigen(SymTridiagonal(zeros(order), offdiag))
        return rule.values, 2 .* rule.vectors[1, :] .^ 2
    end

    const GL_X, GL_W = gauss_legendre(12)

    # Mean axial Coulomb kernel ∫∫∫ (z/r^3) dV / prod(h) over a cell of widths h centered at R.
    function cell_avg_ez(R, h)
        s = 0.0
        for i in eachindex(GL_X), j in eachindex(GL_X), k in eachindex(GL_X)
            x = R[1] + 0.5 * h[1] * GL_X[i]
            y = R[2] + 0.5 * h[2] * GL_X[j]
            z = R[3] + 0.5 * h[3] * GL_X[k]
            s += 0.125 * GL_W[i] * GL_W[j] * GL_W[k] * z / (x * x + y * y + z * z)^1.5
        end
        return s
    end

    # Independent mirrored-charge oracle: sum the cell-averaged Coulomb fields of the negated,
    # z-mirrored nodal charges and gather at the particle using its trilinear deposition weights.
    function mirrored_cell_oracle(sc, q_total)
        idx = [I for I in CartesianIndices(sc.rho) if sc.rho[I] != 0]
        node(I) = sc.min_bounds .+ (Tuple(I) .- 1) .* sc.delta
        ez = 0.0
        for A in idx, B in idx
            a = node(A)
            b = node(B)
            ez += (sc.rho[A] / q_total) * K_COUL * (-sc.rho[B]) *
                  cell_avg_ez((a[1] - b[1], a[2] - b[2], a[3] + b[3]), sc.delta)
        end
        return ez
    end

    function solve_image_field(x, y, z, q, px, py, pz; method::Symbol, bounds=nothing)
        im = IGF3D(; grid_size=(N, N, N), at_cathode=true, field_method=method,
                   fft_flags=SC.FFTW.ESTIMATE)
        fr = IGF3D(; grid_size=(N, N, N), at_cathode=false, field_method=method,
                   fft_flags=SC.FFTW.ESTIMATE)
        solve!(im, x, y, z, q, 1.0; bounds=bounds)
        solve!(fr, x, y, z, q, 1.0; bounds=bounds)
        ex_i, ey_i, ez_i = similar(px), similar(py), similar(pz)
        ex_f, ey_f, ez_f = similar(px), similar(py), similar(pz)
        field!(ex_i, ey_i, ez_i, im, px, py, pz)
        field!(ex_f, ey_f, ez_f, fr, px, py, pz)
        return im, (ex_i .- ex_f, ey_i .- ey_f, ez_i .- ez_f), (ex_f, ey_f, ez_f)
    end

    function direct_mirrored_sum(sx, sy, sz, sq, px, py, pz)
        ex, ey, ez = zeros(length(px)), zeros(length(py)), zeros(length(pz))
        for k in eachindex(px)
            ax = ay = az = 0.0
            for j in eachindex(sx)
                dx = px[k] - sx[j]
                dy = py[k] - sy[j]
                dz = pz[k] + sz[j]  # image charge -sq[j] at (sx[j], sy[j], -sz[j])
                invr3 = (dx * dx + dy * dy + dz * dz)^(-1.5)
                c = K_COUL * (-sq[j]) * invr3
                ax += c * dx
                ay += c * dy
                az += c * dz
            end
            ex[k], ey[k], ez[k] = ax, ay, az
        end
        return ex, ey, ez
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        reproduced = false
        for method in (:potential_fd, :direct)
            for z0 in (1e-4, 1e-3, 1e-2)
                sc, e_im, e_fr = solve_image_field([0.0], [0.0], [z0], [Q],
                                                   [0.0], [0.0], [z0]; method=method)
                ez = e_im[3][1]
                dz = sc.delta[3]
                span = sc.max_bounds[3] - sc.min_bounds[3]
                span_diff = abs(span - (N - 1) * dz)
                mid_diff = abs(0.5 * (sc.min_bounds[3] + sc.max_bounds[3]) - z0)
                e_point = -K_COUL * Q / (2z0)^2
                e_oracle = mirrored_cell_oracle(sc, Q)
                e_shifted = -K_COUL * Q / (2z0 - (N - 1) * dz)^2
                @printf("SINGLE method=%-12s z0=%-6g span_err=%.3g mid_err=%.3g self_Ez=%.3g image_Ez=%.10g oracle=%.10g Ez/oracle=%.8f Ez/point=%.8f Ez/shifted=%.8f derivation=mirrored_cell_quadrature\n",
                        string(method), z0, span_diff, mid_diff, e_fr[3][1], ez, e_oracle,
                        ez / e_oracle, ez / e_point, ez / e_shifted)
                if span_diff > 1e-12 * (N - 1) * dz || (z0 <= 1e-3 && abs(ez / e_oracle - 1) > 1e-2)
                    reproduced = true
                end
            end

            # Control 1: manual consistent interior bounds at z0 = 100 um.
            z1, dz1 = 1e-4, 1e-6
            b_man = ((-16dz1, -16dz1, z1 - 16dz1), (15dz1, 15dz1, z1 + 15dz1))
            sc_m, e_m, _ = solve_image_field([0.0], [0.0], [z1], [Q],
                                             [0.0], [0.0], [z1]; method=method, bounds=b_man)
            o_m = mirrored_cell_oracle(sc_m, Q)
            @printf("CONTROL_MANUAL method=%-12s Ez/oracle=%.8f expected=1 derivation=mirrored_cell_quadrature\n",
                    string(method), e_m[3][1] / o_m)
            @assert abs(e_m[3][1] / o_m - 1) < 1e-3

            # Control 2: nondegenerate automatic z bounds (two distinct z values).
            sc_a, e_a, _ = solve_image_field([0.0, 1e-6], [0.0, 1e-6], [z1, z1 + 31e-6], [Q, 0.0],
                                             [0.0], [0.0], [z1]; method=method)
            o_a = mirrored_cell_oracle(sc_a, Q)
            @printf("CONTROL_NONDEG method=%-12s Ez/oracle=%.8f expected=1 derivation=mirrored_cell_quadrature\n",
                    string(method), e_a[3][1] / o_a)
            @assert abs(e_a[3][1] / o_a - 1) < 1e-3

            # Degenerate-z 21x21 uniform sheet at z = 2 mm vs direct pairwise mirrored-charge sum.
            pts = range(-1e-3, 1e-3; length=21)
            sx = [x for x in pts for _ in pts]
            sy = [y for _ in pts for y in pts]
            sz = fill(2e-3, length(sx))
            sq = fill(Q / length(sx), length(sx))
            px = [0.0, 4e-4, -6e-4]
            py = [0.0, 3e-4, 5e-4]
            pz = fill(2e-3, 3)
            _, e_sh, _ = solve_image_field(sx, sy, sz, sq, px, py, pz; method=method)
            e_ref = direct_mirrored_sum(sx, sy, sz, sq, px, py, pz)
            rel_err = maximum(
                norm([e_sh[c][k] - e_ref[c][k] for c in 1:3]) /
                norm([e_ref[c][k] for c in 1:3])
                for k in eachindex(px)
            )
            @printf("SHEET_DEGEN_Z method=%-12s max_rel_vector_err=%.4g expected_tol=0.01 derivation=direct_pairwise_mirrored_sum\n",
                    string(method), rel_err)
            rel_err > 1e-2 && (reproduced = true)
        end

        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float64, serial |

