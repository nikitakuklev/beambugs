---
title: "COL-22: Default IGF3D gives particles on mesh faces a spurious self-field"
hide:
  - toc
---

# COL-22 — Default `IGF3D` gives particles on mesh faces a spurious self-field

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) |
| Discussed in | [[gh:https://github.com/bmad-sim/SpaceCharge.jl/pull/38]] |
| Source | [`SpaceCharge.jl/src/solvers/igf3d/potential.jl:41-54`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L41-L54)<br>[`47-50`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L47-L50)<br>[`58-59`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L58-L59)<br>[`SpaceCharge.jl/src/solvers/igf3d/igf3d.jl:13-15`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/igf3d.jl#L13-L15)<br>[`39`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/igf3d.jl#L39)<br>[`115`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/igf3d.jl#L115)<br>[`SpaceCharge.jl/src/solvers/igf3d/deposition.jl:2-6`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/deposition.jl#L2-L6)<br>[`SpaceCharge.jl/docs/src/igf3d.md:34`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/igf3d.md#L34)<br>[`52-71`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/igf3d.md#L52-L71) |

With automatic mesh bounds, the default `IGF3D` solver (`field_method=:potential_fd`) places the outermost particles on the mesh faces, where its three-point one-sided potential difference leaves a spurious self-field of 1.845 kq/h² per face-normal component (with Coulomb constant k, charge q, and cell width h) instead of zero. On the manual's two-particle cathode example (32³ grid, Lorentz factor γ = 2.000), default `IGF3D` returns fields 1.122 × 10⁴ and 1.585 × 10⁴ times the pairwise-plus-image Coulomb field with reversed signs, while `:direct` and three-cell-padded `:potential_fd` match it to 1.000. For spherical Gaussian bunches of N macroparticles on an n³ grid, the relative self-field error at the six extreme particles scales as 1.845 (n/2)² / N (105.0% median error at N = 1000 on 64³, dropping to about 1% on 7 to 21 face-layer particles at N = 10⁵ to 10⁶). Particles at least one cell inward and all `:direct` solves carry no self-field.

Run `julia COL-22.jl`.

??? example "Reproducer: COL-22.jl"

    [Download COL-22.jl](COL-22.jl)

    ```julia
    # COL-22: Default `IGF3D` gives particles on mesh faces a spurious self-field
    #
    # With automatic mesh bounds, the default `IGF3D` solver (`field_method=:potential_fd`) places the
    # outermost particles on the mesh faces, where its three-point one-sided potential difference leaves
    # a spurious self-field of 1.845 kq/h² per face-normal component (with Coulomb constant k, charge
    # q, and cell width h) instead of zero. On the manual's two-particle cathode example (32³ grid,
    # Lorentz factor γ = 2.000), default `IGF3D` returns fields 1.122 × 10⁴ and 1.585 × 10⁴ times the
    # pairwise-plus-image Coulomb field with reversed signs, while `:direct` and three-cell-padded
    # `:potential_fd` match it to 1.000. For spherical Gaussian bunches of N macroparticles on an n³
    # grid, the relative self-field error at the six extreme particles scales as 1.845 (n/2)² / N
    # (105.0% median error at N = 1000 on 64³, dropping to about 1% on 7 to 21 face-layer particles at
    # N = 10⁵ to 10⁶). Particles at least one cell inward and all `:direct` solves carry no self-field.
    #
    # Evaluates default `IGF3D` (`field_method=:potential_fd`) against `:direct`, padded manual bounds,
    # and independent pairwise Lorentz-transformed Coulomb sums on the manual's two-particle cathode
    # example (plus free space), an isolated single charge on corner, face and interior nodes, and
    # spherical Gaussian bunches from 10³ to 10⁶ macroparticles on 32³ and 64³ grids.
    using SpaceCharge, LinearAlgebra, Random, Printf
    const SC = SpaceCharge

    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)

    # Independent Lorentz-transformed pairwise Coulomb oracle at probe indices `probe_idx`.
    # In the bunch rest frame (z' = gamma * z), E'_r = k q r' / r'^3; transforming back to the lab
    # frame scales transverse components by gamma and keeps E_z = E'_z. With `at_cathode=true`, each
    # real source j adds an opposite-sign image charge -q_j at (x_j, y_j, -z_j) (including j == i).
    function pairwise_oracle(x, y, z, q, gamma, probe_idx; at_cathode::Bool=false)
        m = length(probe_idx)
        out = zeros(Float64, m, 3)
        n = length(x)
        g = Float64(gamma)
        for (p, i) in enumerate(probe_idx)
            xi, yi, zi = Float64(x[i]), Float64(y[i]), Float64(z[i])
            ex = 0.0; ey = 0.0; ez = 0.0
            @inbounds for j in 1:n
                qj = Float64(q[j])
                dx = xi - Float64(x[j])
                dy = yi - Float64(y[j])
                if j != i
                    dzp = g * (zi - Float64(z[j]))
                    r2 = dx * dx + dy * dy + dzp * dzp
                    fac = K_COUL * qj / (r2 * sqrt(r2))
                    ex += g * fac * dx
                    ey += g * fac * dy
                    ez += fac * dzp
                end
                if at_cathode
                    dzp_img = g * (zi + Float64(z[j]))
                    r2_img = dx * dx + dy * dy + dzp_img * dzp_img
                    fac_img = -K_COUL * qj / (r2_img * sqrt(r2_img))
                    ex += g * fac_img * dx
                    ey += g * fac_img * dy
                    ez += fac_img * dzp_img
                end
            end
            out[p, 1] = ex; out[p, 2] = ey; out[p, 3] = ez
        end
        return out
    end

    function run_igf(x, y, z, q, gamma, n; method=:potential_fd, at_cathode=false, bounds=nothing,
                     probe_idx=eachindex(x))
        sc = IGF3D(; grid_size=(n, n, n), at_cathode=at_cathode, field_method=method,
                   fft_flags=SC.FFTW.ESTIMATE)
        solve!(sc, x, y, z, q, gamma; bounds=bounds)
        px = x[probe_idx]; py = y[probe_idx]; pz = z[probe_idx]
        ex, ey, ez = similar(px), similar(py), similar(pz)
        field!(ex, ey, ez, sc, px, py, pz)
        return sc, hcat(Float64.(ex), Float64.(ey), Float64.(ez))
    end

    function count_face_layer(sc, x, y, z)
        n = sc.grid_size
        lo = sc.min_bounds
        invd = inv.(sc.delta)
        cnt = 0
        @inbounds for i in eachindex(x)
            ix, _ = SC._cell(x[i], lo[1], invd[1], n[1])
            iy, _ = SC._cell(y[i], lo[2], invd[2], n[2])
            iz, _ = SC._cell(z[i], lo[3], invd[3], n[3])
            if ix == 0 || ix == n[1] - 2 || iy == 0 || iy == n[2] - 2 || iz == 0 || iz == n[3] - 2
                cnt += 1
            end
        end
        return cnt
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        # 1. Manual's two-particle cathode example (docs/src/igf3d.md:52-71) and free-space control.
        #    3-cell padded bounds place particle 1 on interior node (4,4,4) and particle 2 on (29,29,29).
        xm = [-1e-3, 1e-3]; ym = [-1e-3, 1e-3]; zm = [2e-3, 4e-3]
        qm = [5e-10, 5e-10]; gm = 2.0
        n_man = 32
        d_pad = (2e-3 / (n_man - 7), 2e-3 / (n_man - 7), 2e-3 / (n_man - 7))
        pad3_bounds = ((-1e-3 - 3 * d_pad[1], -1e-3 - 3 * d_pad[2], 2e-3 - 3 * d_pad[3]),
                       ( 1e-3 + 3 * d_pad[1],  1e-3 + 3 * d_pad[2], 4e-3 + 3 * d_pad[3]))

        cath_ratios = zeros(2)
        free_ratio = 0.0
        pad3_ok = true
        for at_cath in (true, false)
            tag = at_cath ? "cathode" : "freespace"
            oracle = pairwise_oracle(xm, ym, zm, qm, gm, 1:2; at_cathode=at_cath)
            for (label, method, bnds) in (("default_auto", :potential_fd, nothing),
                                          ("direct_auto",  :direct,       nothing),
                                          ("pot_pad3",     :potential_fd, pad3_bounds))
                _, E = run_igf(xm, ym, zm, qm, gm, n_man; method=method, at_cathode=at_cath, bounds=bnds)
                for p in 1:2
                    ratio = norm(E[p, :]) / norm(oracle[p, :])
                    rel = norm(E[p, :] .- oracle[p, :]) / norm(oracle[p, :])
                    if at_cath && label == "default_auto"
                        cath_ratios[p] = ratio
                    elseif !at_cath && label == "default_auto" && p == 1
                        free_ratio = ratio
                    elseif label == "pot_pad3" && abs(ratio - 1.0) > 1e-3
                        pad3_ok = false
                    end
                    @printf("MANUAL case=%-9s variant=%-12s p=%d obs_E=(%.4g, %.4g, %.4g) exp_E=(%.4g, %.4g, %.4g) mag_ratio=%.4g rel_err=%.4g derivation=pairwise_Lorentz_Coulomb\n",
                            tag, label, p, E[p, 1], E[p, 2], E[p, 3],
                            oracle[p, 1], oracle[p, 2], oracle[p, 3], ratio, rel)
                end
            end
        end

        # 2. Isolated single charge self-field on corner, face-center, 1-cell-inward and interior nodes.
        n_one = 32; h = 1e-3; q1 = 1e-9
        b_one = ((0.0, 0.0, 0.0), ((n_one - 1) * h, (n_one - 1) * h, (n_one - 1) * h))
        scale = K_COUL * q1 / h^2
        corner_self = 0.0
        for (name, node) in (("corner_1_1_1", (1, 1, 1)),
                             ("face_1_16_16", (1, 16, 16)),
                             ("inward_2_16_16", (2, 16, 16)),
                             ("interior_16_16_16", (16, 16, 16)))
            pos = ((node[1] - 1) * h, (node[2] - 1) * h, (node[3] - 1) * h)
            for method in (:potential_fd, :direct)
                _, E = run_igf([pos[1]], [pos[2]], [pos[3]], [q1], 1.0, n_one;
                               method=method, at_cathode=false, bounds=b_one)
                ex_s, ey_s, ez_s = E[1, 1] / scale, E[1, 2] / scale, E[1, 3] / scale
                if name == "corner_1_1_1" && method == :potential_fd
                    corner_self = ex_s
                end
                @printf("SINGLE node=%-17s method=%-12s self_E_over_kq_h2=(%.4g, %.4g, %.4g) expected=(0, 0, 0) derivation=zero_self_field\n",
                        name, string(method), ex_s, ey_s, ez_s)
            end
        end

        # 3. Spherical Gaussian bunch scaling sweep (sigma = 1 mm, Q = 1 nC, gamma = 1, auto bounds).
        sigma = 1e-3; Qtot = 1e-9
        med_err = Dict{Tuple{Int,Int,Symbol},Float64}()
        for n in (32, 64), N in (1_000, 10_000, 100_000, 1_000_000)
            rng = Xoshiro(20270102)
            x = sigma .* randn(rng, N)
            y = sigma .* randn(rng, N)
            z = sigma .* randn(rng, N)
            q = fill(Qtot / N, N)
            ext = unique([argmin(x), argmax(x), argmin(y), argmax(y), argmin(z), argmax(z)])
            oracle = pairwise_oracle(x, y, z, q, 1.0, ext; at_cathode=false)
            sc_p, Ep = run_igf(x, y, z, q, 1.0, n; method=:potential_fd, probe_idx=ext)
            _,    Ed = run_igf(x, y, z, q, 1.0, n; method=:direct,       probe_idx=ext)
            errs_p = [norm(Ep[k, :] .- oracle[k, :]) / norm(oracle[k, :]) for k in eachindex(ext)]
            errs_d = [norm(Ed[k, :] .- oracle[k, :]) / norm(oracle[k, :]) for k in eachindex(ext)]
            sort!(errs_p); sort!(errs_d)
            med(v) = isodd(length(v)) ? v[(length(v) + 1) ÷ 2] : 0.5 * (v[length(v) ÷ 2] + v[length(v) ÷ 2 + 1])
            mp = med(errs_p); md = med(errs_d)
            med_err[(n, N, :potential_fd)] = mp
            med_err[(n, N, :direct)] = md
            n_face = count_face_layer(sc_p, x, y, z)
            @printf("GAUSS grid=%2d^3 N=%7d pot_med=%.4g pot_max=%.4g dir_med=%.4g face_particles=%d scaling_1.845_n2_over_4N=%.4g derivation=pairwise_Coulomb_at_extremes\n",
                    n, N, mp, errs_p[end], md, n_face, 1.845 * (n / 2)^2 / N)
            if n == 64 && N == 1_000
                lo = (minimum(x), minimum(y), minimum(z))
                hi = (maximum(x), maximum(y), maximum(z))
                dh = (hi .- lo) ./ (n - 7)
                b_pad3 = (lo .- 3 .* dh, hi .+ 3 .* dh)
                _, Ep3 = run_igf(x, y, z, q, 1.0, n; method=:potential_fd, bounds=b_pad3, probe_idx=ext)
                errs_p3 = sort!([norm(Ep3[k, :] .- oracle[k, :]) / norm(oracle[k, :]) for k in eachindex(ext)])
                @printf("GAUSS_PAD3 grid=%2d^3 N=%7d pot_pad3_med=%.4g pot_pad3_max=%.4g dir_med=%.4g derivation=pairwise_Coulomb_at_extremes\n",
                        n, N, med(errs_p3), errs_p3[end], md)
            end
        end

        reproduced = cath_ratios[1] > 1e3 && cath_ratios[2] > 1e3 && free_ratio > 1e3 &&
                     pad3_ok && corner_self > 1.0 && med_err[(64, 1_000, :potential_fd)] > 0.5 &&
                     med_err[(64, 1_000, :direct)] < 5e-3
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |

