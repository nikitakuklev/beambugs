---
title: "COL-08: Cathode-image field loses Float64 accuracy at large distance/cell ratio"
hide:
  - toc
---

# COL-08 — Cathode-image field loses Float64 accuracy at large distance/cell ratio

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) |
| Discussed in | [[gh:https://github.com/bmad-sim/SpaceCharge.jl/pull/25]]<br>[[gh:https://github.com/bmad-sim/SpaceCharge.jl/pull/28]] |
| Source | [`SpaceCharge.jl/src/solvers/igf3d/potential.jl:19,34-36`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L19-L36)<br>[`SpaceCharge.jl/src/solvers/igf3d/green_functions.jl:11-28`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L11-L28)<br>[`43`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L43)<br>[`60,65-70`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L60-L70)<br>[`112-115`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L112-L115)<br>[`SpaceCharge.jl/src/solvers/igf3d/solve.jl:20-41`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/solve.jl#L20-L41)<br>[`igf3d/potential.jl:12-13`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L12-L13)<br>[`igf3d/green_functions.jl:143-152,164-170`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L143-L170)<br>[`igf3d/green_functions.jl:60`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L60)<br>[`igf3d/green_functions.jl:65-70`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L65-L70)<br>[`igf3d/potential.jl:19`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L19)<br>[`igf3d/green_functions.jl:112-115`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L112-L115)<br>[`igf3d/green_functions.jl:11-28`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L11-L28)<br>[`igf3d/potential.jl:34-36`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L34-L36)<br>[`igf3d/green_functions.jl:43`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L43) |

`IGF3D` with `at_cathode=true` loses accuracy when the cathode image is far away compared with the mesh-cell size, producing spurious fields under both `:potential_fd` (default) and `:direct`. Symmetry requires zero transverse field for an on-axis source, and cell quadrature and 256-bit kernel evaluation give the exact image field. For 1.000 nC at node (16, 16, 16), 1.000 cm from the cathode on a 32³ Float64 mesh with 1.000 µm cells, the relative vector error is 1.191 × 10⁻² under `:potential_fd` and 5.978 × 10⁻³ under `:direct` (exact axial field −2.240 × 10⁴ V/m). In Float32, the spurious `:potential_fd` image field for a 1.000 mm Gaussian bunch grows with distance to 4.457 × 10⁴ V/m at 2.600 m (exact 0.3325 V/m); Float64 errors stay below 10⁻⁷ within 100 cell widths.

Run `julia COL-08.jl`.

??? example "Reproducer: COL-08.jl"

    [Download COL-08.jl](COL-08.jl)

    ```julia
    # COL-08: Cathode-image field loses Float64 accuracy at large distance/cell ratio
    #
    # `IGF3D` with `at_cathode=true` loses accuracy when the cathode image is far away compared with
    # the mesh-cell size, producing spurious fields under both `:potential_fd` (default) and `:direct`.
    # Symmetry requires zero transverse field for an on-axis source, and cell quadrature and 256-bit
    # kernel evaluation give the exact image field. For 1.000 nC at node (16, 16, 16), 1.000 cm from
    # the cathode on a 32³ Float64 mesh with 1.000 µm cells, the relative vector error is 1.191 × 10⁻²
    # under `:potential_fd` and 5.978 × 10⁻³ under `:direct` (exact axial field −2.240 × 10⁴ V/m). In
    # Float32, the spurious `:potential_fd` image field for a 1.000 mm Gaussian bunch grows with
    # distance to 4.457 × 10⁴ V/m at 2.600 m (exact 0.3325 V/m); Float64 errors stay below 10⁻⁷ within
    # 100 cell widths.
    #
    # Part A puts 1.000 nC at corner node (1, 1, 1) and interior node (16, 16, 16) on a 32³ Float64
    # `IGF3D` mesh with 1.000 µm cells at z₀ = 1.000 cm and compares the isolated cathode-image field
    # under both `:potential_fd` and `:direct` against 14³-point Gauss–Legendre cell quadrature; it
    # also checks the unused final planes of the shifted `:direct` kernel and the effect of zeroing
    # them. Part B spreads 1.000 nC over a 16³ mesh at three cell sizes (2z₀/d = 2 × 10⁴, 2 × 10³,
    # 2 × 10²) and compares both methods against 256-bit evaluation of each method's exact kernel
    # formula, plus single-cell checks against direct quadrature. Part C measures the Float64 and
    # Float32 `:potential_fd` image error for a 1.000 mm spherical Gaussian bunch from 2.600 cm to
    # 2.600 m from the cathode.
    using SpaceCharge, LinearAlgebra, Random, Printf
    const SC = SpaceCharge

    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)
    const Q = 1e-9
    const Z0 = 0.01

    function gauss_legendre(order::Int)
        offdiag = [j / sqrt(4j * j - 1) for j in 1:order-1]
        ev = eigen(SymTridiagonal(zeros(order), offdiag))
        return ev.values, 2 .* ev.vectors[1, :] .^ 2
    end

    const GL_X, GL_W = gauss_legendre(14)

    # Coulomb field of a uniformly charged box of side d centered at the origin, evaluated at r.
    function boxfield(r, d, q)
        e = zeros(3)
        for i in eachindex(GL_X), j in eachindex(GL_X), k in eachindex(GL_X)
            v = (r[1] - 0.5 * GL_X[i] * d[1],
                 r[2] - 0.5 * GL_X[j] * d[2],
                 r[3] - 0.5 * GL_X[k] * d[3])
            invr3 = (v[1]^2 + v[2]^2 + v[3]^2)^(-1.5)
            w = 0.125 * GL_W[i] * GL_W[j] * GL_W[k] * invr3
            e[1] += w * v[1]
            e[2] += w * v[2]
            e[3] += w * v[3]
        end
        return K_COUL * q .* e
    end

    # Exact 256-bit antiderivatives matching SpaceCharge's field_green_function and potential_green_function.
    fprim(x, y, z) = (r = sqrt(x^2 + y^2 + z^2);
                      x * atan(y * z / (r * x)) - z * log(r + y) + y * log((r - z) / (r + z)) / 2)
    pprim(x, y, z) = (r = sqrt(x^2 + y^2 + z^2);
                      -x^2 / 2 * atan(y * z / (x * r)) - y^2 / 2 * atan(x * z / (y * r)) -
                      z^2 / 2 * atan(x * y / (z * r)) + y * z * log(x + r) +
                      x * z * log(y + r) + x * y * log(z + r))

    function bigkernel(f, n, h, off)
        H = big.(h)
        o = big(off)
        c(i, l) = (big(i) - n - big(1) / 2) * H[l]
        C = [f(c(i, 1), c(j, 2), c(k, 3) + o) for i in 1:2n, j in 1:2n, k in 1:2n]
        V = prod(H)
        return [Float64((C[i+1, j+1, k+1] - C[i, j+1, k+1] - C[i+1, j, k+1] - C[i+1, j+1, k] +
                         C[i+1, j, k] + C[i, j+1, k] + C[i, j, k+1] - C[i, j, k]) / V)
                for i in 1:2n-1, j in 1:2n-1, k in 1:2n-1]
    end

    # Direct O(N^2) spatial convolution (no FFT) against negated z-reversed image charge.
    function convolve_direct(G, rho)
        n = size(rho, 1)
        out = zeros(size(rho))
        for I in CartesianIndices(rho)
            s = 0.0
            for J in CartesianIndices(rho)
                s += G[I[1] - J[1] + n, I[2] - J[2] + n, I[3] - J[3] + n] * rho[J]
            end
            out[I] = K_COUL * s
        end
        return out
    end

    # Second-order finite-difference stencil matching SpaceCharge's _potential_difference.
    function fd_stencil(phi, h)
        n = size(phi, 1)
        E = zeros(n, n, n, 3)
        for I in CartesianIndices(phi), d in 1:3
            s = CartesianIndex(ntuple(k -> k == d ? 1 : 0, 3))
            i = I[d]
            E[I, d] = (i == 1 ? 3 * phi[I] - 4 * phi[I+s] + phi[I+2s] :
                       i == n ? -phi[I-2s] + 4 * phi[I-s] - 3 * phi[I] :
                       phi[I-s] - phi[I+s]) / (2 * h[d])
        end
        return E
    end

    function solve_image_part(T, method, xs, ys, zs, qs, px, py, pz, n, bounds)
        e_both = map((true, false)) do cath
            s = IGF3D(; T = T, grid_size = (n, n, n), at_cathode = cath,
                      field_method = method, fft_flags = SC.FFTW.ESTIMATE)
            solve!(s, xs, ys, zs, qs, T(1); bounds = bounds)
            ex, ey, ez = similar(px), similar(py), similar(pz)
            field!(ex, ey, ez, s, px, py, pz)
            return s, hcat(Float64.(ex), Float64.(ey), Float64.(ez))
        end
        return e_both[1][2] .- e_both[2][2], e_both[1][1], e_both[2][2]
    end

    # Exact electric field of a spherical Gaussian bunch of total charge q and radius sigma at displacement r.
    function spherical_gaussian_field(r, sigma, q)
        r2 = r[1]^2 + r[2]^2 + r[3]^2
        rn = sqrt(r2)
        u = rn / (sqrt(2) * sigma)
        # For u >= 6, erf(u) - (2/sqrt(pi))*u*exp(-u^2) = 1 to < 1e-16.
        enclosed = if u >= 6.0
            1.0
        else
            # 14-point Gauss-Legendre quadrature for erf(u) = (2/sqrt(pi)) * int_0^u exp(-t^2) dt.
            erf_u = (u / sqrt(pi)) * sum(GL_W[k] * exp(-(0.5 * u * (GL_X[k] + 1))^2) for k in eachindex(GL_X))
            erf_u - (2 / sqrt(pi)) * u * exp(-u^2)
        end
        fac = K_COUL * q * enclosed / (rn * r2)
        return (fac * r[1], fac * r[2], fac * r[3])
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        setprecision(BigFloat, 256)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        # Part A: 32^3, 1 um cells, 1 nC at corner (1,1,1) and interior (16,16,16), z0 = 1 cm.
        n = 32
        d = 1e-6
        boundsA = ((0.0, 0.0, Z0), ((n - 1) * d, (n - 1) * d, Z0 + (n - 1) * d))
        maxA = Dict{Symbol,Float64}()
        for method in (:potential_fd, :direct), node in ((1, 1, 1), (16, 16, 16))
            p = ((node[1] - 1) * d, (node[2] - 1) * d, Z0 + (node[3] - 1) * d)
            img, s, _ = solve_image_part(Float64, method, [p[1]], [p[2]], [p[3]], [Q],
                                         [p[1]], [p[2]], [p[3]], n, boundsA)
            ex = boxfield([0.0, 0.0, 2 * p[3]], s.delta, -Q)
            rel = norm(vec(img) .- ex) / norm(ex)
            maxA[method] = max(get(maxA, method, 0.0), rel)
            @printf("PART_A method=%-12s node=%-10s image_E=(%.5g, %.5g, %.8g) exact_Ez=%.8g rel_vec_err=%.4g derivation=14pt_GL_cell_quadrature\n",
                    string(method), string(node), img[1], img[2], img[3], ex[3], rel)
        end

        # Part A': unused final planes in shifted :direct kernel vs :potential_fd kernel.
        sA = IGF3D(; grid_size = (n, n, n), at_cathode = true, field_method = :direct,
                   cache_green = false, fft_flags = SC.FFTW.ESTIMATE)
        solve!(sA, [0.0], [0.0], [Z0], [Q], 1.0; bounds = boundsA)
        w = SC._get_workspace(sA; fft_flags = SC.FFTW.ESTIMATE)
        offA = (0.0, 0.0, sA.min_bounds[3] + sA.max_bounds[3])
        SC._charge_transform!(sA, w, w.pruned, true)
        rhat = copy(w.rhohat)
        raw = zeros(3); clean = zeros(3); padmax = zeros(3); usemax = zeros(3)
        gg = similar(w.pad); tmp = similar(w.pad); cc = similar(w.rhohat); res = similar(w.pad)
        back = SC.AbstractFFTs.plan_brfft(cc, 2n)
        for c in 1:3
            SC.get_green_function!(gg, sA.delta, 1.0, c; offset = offA, temp = tmp)
            padmax[c] = max(maximum(abs, gg[end, :, :]), maximum(abs, gg[:, end, :]), maximum(abs, gg[:, :, end]))
            usemax[c] = maximum(abs, gg[1:end-1, 1:end-1, 1:end-1])
            for zero_pad in (false, true)
                zero_pad && (gg[end, :, :] .= 0; gg[:, end, :] .= 0; gg[:, :, end] .= 0)
                mul!(cc, w.forward, gg)
                cc .*= rhat
                mul!(res, back, cc)
                (zero_pad ? clean : raw)[c] = K_COUL / length(res) * res[n, n, n]
            end
        end
        ex1 = boxfield([0.0, 0.0, 2 * Z0], sA.delta, -Q)
        rel_raw = norm(raw .- ex1) / norm(ex1)
        rel_clean = norm(clean .- ex1) / norm(ex1)
        fill!(w.pad, 0)
        SC._potential_green!(sA, w, offA)
        pot_padmax = max(maximum(abs, w.pad[end, :, :]), maximum(abs, w.pad[:, end, :]), maximum(abs, w.pad[:, :, end]))
        @printf("PART_A_PAD direct_unused_max=(%.4g, %.4g, %.4g) direct_used_max=(%.4g, %.4g, %.4g) potential_unused_max=%.4g\n",
                padmax..., usemax..., pot_padmax)
        @printf("PART_A_ZERO direct_as_built_rel=%.4g direct_padding_zeroed_rel=%.4g expected_near_0 derivation=14pt_GL_cell_quadrature\n",
                rel_raw, rel_clean)

        # Part B: 16^3, 1 nC spread randomly over all nodes, Float64, vs 256-bit exact kernel formulas.
        nb = 16
        worstB = Dict{Tuple{Symbol,Float64},Float64}()
        for db in (1e-6, 1e-5, 1e-4)
            bb = ((0.0, 0.0, Z0), ((nb - 1) * db, (nb - 1) * db, Z0 + (nb - 1) * db))
            Random.seed!(3)
            rho = Q .* rand(nb, nb, nb) ./ nb^3
            irho = -reverse(rho; dims = 3)
            h = (db, db, db)
            offB = bb[1][3] + bb[2][3]
            dref = cat((convolve_direct(bigkernel(f, nb, h, offB), irho)
                        for f in (fprim, (x, y, z) -> fprim(y, z, x), (x, y, z) -> fprim(z, x, y)))...; dims = 4)
            pref = fd_stencil(convolve_direct(bigkernel(pprim, nb, h, offB), irho), h)
            xs = [((i - 1) * db) for i in 1:nb, j in 1:nb, k in 1:nb][:]
            ys = [((j - 1) * db) for i in 1:nb, j in 1:nb, k in 1:nb][:]
            zs = [(Z0 + (k - 1) * db) for i in 1:nb, j in 1:nb, k in 1:nb][:]
            for (method, ref) in ((:potential_fd, pref), (:direct, dref))
                img, _, _ = solve_image_part(Float64, method, xs, ys, zs, vec(rho), xs, ys, zs, nb, bb)
                R = reshape(ref, :, 3)
                S = maximum(abs, R[:, 3])
                e = [maximum(abs, img[:, c] .- R[:, c]) / S for c in 1:3]
                worstB[(method, db)] = maximum(e)
                @printf("PART_B method=%-12s d=%.1g 2z0_over_d=%.1g err_over_maxEz=(%.4g, %.4g, %.4g) derivation=256bit_exact_kernel\n",
                        string(method), db, 2 * Z0 / db, e...)
            end
        end

        # Single far cell check (no FFT): Float64 antiderivative vs 256-bit vs 14^3 Gauss-Legendre quadrature.
        cell8(f, c, dd) = sum(p * q * r * f(c[1] + p * dd / 2, c[2] + q * dd / 2, c[3] + r * dd / 2)
                              for p in (-1, 1), q in (-1, 1), r in (-1, 1)) / dd^3
        gl_ex = sum(0.125 * GL_W[i] * GL_W[j] * GL_W[k] * (1e-6 + 0.5e-6 * GL_X[i]) /
                    ((1e-6 + 0.5e-6 * GL_X[i])^2 + (0.5e-6 * GL_X[j])^2 + (0.02 + 0.5e-6 * GL_X[k])^2)^1.5
                    for i in eachindex(GL_X), j in eachindex(GL_X), k in eachindex(GL_X))
        gl_phi = sum(0.125 * GL_W[i] * GL_W[j] * GL_W[k] /
                     sqrt((1e-6 + 0.5e-6 * GL_X[i])^2 + (1e-6 + 0.5e-6 * GL_X[j])^2 + (0.02 + 0.5e-6 * GL_X[k])^2)
                     for i in eachindex(GL_X), j in eachindex(GL_X), k in eachindex(GL_X))
        @printf("CELL_ORACLE field_Ex Float64=%.10g 256bit=%.10g GL14=%.10g\n",
                cell8(SC.field_green_function, (1e-6, 0.0, 0.02), 1e-6),
                Float64(cell8(fprim, big.((1e-6, 0.0, 0.02)), big(1e-6))), gl_ex)
        @printf("CELL_ORACLE pot_1_r  Float64=%.10g 256bit=%.10g GL14=%.10g\n",
                cell8(SC.potential_green_function, (1e-6, 1e-6, 0.02), 1e-6),
                Float64(cell8(pprim, big.((1e-6, 1e-6, 0.02)), big(1e-6))), gl_phi)

        # Part C: Float64 vs Float32 severity for a 1.000 mm spherical Gaussian bunch under default :potential_fd.
        sigma = 1e-3
        coords = range(-4 * sigma, 4 * sigma; length = n)
        wt = exp.(-coords .^ 2 ./ (2 * sigma^2))
        wt ./= sum(wt)
        grid3(f) = [f(i, j, k) for i in 1:n, j in 1:n, k in 1:n][:]
        qn = grid3((i, j, k) -> Q * wt[i] * wt[j] * wt[k])
        probes = [(a * sigma, b * sigma, c * sigma) for a in (-1.5, 0.4, 2.1) for b in (-0.9, 1.6) for c in (-1.0, 0.8)]
        f32_worst = 0.0
        for zc in (0.026, 0.26, 1.0, 2.6)
            exact = reduce(vcat, [collect(spherical_gaussian_field((p[1], p[2], 2 * zc + p[3]), sigma, -Q))' for p in probes])
            exact_max = maximum(abs, exact)
            for T in (Float64, Float32)
                bC = (T.((-4 * sigma, -4 * sigma, zc - 4 * sigma)), T.((4 * sigma, 4 * sigma, zc + 4 * sigma)))
                xs = T.(grid3((i, j, k) -> coords[i]))
                ys = T.(grid3((i, j, k) -> coords[j]))
                zs = clamp.(T.(grid3((i, j, k) -> zc + coords[k])), bC[1][3], bC[2][3])
                px = T[p[1] for p in probes]; py = T[p[2] for p in probes]; pz = T[zc + p[3] for p in probes]
                img, _, free = solve_image_part(T, :potential_fd, xs, ys, zs, T.(qn), px, py, pz, n, bC)
                err_max = maximum(abs, img .- exact)
                rel_self = err_max / maximum(abs, free)
                T === Float32 && zc == 2.6 && (f32_worst = err_max)
                @printf("PART_C_GAUSS %-7s z0=%-5g exact_img=%.4g err=%.4g err_over_self=%.4g derivation=spherical_Gaussian_image\n",
                        string(T), zc, exact_max, err_max, rel_self)
            end
        end

        reproduced = maxA[:potential_fd] > 1e-3 && maxA[:direct] > 1e-3 &&
                     worstB[(:potential_fd, 1e-6)] > 1e-2 && worstB[(:direct, 1e-6)] > 1e-2 &&
                     f32_worst > 1e4
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">FFT contamination from unused shifted-kernel padding planes</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float64, serial |
| Found<br><small class="bb-scope">eight-corner cancellation in the shifted kernel</small> | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SpaceCharge 1.3.0 (`ae3046330572`), source, Julia 1.13.2, CPU, Float64, serial |

