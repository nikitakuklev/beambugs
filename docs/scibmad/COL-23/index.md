---
title: "COL-23: Float32 IGF3D potential kernel cancels for flat and very long bunches"
hide:
  - toc
---

# COL-23 — Float32 `IGF3D` potential kernel cancels for flat and very long bunches

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) |
| Discussed in | [[gh:https://github.com/bmad-sim/SpaceCharge.jl/pull/25]]<br>[[gh:https://github.com/bmad-sim/SpaceCharge.jl/pull/28]]<br>[[gh:https://github.com/bmad-sim/SpaceCharge.jl/pull/38]] |
| Source | [`SpaceCharge.jl/src/solvers/igf3d/potential.jl:23-39`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L23-L39)<br>[`28-30`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L28-L30)<br>[`32-36`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/potential.jl#L32-L36)<br>[`SpaceCharge.jl/src/solvers/igf3d/green_functions.jl:11-28`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L11-L28)<br>[`107-116`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L107-L116)<br>[`SpaceCharge.jl/src/solvers/igf3d/igf3d.jl:39`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/igf3d.jl#L39)<br>[`SpaceCharge.jl/docs/src/igf3d.md:18`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/igf3d.md#L18)<br>[`SpaceCharge.jl/docs/src/interface.md:21`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/interface.md#L21)<br>[`100`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/interface.md#L100) |

In single precision (`T=Float32`), the default `IGF3D` solver (`field_method=:potential_fd`) loses accuracy for flat or very long rest-frame bunches because eight-corner differencing of the scalar-potential antiderivative suffers catastrophic cancellation. Comparing against `Float64` solves and the analytic ellipsoidal Gaussian field establishes the expected field, and injecting the `Float64` potential spectrum rounded to `Float32` isolates the error to kernel construction. For a flat photoinjector-like Gaussian bunch (transverse rms width σ_x = 1.000 mm, longitudinal width σ_z = 1.000 µm, Lorentz factor γ = 1.000), `Float32` `:potential_fd` gives 149.4% rms vector field error on 32³ and 1280% on 64³ (growing as (σ_x/σ_z)²), whereas `Float32` `:direct` stays below 1% and exact-kernel injection reduces the axial error below 6 × 10⁻⁴. For very long bunches (γσ_z/σ_x ≥ 1.000 × 10⁴ on 64³), `Float32` `:potential_fd` exceeds 39% rms error while `:direct` returns `NaN`; `Float64` `:potential_fd` stays accurate across all these regimes.

Run `julia COL-23.jl`.

??? example "Reproducer: COL-23.jl"

    [Download COL-23.jl](COL-23.jl)

    ```julia
    # COL-23: Float32 `IGF3D` potential kernel cancels for flat and very long bunches
    #
    # In single precision (`T=Float32`), the default `IGF3D` solver (`field_method=:potential_fd`)
    # loses accuracy for flat or very long rest-frame bunches because eight-corner differencing of the
    # scalar-potential antiderivative suffers catastrophic cancellation. Comparing against `Float64`
    # solves and the analytic ellipsoidal Gaussian field establishes the expected field, and injecting
    # the `Float64` potential spectrum rounded to `Float32` isolates the error to kernel construction.
    # For a flat photoinjector-like Gaussian bunch (transverse rms width σ_x = 1.000 mm, longitudinal
    # width σ_z = 1.000 µm, Lorentz factor γ = 1.000), `Float32` `:potential_fd` gives 149.4% rms
    # vector field error on 32³ and 1280% on 64³ (growing as (σ_x/σ_z)²), whereas `Float32` `:direct`
    # stays below 1% and exact-kernel injection reduces the axial error below 6 × 10⁻⁴. For very long
    # bunches (γσ_z/σ_x ≥ 1.000 × 10⁴ on 64³), `Float32` `:potential_fd` exceeds 39% rms error while
    # `:direct` returns `NaN`; `Float64` `:potential_fd` stays accurate across all these regimes.
    #
    # Compares `Float32` against `Float64` `IGF3D` (`:potential_fd` and `:direct`) on flat photoinjector
    # bunches and very long relativistic bunches with 3-cell padded bounds, checks the `Float64`
    # reference against the exact 3D ellipsoidal Gaussian field integral, and isolates the error to
    # eight-corner cancellation in `potential_green_function` by injecting the `Float64` potential
    # spectrum rounded to `Float32` into the `Float32` solver cache.
    using SpaceCharge, LinearAlgebra, Random, Printf
    const SC = SpaceCharge

    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)

    function gauss_legendre(order::Int)
        offdiag = [j / sqrt(4j * j - 1) for j in 1:order-1]
        ev = eigen(SymTridiagonal(zeros(order), offdiag))
        return ev.values, 2 .* ev.vectors[1, :] .^ 2
    end

    const GL_X, GL_W = gauss_legendre(96)

    # Exact lab-frame electric field of a 3D Gaussian bunch (total charge Q, lab widths sx, sy, sz,
    # Lorentz factor gamma) via the rest-frame ellipsoidal integral with log-shifted substitution
    # t = exp(s) - smin^2 so both small-scale (min sigma) and large-scale (max sigma) regimes are
    # resolved to < 1e-13 across extreme aspect ratios.
    function ellipsoidal_gaussian_field(x, y, z, sx, sy, sz, gamma, Q)
        sx2 = sx * sx; sy2 = sy * sy; szp = gamma * sz; szp2 = szp * szp
        zp = gamma * z
        smin2 = min(sx2, sy2, szp2)
        smax2 = max(sx2, sy2, szp2)
        pref = K_COUL * Q / sqrt(2pi)
        Ix = 0.0; Iy = 0.0; Iz = 0.0
        s_lo = log(smin2)
        s_hi = log(smax2) + 36.0
        half = 0.5 * (s_hi - s_lo)
        mid = 0.5 * (s_hi + s_lo)
        @inbounds for k in eachindex(GL_X)
            s = mid + half * GL_X[k]
            et = exp(s)
            t = et - smin2
            dt = half * GL_W[k] * et
            ax = sx2 + t; ay = sy2 + t; az = szp2 + t
            expo = exp(-0.5 * (x * x / ax + y * y / ay + zp * zp / az))
            denom = sqrt(ax * ay * az)
            w = dt * expo / denom
            Ix += w / ax
            Iy += w / ay
            Iz += w / az
        end
        return (gamma * pref * x * Ix, gamma * pref * y * Iy, pref * zp * Iz)
    end

    function solve_fields(T, method, x, y, z, q, gamma, n, bounds)
        sc = IGF3D(; T=T, grid_size=(n, n, n), field_method=method, fft_flags=SC.FFTW.ESTIMATE)
        xt, yt, zt, qt = T.(x), T.(y), T.(z), T.(q)
        bt = (T.(bounds[1]), T.(bounds[2]))
        solve!(sc, xt, yt, zt, qt, T(gamma); bounds=bt)
        ex, ey, ez = similar(xt), similar(yt), similar(zt)
        field!(ex, ey, ez, sc, xt, yt, zt)
        return sc, hcat(Float64.(ex), Float64.(ey), Float64.(ez))
    end

    function rms_errors(E32, E64)
        tot = sqrt(sum(abs2, E32 .- E64) / sum(abs2, E64))
        ex  = sqrt(sum(abs2, E32[:, 1] .- E64[:, 1]) / sum(abs2, E64[:, 1]))
        ez  = sqrt(sum(abs2, E32[:, 3] .- E64[:, 3]) / sum(abs2, E64[:, 3]))
        return tot, ex, ez
    end

    function padded_bounds(x, y, z, n, pad_cells)
        lo = (minimum(x), minimum(y), minimum(z))
        hi = (maximum(x), maximum(y), maximum(z))
        dh = (hi .- lo) ./ (n - 1 - 2 * pad_cells)
        return (lo .- pad_cells .* dh, hi .+ pad_cells .* dh)
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        # Sanity check: ellipsoidal integral vs closed-form spherical Gaussian at r = (1, 0.5, -0.3) mm.
        sig0 = 1e-3; Q0 = 1e-9
        p0 = (1e-3, 0.5e-3, -0.3e-3)
        rn = sqrt(sum(abs2, p0))
        u0 = rn / (sqrt(2) * sig0)
        erf_u0 = (u0 / sqrt(pi)) * sum(GL_W[k] * exp(-(0.5 * u0 * (GL_X[k] + 1))^2) for k in eachindex(GL_X))
        sph_fac = K_COUL * Q0 * (erf_u0 - (2 / sqrt(pi)) * u0 * exp(-u0^2)) / rn^3
        sph_ref = sph_fac .* p0
        ell_chk = ellipsoidal_gaussian_field(p0..., sig0, sig0, sig0, 1.0, Q0)
        @printf("ORACLE_CHECK spherical_vs_ellipsoidal_rel_err=%.3e expected_lt_1e-13\n",
                norm(collect(ell_chk) .- collect(sph_ref)) / norm(collect(sph_ref)))

        N = 20_000; Qtot = 1e-9; sx = 1e-3
        rng = Xoshiro(20270102)
        ux = randn(rng, N); uy = randn(rng, N); uz = randn(rng, N)
        q = fill(Qtot / N, N)

        # 1. Flat photoinjector bunches (3-cell padded bounds exclude face self-field).
        flat_err_32 = 0.0; flat_err_64 = 0.0; direct_flat_32 = 0.0
        for (n, sz) in ((32, 1e-3), (32, 1e-5), (32, 3e-6), (32, 1e-6), (32, 3e-7), (64, 1e-6))
            x = sx .* ux; y = sx .* uy; z = sz .* uz
            bnds = padded_bounds(x, y, z, n, 3)
            _, Ep64 = solve_fields(Float64, :potential_fd, x, y, z, q, 1.0, n, bnds)
            _, Ep32 = solve_fields(Float32, :potential_fd, x, y, z, q, 1.0, n, bnds)
            _, Ed64 = solve_fields(Float64, :direct,       x, y, z, q, 1.0, n, bnds)
            _, Ed32 = solve_fields(Float32, :direct,       x, y, z, q, 1.0, n, bnds)
            ptot, pex, pez = rms_errors(Ep32, Ep64)
            dtot, _, _     = rms_errors(Ed32, Ed64)
            if n == 32 && sz == 1e-6
                flat_err_32 = ptot; direct_flat_32 = dtot
            elseif n == 64 && sz == 1e-6
                flat_err_64 = ptot
            end
            @printf("FLAT grid=%2d^3 sz=%7.1e aspect=%7.1e f32_pot_rms=(tot=%.4g, Ex=%.4g, Ez=%.4g) f32_dir_rms=%.4g derivation=same_method_Float64_reference\n",
                    n, sz, sz / sx, ptot, pex, pez, dtot)
            if sz == 1e-6
                sub = 1:2000
                Eex = zeros(length(sub), 3)
                for k in sub
                    exk, eyk, ezk = ellipsoidal_gaussian_field(x[k], y[k], z[k], sx, sx, sz, 1.0, Qtot)
                    Eex[k, 1] = exk; Eex[k, 2] = eyk; Eex[k, 3] = ezk
                end
                f64_phys = sqrt(sum(abs2, Ep64[sub, :] .- Eex) / sum(abs2, Eex))
                f32_phys = sqrt(sum(abs2, Ep32[sub, :] .- Eex) / sum(abs2, Eex))
                @printf("FLAT_ANALYTIC grid=%2d^3 sz=%7.1e f64_pot_vs_exact=%.4g f32_pot_vs_exact=%.4g derivation=ellipsoidal_Gaussian_integral\n",
                        n, sz, f64_phys, f32_phys)
            end
        end

        # 2. Very long relativistic bunches (sx = sy = sz = 1 mm, varying gamma).
        long_err_64 = 0.0; long_dir_nan = false
        for (n, gamma) in ((32, 1e3), (64, 1e3), (32, 1e4), (64, 1e4), (128, 1e4), (32, 1e5), (64, 1e5))
            x = sx .* ux; y = sx .* uy; z = sx .* uz
            bnds = padded_bounds(x, y, z, n, 3)
            _, Ep64 = solve_fields(Float64, :potential_fd, x, y, z, q, gamma, n, bnds)
            _, Ep32 = solve_fields(Float32, :potential_fd, x, y, z, q, gamma, n, bnds)
            _, Ed32 = solve_fields(Float32, :direct,       x, y, z, q, gamma, n, bnds)
            ptot, pex, pez = rms_errors(Ep32, Ep64)
            n_nan_dir = count(!isfinite, Ed32)
            if n == 64 && gamma == 1e4
                long_err_64 = ptot
                long_dir_nan = n_nan_dir > 0
            end
            @printf("LONG grid=%3d^3 aspect=%7.1e f32_pot_rms=(tot=%.4g, Ex=%.4g, Ez=%.4g) f32_dir_nonfinite=%d/%d derivation=same_method_Float64_reference\n",
                    n, gamma, ptot, pex, pez, n_nan_dir, length(Ed32))
        end

        # 3. Kernel-cancellation isolation: compare Float32 vs Float64 potential kernels directly and
        #    inject the Float64 potential spectrum rounded to Float32 into the Float32 solver cache.
        inj_drop_ok = true
        for (n, sz) in ((32, 1e-5), (32, 1e-6), (64, 1e-6))
            x = sx .* ux; y = sx .* uy; z = sz .* uz
            bnds = padded_bounds(x, y, z, n, 3)
            s64, Ep64 = solve_fields(Float64, :potential_fd, x, y, z, q, 1.0, n, bnds)
            s32, Ep32 = solve_fields(Float32, :potential_fd, x, y, z, q, 1.0, n, bnds)
            _, _, ez_pkg = rms_errors(Ep32, Ep64)

            w64 = SC._get_workspace(s64; fft_flags=SC.FFTW.ESTIMATE)
            w32 = SC._get_workspace(s32; fft_flags=SC.FFTW.ESTIMATE)
            SC._potential_green!(s64, w64, (0.0, 0.0, 0.0))
            SC._potential_green!(s32, w32, (0f0, 0f0, 0f0))
            g64 = w64.octant
            g32 = Float64.(w32.octant)
            krel = sort!(vec(abs.(g32 .- g64) ./ abs.(g64)))
            kmed = krel[length(krel) ÷ 2]
            kmax = krel[end]

            s64m = IGF3D(; T=Float64, grid_size=(n, n, n), field_method=:potential_fd, fft_flags=SC.FFTW.ESTIMATE)
            s64m.min_bounds = Float64.(s32.min_bounds)
            s64m.max_bounds = Float64.(s32.max_bounds)
            s64m.delta = Float64.(s32.delta)
            s64m.gamma = 1.0
            w64m = SC._get_workspace(s64m; fft_flags=SC.FFTW.ESTIMATE)
            spec64 = similar(w64m.product)
            SC._green_spectrum!(spec64, s64m, w64m, 0, (0.0, 0.0, 0.0))
            w32.free_cache.spectra = (ComplexF32.(spec64),)
            w32.free_cache.key = (s32.delta, s32.gamma, (0f0, 0f0, 0f0))
            solve!(s32, 1f0)
            xt, yt, zt = Float32.(x), Float32.(y), Float32.(z)
            ex, ey, ez = similar(xt), similar(yt), similar(zt)
            field!(ex, ey, ez, s32, xt, yt, zt)
            E_inj = hcat(Float64.(ex), Float64.(ey), Float64.(ez))
            _, _, ez_inj = rms_errors(E_inj, Ep64)
            if sz == 1e-6 && !(ez_inj < 1e-3 && ez_pkg > 1.0)
                inj_drop_ok = false
            end
            @printf("INJECT grid=%2d^3 sz=%7.1e kernel_rel_med=%.4g kernel_rel_max=%.4g Ez_err_pkg_f32=%.4g Ez_err_exact_kernel_f32=%.4g derivation=Float64_spectrum_rounded_to_Float32\n",
                    n, sz, kmed, kmax, ez_pkg, ez_inj)
        end

        reproduced = flat_err_32 > 0.5 && flat_err_64 > 5.0 && direct_flat_32 < 1e-2 &&
                     long_err_64 > 0.2 && long_dir_nan && inj_drop_ok
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |

