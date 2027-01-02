---
title: "COL-26: BarnesHutSC in Float32 overflows r⁻⁷ and r⁻⁹ for micron-scale cells"
hide:
  - toc
---

# COL-26 — `BarnesHutSC` in Float32 overflows `r⁻⁷` and `r⁻⁹` for micron-scale cells

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) |
| Source | [`SpaceCharge.jl/src/solvers/barnes_hut/multipole.jl:2-5`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/multipole.jl#L2-L5)<br>[`13`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/multipole.jl#L13)<br>[`24,37-39`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/multipole.jl#L24-L39)<br>[`43,67-69`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/multipole.jl#L43-L69)<br>[`SpaceCharge.jl/src/solvers/barnes_hut/barnes_hut.jl:98-100`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/barnes_hut.jl#L98-L100)<br>[`SpaceCharge.jl/docs/src/barnes-hut.md:14,17`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/barnes-hut.md#L14-L17)<br>[`SpaceCharge.jl/test/runtests.jl:43-44`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/test/runtests.jl#L43-L44)<br>[`SpaceCharge.jl/test/barnes_hut.jl:5,25`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/test/barnes_hut.jl#L5-L25) |

In single precision (`T=Float32`), `BarnesHutSC` evaluates multipole powers r⁻⁷ (default `order=2`) and r⁻⁹ (`order=3`) in unscaled SI metres, overflowing `floatmax(Float32)` (3.403 × 10³⁸) and returning all `NaN` once leaf sides fall below about 2 µm (`order=2`) or 30 µm (`order=3`). For a 4000-particle spherical Gaussian bunch at Lorentz factor γ = 1.000, `Float32` yields 12,000 of 12,000 non-finite components for rms width σ ≤ 2.000 µm (`order=2`) and σ ≤ 30.00 µm (`order=3`), whereas `Float64` stays finite and scale-invariant against the analytic field. A relativistic micron bunch (σ_x = σ_y = 1.000 µm, σ_z = 10.00 µm, γ = 1000) is finite in `Float32` only while under-resolved at `max_roots=64` and becomes all `NaN` at `max_roots=32768`. `Float64`, `order` 0 or 1, and millimetre-scale `Float32` bunches stay finite, matching `Float64` within 5.603 × 10⁻⁷.

Run `julia COL-26.jl`.

??? example "Reproducer: COL-26.jl"

    [Download COL-26.jl](COL-26.jl)

    ```julia
    # COL-26: `BarnesHutSC` in Float32 overflows `r⁻⁷` and `r⁻⁹` for micron-scale cells
    #
    # In single precision (`T=Float32`), `BarnesHutSC` evaluates multipole powers r⁻⁷ (default
    # `order=2`) and r⁻⁹ (`order=3`) in unscaled SI metres, overflowing `floatmax(Float32)`
    # (3.403 × 10³⁸) and returning all `NaN` once leaf sides fall below about 2 µm (`order=2`) or
    # 30 µm (`order=3`). For a 4000-particle spherical Gaussian bunch at Lorentz factor γ = 1.000,
    # `Float32` yields 12,000 of 12,000 non-finite components for rms width σ ≤ 2.000 µm (`order=2`)
    # and σ ≤ 30.00 µm (`order=3`), whereas `Float64` stays finite and scale-invariant against the
    # analytic field. A relativistic micron bunch (σ_x = σ_y = 1.000 µm, σ_z = 10.00 µm, γ = 1000) is
    # finite in `Float32` only while under-resolved at `max_roots=64` and becomes all `NaN` at
    # `max_roots=32768`. `Float64`, `order` 0 or 1, and millimetre-scale `Float32` bunches stay
    # finite, matching `Float64` within 5.603 × 10⁻⁷.
    #
    # Checks direct `Float32` `inv7` and `inv9` overflow radii, sweeps a 4000-particle spherical
    # Gaussian bunch from σ = 1.000 mm down to 0.1000 µm across multipole orders 0 through 3 in
    # `Float32` and `Float64` (checking `Float64` scale invariance against the analytic spherical
    # Gaussian field), and tests a relativistic micron bunch at `max_roots = 64` versus `32768`.
    using SpaceCharge, LinearAlgebra, Random, Printf
    const SC = SpaceCharge

    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)

    # Analytic radial field of a spherical Gaussian bunch:
    # E(r) = k Q (erf(r/(sqrt(2) s)) - sqrt(2/pi) (r/s) exp(-r^2/(2 s^2))) r / r^3.
    function erf_series(t)
        s = 0.0; term = t; t2 = t * t
        for k in 0:80
            s += term / (2k + 1)
            term *= -t2 / (k + 1)
            abs(term) < 1e-17 * abs(s) && break
        end
        return (2 / sqrt(pi)) * s
    end

    function spherical_oracle(x, y, z, s, Q)
        n = length(x)
        out = zeros(Float64, n, 3)
        inv_sqrt2 = inv(sqrt(2.0))
        c = sqrt(2.0 / pi)
        @inbounds for i in 1:n
            r2 = x[i]^2 + y[i]^2 + z[i]^2
            if r2 > 0
                r = sqrt(r2)
                u = r / s
                enc = erf_series(u * inv_sqrt2) - c * u * exp(-0.5 * u * u)
                fac = K_COUL * Q * enc / (r2 * r)
                out[i, 1] = fac * x[i]
                out[i, 2] = fac * y[i]
                out[i, 3] = fac * z[i]
            end
        end
        return out
    end

    function run_bh(T, x, y, z, q, gamma; depth=3, order=2, max_roots=64)
        sc = BarnesHutSC(; T=T, depth=depth, order=order, max_roots=max_roots)
        xt, yt, zt, qt = T.(x), T.(y), T.(z), T.(q)
        solve!(sc, xt, yt, zt, qt, T(gamma))
        ex, ey, ez = similar(xt), similar(yt), similar(zt)
        field!(ex, ey, ez, sc, xt, yt, zt)
        nf = count(!isfinite, ex) + count(!isfinite, ey) + count(!isfinite, ez)
        h_leaf = Float64(sc.params.h0) / (1 << sc.params.depth)
        return sc, nf, h_leaf, hcat(Float64.(ex), Float64.(ey), Float64.(ez))
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        # 1. Exact IEEE-754 Float32 overflow thresholds for r^-7 and r^-9 in SI metres.
        r7_lim = Float64(floatmax(Float32))^(-1 / 7)
        r9_lim = Float64(floatmax(Float32))^(-1 / 9)
        r2u = 2.0f-6
        inv2_2 = 1.0f0 / (r2u^2 + floatmin(Float32))
        inv3_2 = inv2_2 / sqrt(r2u^2 + floatmin(Float32))
        inv7_2 = inv3_2 * inv2_2 * inv2_2
        r40u = 40.0f-6
        inv2_40 = 1.0f0 / (r40u^2 + floatmin(Float32))
        inv3_40 = inv2_40 / sqrt(r40u^2 + floatmin(Float32))
        inv9_40 = inv3_40 * inv2_40 * inv2_40 * inv2_40
        @printf("THRESH floatmax_f32=%.4g r7_lim_m=%.4g r9_lim_m=%.4g inv7_at_2um=%.4g inv9_at_40um=%.4g expected=finite derivation=IEEE754_Float32_range\n",
                Float64(floatmax(Float32)), r7_lim, r9_lim, inv7_2, inv9_40)

        N = 4000; Qtot = 1e-9; total = 3 * N
        rng = Xoshiro(20270102)
        ux = randn(rng, N); uy = randn(rng, N); uz = randn(rng, N)
        q = fill(Qtot / N, N)

        # 2. Spherical Gaussian scale sweep (gamma = 1), orders 0..3 in Float32 vs Float64.
        nf_o01_all = 0; nf_f64_all = 0
        nf_o3_30u = 0; nf_o2_2u = 0; nf_o2_1u = 0; nf_1mm = 0
        max_finite_rel = 0.0
        for sigma in (1e-3, 1e-4, 3e-5, 1e-5, 3e-6, 2e-6, 1e-6, 1e-7)
            x = sigma .* ux; y = sigma .* uy; z = sigma .* uz
            nfs = Int[]; rels = Float64[]
            nf64 = 0; h_leaf = 0.0; E64_o2 = nothing
            for order in 0:3
                _, nf32, hl, E32 = run_bh(Float32, x, y, z, q, 1.0; depth=3, order=order, max_roots=64)
                _, n64,  _,  E64 = run_bh(Float64, x, y, z, q, 1.0; depth=3, order=order, max_roots=64)
                h_leaf = hl
                nf64 += n64
                push!(nfs, nf32)
                rel = nf32 == 0 ? norm(E32 .- E64) / norm(E64) : NaN
                push!(rels, rel)
                if order <= 1; nf_o01_all += nf32; end
                if order == 2; E64_o2 = E64; end
                if nf32 == 0 && order >= 2 && rel > max_finite_rel; max_finite_rel = rel; end
            end
            nf_f64_all += nf64
            if sigma == 1e-3; nf_1mm = sum(nfs); end
            if sigma == 3e-5; nf_o3_30u = nfs[4]; end
            if sigma == 2e-6; nf_o2_2u = nfs[3]; end
            if sigma == 1e-6; nf_o2_1u = nfs[3]; end
            an_note = ""
            if sigma in (1e-3, 1e-6)
                E_an = spherical_oracle(x, y, z, sigma, Qtot)
                an_note = @sprintf(" f64_o2_vs_analytic=%.4g", norm(E64_o2 .- E_an) / norm(E_an))
            end
            @printf("SPHERE sigma=%7.1e leaf=%9.3e f32_nf=(o0=%d, o1=%d, o2=%d, o3=%d)/%d f64_nf=%d expected_nf=0 f32_vs_f64_o2=%.4g f32_vs_f64_o3=%.4g%s derivation=Float64_same_method_and_spherical_Gaussian\n",
                    sigma, h_leaf, nfs[1], nfs[2], nfs[3], nfs[4], total, nf64, rels[3], rels[4], an_note)
        end

        # 3. Relativistic micron bunch (sx = sy = 1 um, sz = 10 um, gamma = 1000):
        #    finite at default max_roots=64 (under-resolved), all-NaN once max_roots=32768 resolves sx.
        x = 1e-6 .* ux; y = 1e-6 .* uy; z = 1e-5 .* uz; gamma = 1000.0
        nf_rel_def = 0; nf_rel_res = 0; nf_rel_f64 = 0
        for (tag, mr) in (("default_underresolved", 64), ("resolved_max_roots", 32768))
            sc32, nf32, hl32, E32 = run_bh(Float32, x, y, z, q, gamma; depth=3, order=2, max_roots=mr)
            _,    nf64, _,    E64 = run_bh(Float64, x, y, z, q, gamma; depth=3, order=2, max_roots=mr)
            rel = nf32 == 0 ? norm(E32 .- E64) / norm(E64) : NaN
            p = sc32.params
            if mr == 64;    nf_rel_def = nf32; else; nf_rel_res = nf32; end
            nf_rel_f64 += nf64
            @printf("REL_MICRON tag=%-21s max_roots=%5d roots=%dx%dx%-5d leaf=%9.3e f32_nf=%d/%d f64_nf=%d/%d expected_nf=0 f32_vs_f64=%.4g derivation=Float64_same_method\n",
                    tag, mr, p.nrx, p.nry, p.nrz, hl32, nf32, total, nf64, total, rel)
        end

        reproduced = isinf(inv7_2) && isinf(inv9_40) &&
                     nf_1mm == 0 && nf_o01_all == 0 && nf_f64_all == 0 && nf_rel_f64 == 0 &&
                     nf_o3_30u == total && nf_o2_2u == total && nf_o2_1u == total &&
                     nf_rel_def == 0 && nf_rel_res == total && max_finite_rel < 1e-5
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |

