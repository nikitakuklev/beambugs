---
title: "COL-24: IGF3D(field_method=:direct) returns NaN for long rest-frame bunches"
hide:
  - toc
---

# COL-24 — `IGF3D(field_method=:direct)` returns NaN for long rest-frame bunches

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) |
| Source | [`SpaceCharge.jl/src/solvers/igf3d/green_functions.jl:39-44`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L39-L44)<br>[`43`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L43)<br>[`73-105`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L73-L105)<br>[`118-137`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L118-L137)<br>[`175-183`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L175-L183)<br>[`SpaceCharge.jl/src/solvers/igf3d/solve.jl:34-39`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/solve.jl#L34-L39)<br>[`SpaceCharge.jl/src/solvers/igf3d/igf3d.jl:16`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/igf3d.jl#L16)<br>[`SpaceCharge.jl/docs/src/igf3d.md:14,24`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/igf3d.md#L14-L24)<br>[`green_functions.jl:28`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/igf3d/green_functions.jl#L28) |

With `field_method=:direct`, `IGF3D` returns `NaN` in every `Ex` component (one third of all field components) for long rest-frame bunches, and in `Ey` as well at higher aspect ratios. In `field_green_function`, `y * log((r - z) / (r + z)) / 2` evaluates `log(0)` when the corner ratio (n − 1/2) γΔz / (√(Δx² + Δy²)/2) reaches about 1/√ε (grid nodes n, Lorentz factor γ, cell widths Δx, Δy, Δz, machine epsilon ε), spreading `Inf` through the FFT while 256-bit evaluation and the analytic long-bunch Gaussian field remain finite. In `Float32`, all `Ex` values become `NaN` from γσ_z/σ_x ≥ 40 on 64³ and ≥ 100 on 32³ (rms bunch widths σ_x, σ_z), and `Ey` also fails at 1.000 × 10⁴ where `-x * log(r + z)` hits `log(0)`. In `Float64`, an LHC-like bunch (γ = 7461, σ_z = 7.500 cm, σ_x = 0.3000 mm) yields `NaN` in all `Ex` on 32³ and 64³, while `:potential_fd` and lower-aspect bunches stay finite.

Run `julia COL-24.jl`.

??? example "Reproducer: COL-24.jl"

    [Download COL-24.jl](COL-24.jl)

    ```julia
    # COL-24: `IGF3D(field_method=:direct)` returns NaN for long rest-frame bunches
    #
    # With `field_method=:direct`, `IGF3D` returns `NaN` in every `Ex` component (one third of all
    # field components) for long rest-frame bunches, and in `Ey` as well at higher aspect ratios. In
    # `field_green_function`, `y * log((r - z) / (r + z)) / 2` evaluates `log(0)` when the corner
    # ratio (n − 1/2) γΔz / (√(Δx² + Δy²)/2) reaches about 1/√ε (grid nodes n, Lorentz factor γ, cell
    # widths Δx, Δy, Δz, machine epsilon ε), spreading `Inf` through the FFT while 256-bit evaluation
    # and the analytic long-bunch Gaussian field remain finite. In `Float32`, all `Ex` values become
    # `NaN` from γσ_z/σ_x ≥ 40 on 64³ and ≥ 100 on 32³ (rms bunch widths σ_x, σ_z), and `Ey` also
    # fails at 1.000 × 10⁴ where `-x * log(r + z)` hits `log(0)`. In `Float64`, an LHC-like bunch
    # (γ = 7461, σ_z = 7.500 cm, σ_x = 0.3000 mm) yields `NaN` in all `Ex` on 32³ and 64³, while
    # `:potential_fd` and lower-aspect bunches stay finite.
    #
    # Evaluates `field_green_function` term by term against 256-bit arithmetic on the actual failing
    # corners of `Float32` solves (`y * log((r - z) / (r + z)) / 2 -> Inf` in `Ex` at aspect 40 on
    # 64³, and `-x * log(r + z) -> -Inf` in `Ey` at aspect 10⁴ on 32³), then sweeps rest-frame bunch
    # aspect ratios in `Float32` (32³ and 64³, free space and cathode) and tests LHC-like and
    # storage-ring bunches in `Float64` against `:potential_fd` and the analytic long-bunch field.
    using SpaceCharge, LinearAlgebra, Random, Printf
    const SC = SpaceCharge

    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)

    # Analytic transverse electric field of a long axisymmetric Gaussian bunch (gamma*sz >> sx):
    # E_r(r, z) = 2 k lambda(z) (1 - exp(-r^2 / (2 sx^2))) / r, lambda(z) = Q/(sqrt(2pi) sz) exp(-z^2/(2 sz^2)).
    function long_bunch_transverse_oracle(x, y, z, sx, sz, Q)
        n = length(x)
        Ex = zeros(n); Ey = zeros(n)
        @inbounds for i in 1:n
            r2 = x[i]^2 + y[i]^2
            if r2 > 0
                lam = Q / (sqrt(2pi) * sz) * exp(-0.5 * (z[i] / sz)^2)
                fac = 2 * K_COUL * lam * (1 - exp(-0.5 * r2 / (sx * sx))) / r2
                Ex[i] = fac * x[i]
                Ey[i] = fac * y[i]
            end
        end
        return Ex, Ey
    end

    function run_case(T, method, x, y, z, q, gamma, n; at_cathode=false)
        sc = IGF3D(; T=T, grid_size=(n, n, n), at_cathode=at_cathode, field_method=method,
                   fft_flags=SC.FFTW.ESTIMATE)
        xt, yt, zt, qt = T.(x), T.(y), T.(z), T.(q)
        solve!(sc, xt, yt, zt, qt, T(gamma))
        ex, ey, ez = similar(xt), similar(yt), similar(zt)
        field!(ex, ey, ez, sc, xt, yt, zt)
        nf = (count(!isfinite, ex), count(!isfinite, ey), count(!isfinite, ez))
        dx, dy, dz = Float64.(sc.delta)
        ratio = (n - 0.5) * Float64(gamma) * dz / (0.5 * sqrt(dx^2 + dy^2))
        return sc, nf, ratio, hcat(Float64.(ex), Float64.(ey), Float64.(ez))
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        setprecision(BigFloat, 256)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        N = 2000; Qtot = 1e-9
        rng = Xoshiro(20270102)
        ux = randn(rng, N); uy = randn(rng, N); uz = randn(rng, N)
        q = fill(Qtot / N, N)
        sx = 1e-3

        # 1. Float32 threshold sweep on 32^3 and 64^3 (plus cathode and very-high-aspect Ey failure).
        f32_thresh = 1.0 / sqrt(Float64(eps(Float32)))
        nf_64_40 = (0, 0, 0); nf_32_100 = (0, 0, 0); nf_32_1e4 = (0, 0, 0); nf_pot_all = 0
        sc_64_40 = nothing; sc_32_1e4 = nothing
        for (n, gamma, at_cath) in ((32, 50.0, false), (32, 70.0, false), (32, 100.0, false),
                                    (32, 1.0e4, false),
                                    (64, 30.0, false), (64, 40.0, false), (64, 50.0, false), (64, 100.0, false),
                                    (32, 100.0, true))
            x = sx .* ux; y = sx .* uy
            z = at_cath ? (0.01 .+ sx .* uz) : (sx .* uz)
            sc_d, nf_d, ratio, _ = run_case(Float32, :direct,       x, y, z, q, gamma, n; at_cathode=at_cath)
            _,    nf_p, _,     _ = run_case(Float32, :potential_fd, x, y, z, q, gamma, n; at_cathode=at_cath)
            nf_pot_all += sum(nf_p)
            if n == 64 && gamma == 40.0 && !at_cath;  nf_64_40  = nf_d; sc_64_40  = sc_d; end
            if n == 32 && gamma == 100.0 && !at_cath; nf_32_100 = nf_d; end
            if n == 32 && gamma == 1.0e4 && !at_cath; nf_32_1e4 = nf_d; sc_32_1e4 = sc_d; end
            @printf("F32 grid=%2d^3 cath=%-5s aspect=%5.0f corner_ratio=%8.1f inv_sqrt_eps=%6.1f direct_nf=(%d,%d,%d)/%d pot_nf=(%d,%d,%d)/%d expected=(0,0,0)\n",
                    n, string(at_cath), gamma, ratio, f32_thresh,
                    nf_d..., N, nf_p..., N)
        end

        # 2. Term-by-term mechanism isolation on the actual failing corners of the Float32 solves above.
        #    (a) Primary onset: Ex corner (i=1, j=1, k=65) of 64^3 aspect=40 -> y*log((r-z)/(r+z))/2 = Inf.
        dx1, dy1, dz1 = sc_64_40.delta[1], sc_64_40.delta[2], sc_64_40.delta[3] * 40f0
        xc, yc, zc = -0.5f0 * dx1, -0.5f0 * dy1, Float32(63.5) * dz1
        r32 = sqrt(xc^2 + yc^2 + zc^2)
        t1_32 = xc * atan((yc * zc) / (r32 * xc))
        t2_32 = -zc * log(r32 + yc)
        t3_32 = yc * log((r32 - zc) / (r32 + zc)) / 2
        g_ex_32 = SC.field_green_function(xc, yc, zc)
        g_ey_32 = SC.field_green_function(yc, zc, xc)
        g_ez_32 = SC.field_green_function(zc, xc, yc)
        xb, yb, zb = big(xc), big(yc), big(zc)
        rb = sqrt(xb^2 + yb^2 + zb^2)
        t1_b = Float64(xb * atan((yb * zb) / (rb * xb)))
        t2_b = Float64(-zb * log(rb + yb))
        t3_b = Float64(yb * log((rb - zb) / (rb + zb)) / 2)
        g_ex_b = Float64(xb * atan((yb * zb) / (rb * xb)) - zb * log(rb + yb) +
                         yb * log((rb - zb) / (rb + zb)) / 2)
        @printf("TERM_EX_64_40 Float32 r=%.8g r_minus_z=%.4g t1=%.5g t2=%.5g t3=%.5g Ex_prim=%.5g Ey_prim=%.5g Ez_prim=%.5g\n",
                r32, r32 - zc, t1_32, t2_32, t3_32, g_ex_32, g_ey_32, g_ez_32)
        @printf("TERM_EX_64_40 Big256  t1=%.5g t2=%.5g t3=%.5g Ex_prim=%.5g expected_all_finite=true derivation=256bit_antiderivative\n",
                t1_b, t2_b, t3_b, g_ex_b)

        #    (b) Secondary onset: Ey negative-z corner (i=1, j=1, k=1) of 32^3 aspect=1e4 -> -x*log(r+z) = -Inf.
        dx2, dy2, dz2 = sc_32_1e4.delta[1], sc_32_1e4.delta[2], sc_32_1e4.delta[3] * 1f4
        x2, y2, z2 = -0.5f0 * dx2, -0.5f0 * dy2, -0.5f0 * dz2
        r2 = sqrt(x2^2 + y2^2 + z2^2)
        ey_t2_32 = -x2 * log(r2 + z2)
        ey_prim_32 = SC.field_green_function(y2, z2, x2)
        x2b, y2b, z2b = big(x2), big(y2), big(z2)
        r2b = sqrt(x2b^2 + y2b^2 + z2b^2)
        ey_prim_b = Float64(y2b * atan((z2b * x2b) / (r2b * y2b)) - x2b * log(r2b + z2b) +
                            z2b * log((r2b - x2b) / (r2b + x2b)) / 2)
        @printf("TERM_EY_32_1e4 Float32 r_plus_z=%.4g Ey_t2_neg_x_log_r_plus_z=%.5g Ey_prim=%.5g Big256_Ey_prim=%.5g expected_finite=true derivation=256bit_antiderivative\n",
                r2 + z2, ey_t2_32, ey_prim_32, ey_prim_b)

        # 3. Float64 LHC-like bunch (fails) and electron storage-ring bunch (finite control).
        f64_thresh = 1.0 / sqrt(eps(Float64))
        nf_lhc_32 = (0, 0, 0); nf_lhc_64 = (0, 0, 0); nf_ering = (0, 0, 0)
        for (tag, n, gamma, s_perp, s_z) in (("LHC_like",   32, 7461.0, 3e-4, 7.5e-2),
                                             ("LHC_like",   64, 7461.0, 3e-4, 7.5e-2),
                                             ("e_ring_ctl", 64, 5871.0, 1e-4, 5.0e-3))
            x = s_perp .* ux; y = s_perp .* uy; z = s_z .* uz
            _, nf_d, ratio, Ed = run_case(Float64, :direct,       x, y, z, q, gamma, n)
            _, nf_p, _,     Ep = run_case(Float64, :potential_fd, x, y, z, q, gamma, n)
            nf_pot_all += sum(nf_p)
            Ex_ref, Ey_ref = long_bunch_transverse_oracle(x, y, z, s_perp, s_z, Qtot)
            pot_rel = sqrt((sum(abs2, Ep[:, 1] .- Ex_ref) + sum(abs2, Ep[:, 2] .- Ey_ref)) /
                           (sum(abs2, Ex_ref) + sum(abs2, Ey_ref)))
            dir_rel = sum(nf_d) == 0 ?
                sqrt((sum(abs2, Ed[:, 1] .- Ex_ref) + sum(abs2, Ed[:, 2] .- Ey_ref)) /
                     (sum(abs2, Ex_ref) + sum(abs2, Ey_ref))) : NaN
            if tag == "LHC_like" && n == 32; nf_lhc_32 = nf_d; end
            if tag == "LHC_like" && n == 64; nf_lhc_64 = nf_d; end
            if tag == "e_ring_ctl"; nf_ering = nf_d; end
            @printf("F64 case=%-10s grid=%2d^3 aspect=%.4g corner_ratio=%.4g inv_sqrt_eps=%.4g direct_nf=(%d,%d,%d)/%d pot_nf=(%d,%d,%d)/%d pot_Eperp_rms=%.4g dir_Eperp_rms=%.4g derivation=long_bunch_Gaussian_Er\n",
                    tag, n, gamma * s_z / s_perp, ratio, f64_thresh,
                    nf_d..., N, nf_p..., N, pot_rel, dir_rel)
        end

        reproduced = isinf(t3_32) && isfinite(t2_32) && isfinite(g_ex_b) &&
                     isinf(ey_t2_32) && isfinite(ey_prim_b) &&
                     nf_64_40 == (N, 0, 0) && nf_32_100 == (N, 0, 0) &&
                     nf_32_1e4 == (N, N, 0) &&
                     nf_lhc_32 == (N, 0, 0) && nf_lhc_64 == (N, 0, 0) &&
                     nf_ering == (0, 0, 0) && nf_pot_all == 0
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |

