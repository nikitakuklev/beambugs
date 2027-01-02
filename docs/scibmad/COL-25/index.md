---
title: "COL-25: Default BarnesHutSC under-resolves elongated relativistic bunches"
hide:
  - toc
---

# COL-25 — Default `BarnesHutSC` under-resolves elongated relativistic bunches

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SpaceCharge release [v2.0.0](https://github.com/bmad-sim/SpaceCharge.jl/tree/v2.0.0) (`e35e064`) |
| Source | [`SpaceCharge.jl/src/solvers/barnes_hut/barnes_hut.jl:41-42`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/barnes_hut.jl#L41-L42)<br>[`98-99`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/barnes_hut.jl#L98-L99)<br>[`109-111`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/barnes_hut.jl#L109-L111)<br>[`141`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/barnes_hut.jl#L141)<br>[`217`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/barnes_hut.jl#L217)<br>[`238`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/barnes_hut.jl#L238)<br>[`SpaceCharge.jl/src/solvers/barnes_hut/tree.jl:49-56`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/src/solvers/barnes_hut/tree.jl#L49-L56)<br>[`SpaceCharge.jl/docs/src/barnes-hut.md:3-5`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/barnes-hut.md#L3-L5)<br>[`13-16`](https://github.com/bmad-sim/SpaceCharge.jl/blob/e35e0645fc0e474278feed4c5591eb160ebfb4bd/docs/src/barnes-hut.md#L13-L16) |

With default settings (`depth=3`, `max_roots=64`, `softening_fraction=0.5`), `BarnesHutSC` builds cubic rest-frame root cells of side at least γL_z/`max_roots` (Lorentz factor γ, longitudinal span L_z) and softens near-field interactions by at least half a leaf, silently collapsing the transverse field once γL_z/`max_roots` exceeds the transverse span while the manual states that cubic root cells accommodate elongated beams. For a 20,000-particle Gaussian bunch of laboratory rms widths σ_x = σ_y = σ_z = 1.000 mm, the core transverse slope against pairwise Coulomb sums and the analytic field drops from its γ = 1.000 baseline of 0.8213 (0.8234 analytic) to 0.03904 (0.03563) at γ = 1000 and 4.636 × 10⁻⁴ (3.748 × 10⁻⁴) at γ = 1.000 × 10⁴ without warning. Raising `max_roots` to 4096 restores the baseline (0.9305 pairwise, 0.8552 analytic) at O(roots) evaluation cost.

Run `julia COL-25.jl`.

??? example "Reproducer: COL-25.jl"

    [Download COL-25.jl](COL-25.jl)

    ```julia
    # COL-25: Default `BarnesHutSC` under-resolves elongated relativistic bunches
    #
    # With default settings (`depth=3`, `max_roots=64`, `softening_fraction=0.5`), `BarnesHutSC`
    # builds cubic rest-frame root cells of side at least γL_z/`max_roots` (Lorentz factor γ,
    # longitudinal span L_z) and softens near-field interactions by at least half a leaf, silently
    # collapsing the transverse field once γL_z/`max_roots` exceeds the transverse span while the
    # manual states that cubic root cells accommodate elongated beams. For a 20,000-particle Gaussian
    # bunch of laboratory rms widths σ_x = σ_y = σ_z = 1.000 mm, the core transverse slope against
    # pairwise Coulomb sums and the analytic field drops from its γ = 1.000 baseline of 0.8213 (0.8234
    # analytic) to 0.03904 (0.03563) at γ = 1000 and 4.636 × 10⁻⁴ (3.748 × 10⁻⁴) at γ = 1.000 × 10⁴
    # without warning. Raising `max_roots` to 4096 restores the baseline (0.9305 pairwise, 0.8552
    # analytic) at O(roots) evaluation cost.
    #
    # Generates a 20,000-particle isotropic Gaussian bunch (σ = 1.000 mm, Q = 1.000 nC) and 800
    # independent core probes, then sweeps default `BarnesHutSC()` from γ = 1 to 10⁴ against
    # independent Lorentz-transformed pairwise Coulomb sums and the analytic spherical/long-bunch
    # Gaussian transverse fields. Recovery controls at γ = 1000 test `max_roots` = 512 and 4096
    # (depths 3 and 4) and `depth = 6` alongside per-point `field!` timing.
    using SpaceCharge, LinearAlgebra, Random, Printf
    const SC = SpaceCharge

    const EPS0 = 8.8541878188e-12  # CODATA 2022 vacuum permittivity (F/m)
    const K_COUL = inv(4pi * EPS0)

    # Independent Lorentz-transformed pairwise Coulomb sum at probe positions (px, py, pz):
    # rest-frame z' = gamma * z, E' = k q r' / |r'|^3, lab-frame E_perp = gamma * E'_perp.
    function pairwise_oracle_pts(x, y, z, q, gamma, px, py, pz)
        m = length(px)
        out = zeros(Float64, m, 3)
        n = length(x)
        g = Float64(gamma)
        for p in 1:m
            xi, yi, zi = Float64(px[p]), Float64(py[p]), Float64(pz[p])
            ex = 0.0; ey = 0.0; ez = 0.0
            @inbounds for j in 1:n
                dx = xi - Float64(x[j])
                dy = yi - Float64(y[j])
                dzp = g * (zi - Float64(z[j]))
                r2 = dx * dx + dy * dy + dzp * dzp
                r2 == 0 && continue
                fac = K_COUL * Float64(q[j]) / (r2 * sqrt(r2))
                ex += g * fac * dx
                ey += g * fac * dy
                ez += fac * dzp
            end
            out[p, 1] = ex; out[p, 2] = ey; out[p, 3] = ez
        end
        return out
    end

    # Analytic transverse field of a long axisymmetric Gaussian bunch (gamma*sz >> sx):
    # E_r(r, z) = 2 k lambda(z) (1 - exp(-r^2 / (2 sx^2))) / r,
    # with lambda(z) = Q / (sqrt(2 pi) sz) * exp(-z^2 / (2 sz^2)).
    function long_bunch_oracle(x, y, z, sx, sz, Q)
        n = length(x)
        out = zeros(Float64, n, 2)
        @inbounds for i in 1:n
            r2 = x[i]^2 + y[i]^2
            if r2 > 0
                lam = Q / (sqrt(2pi) * sz) * exp(-0.5 * (z[i] / sz)^2)
                fac = 2 * K_COUL * lam * (1 - exp(-0.5 * r2 / (sx * sx))) / r2
                out[i, 1] = fac * x[i]
                out[i, 2] = fac * y[i]
            end
        end
        return out
    end

    # Analytic radial field of a spherical Gaussian bunch (gamma = 1, sx = sy = sz = s):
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
        out = zeros(Float64, n, 2)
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
            end
        end
        return out
    end

    fit_amp(E_obs, E_ref) =
        (sum(E_obs[:, 1] .* E_ref[:, 1]) + sum(E_obs[:, 2] .* E_ref[:, 2])) /
        (sum(abs2, E_ref[:, 1]) + sum(abs2, E_ref[:, 2]))

    radial_slope(E, x, y) =
        (sum(E[:, 1] .* x) + sum(E[:, 2] .* y)) / (sum(abs2, x) + sum(abs2, y))

    function run_bh(x, y, z, q, gamma, px, py, pz; depth=3, max_roots=64, softening_fraction=0.5)
        sc = BarnesHutSC(; depth=depth, order=2, max_roots=max_roots, softening_fraction=softening_fraction)
        solve!(sc, x, y, z, q, gamma)
        ex, ey, ez = similar(px), similar(py), similar(pz)
        field!(ex, ey, ez, sc, px, py, pz)
        best_ns = typemax(UInt64)
        for _ in 1:5
            t0 = time_ns()
            field!(ex, ey, ez, sc, px, py, pz)
            dt = time_ns() - t0
            if dt < best_ns; best_ns = dt; end
        end
        us_per_pt = best_ns / (1e3 * length(px))
        p = sc.params
        h_leaf = p.h0 / (1 << p.depth)
        soft = p.softening_fraction * h_leaf
        return sc, hcat(ex, ey), h_leaf, soft, us_per_pt
    end

    function main()
        BLAS.set_num_threads(1)
        SC.FFTW.set_num_threads(1)
        println("ENV Julia=", VERSION, " SpaceCharge=", pkgversion(SC), " numerical_threads=1")

        N = 20_000; Qtot = 1e-9; sigma = 1e-3
        rng = Xoshiro(20270102)
        x = sigma .* randn(rng, N)
        y = sigma .* randn(rng, N)
        z = sigma .* randn(rng, N)
        q = fill(Qtot / N, N)

        # 800 independent core probes in 0.2*sigma < r < 1.2*sigma, |z| < 1.0*sigma.
        rng_p = Xoshiro(20270104)
        px = Float64[]; py = Float64[]; pz = Float64[]
        while length(px) < 800
            a, b, c = sigma * randn(rng_p), sigma * randn(rng_p), sigma * randn(rng_p)
            r = hypot(a, b)
            if 0.2 * sigma < r < 1.2 * sigma && abs(c) < 1.0 * sigma
                push!(px, a); push!(py, b); push!(pz, c)
            end
        end

        E_sph = spherical_oracle(px, py, pz, sigma, Qtot)
        E_long = long_bunch_oracle(px, py, pz, sigma, sigma, Qtot)

        cases = [
            ("default", 1.0,     3,   64),
            ("default", 10.0,    3,   64),
            ("default", 64.0,    3,   64),
            ("default", 100.0,   3,   64),
            ("default", 1000.0,  3,   64),
            ("default", 10000.0, 3,   64),
            ("recover", 1000.0,  3,  512),
            ("recover", 1000.0,  3, 4096),
            ("recover", 1000.0,  4, 4096),
            ("recover", 1000.0,  6,   64),
        ]

        pw_cache = Dict{Float64,Matrix{Float64}}()
        results = Dict{Tuple{Float64,Int,Int},Tuple{Float64,Float64}}()
        for (tag, gamma, depth, max_roots) in cases
            E_pw = get!(pw_cache, gamma) do
                pairwise_oracle_pts(x, y, z, q, gamma, px, py, pz)
            end
            sc, E_bh, h_leaf, soft, us_pt = run_bh(x, y, z, q, gamma, px, py, pz;
                                                   depth=depth, max_roots=max_roots)
            E_an = gamma == 1.0 ? E_sph : E_long
            r_bh_an = fit_amp(E_bh, E_an)
            r_pw_an = fit_amp(E_pw, E_an)
            r_bh_pw = radial_slope(E_bh, px, py) / radial_slope(E_pw, px, py)
            results[(gamma, depth, max_roots)] = (r_bh_pw, r_bh_an)
            p = sc.params
            deriv = gamma == 1.0 ? "pairwise_Coulomb_and_spherical_Gaussian" :
                                   "pairwise_Coulomb_and_long_bunch_Gaussian"
            @printf("BH tag=%-7s gamma=%5.0f depth=%d max_roots=%4d roots=%dx%dx%-4d leaf/sx=%6.3f soft/sx=%6.3f slope_pw=%.4g slope_an=%.4g pw_vs_an=%.4g expected_baseline=0.8213 us/pt=%.2f derivation=%s\n",
                    tag, gamma, depth, max_roots, p.nrx, p.nry, p.nrz,
                    h_leaf / sigma, soft / sigma, r_bh_pw, r_bh_an, r_pw_an, us_pt, deriv)
        end

        base_pw, base_an = results[(1.0, 3, 64)]
        g1e3_pw, g1e3_an = results[(1000.0, 3, 64)]
        g1e4_pw, g1e4_an = results[(10000.0, 3, 64)]
        rec_pw,  rec_an  = results[(1000.0, 3, 4096)]

        reproduced = base_pw > 0.75 && base_an > 0.75 &&
                     g1e3_pw < 0.10 && g1e3_an < 0.10 &&
                     g1e4_pw < 1e-3 && g1e4_an < 1e-3 &&
                     rec_pw > 0.80 && rec_an > 0.80
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | SpaceCharge 2.0.0 (`e35e0645fc0e474278feed4c5591eb160ebfb4bd`) |

