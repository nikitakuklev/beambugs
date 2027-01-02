---
title: "OPT-35: GTPSA inversion loses parameter-dependent orbital coefficients"
hide:
  - toc
---

# OPT-35 — GTPSA inversion loses parameter-dependent orbital coefficients

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on GTPSA release [v1.5.6](https://github.com/bmad-sim/GTPSA.jl/tree/v1.5.6) (`a5790a7`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with GTPSA commit [`9dc78c1`](https://github.com/bmad-sim/GTPSA.jl/commit/9dc78c1e2b1e) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/GTPSA.jl/pull/188]], fix |
| Source | [`src/methods.jl:562-565`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L562-L565)<br>[`src/methods.jl:532-544`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L532-L544)<br>[`methods.jl:519-530`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L519-L530)<br>[`:551-560`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L551-L560)<br>[`src/low_level/rtpsa.jl:2128-2139`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/low_level/rtpsa.jl#L2128-L2139) |

GTPSA's allocating `inv`, and `inv!` into a zero destination, lose parameter-dependent orbital terms of nonlinear total degree, because the destination's parameter rows are not initialized to identity substitutions. The failure includes transfer maps linear in phase space and linear in a parameter. For X = 2x + 0.3p and P = −0.7x + 0.395p + 0.7Xab, with parameters a and b, the inverse's p coefficient of Xab is 0 instead of −1.400; the parameterized shear (x, p + κx²) likewise loses its inverse x²κ coefficient −1. Algebraic reversal, identity-seeded destinations and NonlinearNormalForm's independent inverse agree. Parameter-free and parameter-only linear controls pass.

Run `julia OPT-35.jl`.

??? example "Reproducer: OPT-35.jl"

    [Download OPT-35.jl](OPT-35.jl)

    ```julia
    # OPT-35: GTPSA inversion loses parameter-dependent orbital coefficients
    #
    # GTPSA's allocating `inv`, and `inv!` into a zero destination, lose parameter-dependent orbital
    # terms of nonlinear total degree, because the destination's parameter rows are not initialized to
    # identity substitutions. The failure includes transfer maps linear in phase space and linear in a
    # parameter. For X = 2x + 0.3p and P = −0.7x + 0.395p + 0.7Xab, with parameters a and b, the
    # inverse's p coefficient of Xab is 0 instead of −1.400; the parameterized shear (x, p + κx²)
    # likewise loses its inverse x²κ coefficient −1. Algebraic reversal, identity-seeded destinations
    # and NonlinearNormalForm's independent inverse agree. Parameter-free and parameter-only linear
    # controls pass.
    #
    # The script inverts the canonical map X = 2x + 0.3p, P = −0.7x + 0.395p + h(X, a, b), with identity
    # parameter rows, for h = cXa, cX²a, cXab, ca², ca and cX², coefficients c = 0.7, −1.3 and 0.4 +
    # 0.9i, total orders 4 and 6, and dynamic and static descriptors. It compares `inv`, `inv!` (into
    # zero, identity-seeded, garbage, rescaled-parameter-row, nv-only and aliased destinations),
    # `TPSAInterface.inv!`, `TPSAInterface.pminv!` and NonlinearNormalForm's `DAMap` inverse against the
    # exact algebraic reversal, and checks point evaluations, a parameter-free control and the shear
    # (x, p + cκx², κ) at orders 3 and 5.
    using GTPSA, LinearAlgebra, Printf
    import TPSAInterface as TI
    import NonlinearNormalForm as N

    BLAS.set_num_threads(1)
    const G = GTPSA
    err(a, b) = maximum(G.normTPS.(a .- b))
    desc(nv, o, np) = np == 0 ? Descriptor(nv, o) : Descriptor(nv, o; np=np, po=o, ko=o, to=o)

    function main()
        println("ENV Julia=", VERSION, " GTPSA=", pkgversion(G),
                " TPSAInterface=", pkgversion(TI), " NonlinearNormalForm=", pkgversion(N))
        worst = Dict{String, Float64}()
        note(k, e) = (worst[k] = max(get(worst, k, 0.0), e))
        reproduced = false
        tol = 1e-12
        ncases = 0

        # Compose canonical linear map A = [2 0.3; -0.7 0.395] (det(A) = 1) with a parameter-dependent
        # shear h(X, a, b). Reversing the two maps gives the exact polynomial inverse without numerical
        # inversion: Q = P - h(X, a, b), (x, p) = (0.395X - 0.3Q, 0.7X + 2Q).
        for order in (4, 6), c in (0.7, -1.3, 0.4 + 0.9im), static in (false, true)
            d = desc(2, order, 2)
            xr, pr = static ? vars(Val(d)) : vars(d)
            ar, br = static ? prms(Val(d)) : prms(d)
            u = one(c)
            x, p, a, b = u * xr, u * pr, u * ar, u * br
            id = [x, p, a, b]
            for (label, n, ua, vb) in (("x_a", 1, 1, 0), ("x2_a", 2, 1, 0),
                                       ("x_a_b", 1, 1, 1), ("a2", 0, 2, 0),
                                       ("linear_a", 0, 1, 0), ("x2", 2, 0, 0))
                h(q) = c * q^n * a^ua * b^vb
                X = 2x + 0.3p
                Y = -0.7x + 0.395p + h(X)
                f = [X, Y, a, b]
                f_copy = copy.(f)
                pi_ = p - h(x)
                expected = [0.395x - 0.3pi_, 0.7x + 2pi_, a, b]

                result = inv(f)
                e_inv = err(result, expected)
                note("inv", e_inv)
                note("input_changed", err(f, f_copy))

                zero_dest = zero.(f)
                G.inv!(zero_dest, f)
                e_zero = err(zero_dest, expected)
                note("inv!_zero_dest", e_zero)

                ti_dest = zero.(f)
                TI.inv!(ti_dest, f)
                e_ti = err(ti_dest, expected)
                note("TI.inv!_zero_dest", e_ti)

                seeded = copy.(id)
                G.inv!(seeded, f)
                e_seeded = err(seeded, expected)
                note("inv!_seeded", e_seeded)

                garbage = [x + x^2, p - p^3, a + x, b^2 + 3]
                G.inv!(garbage, f)
                e_garbage = err(garbage, expected)
                note("inv!_garbage", e_garbage)

                scaled = [zero(x), zero(p), 2a, 0.5b]
                G.inv!(scaled, f)
                e_scaled = err(scaled, expected)
                note("inv!_scaled_param_rows", e_scaled)

                nv_only = zero.(f[1:2])
                G.inv!(nv_only, f)
                e_nv = err(nv_only, expected[1:2])
                note("inv!_nv_only", e_nv)

                aliased = copy.(f)
                G.inv!(aliased, aliased)
                e_alias = err(aliased, expected)
                note("inv!_aliased", e_alias)

                pm_dest = zero.(f)
                TI.pminv!(pm_dest, f, (1, 2))
                e_pm = err(pm_dest[1:2], expected[1:2])
                note("TI.pminv!_all_vars", e_pm)

                rt = G.compose(result, f)
                e_rt = err(rt[1:2], [x, p])
                note("compose_inv_f_minus_id", e_rt)

                e_nnf = 0.0
                if !static
                    nnf_result = inv(N.DAMap(nv=2, v=copy.(f[1:2])))
                    e_nnf = err(nnf_result.v, expected)
                    note("NNF_DAMap_inv", e_nnf)
                    @assert e_nnf < 2e-13
                end
                @assert e_seeded < 2e-13
                @assert err(f, f_copy) == 0.0

                if max(e_inv, e_zero, e_ti, e_garbage, e_scaled, e_nv, e_alias, e_pm) > tol
                    reproduced = true
                end
                ncases += 1

                if !static && order == 4 && c == 0.7 && label in ("x_a", "x_a_b", "linear_a", "x2")
                    @printf("CASE order=%d c=%s monomial=%s inv_err=%.4g zero_dest_err=%.4g ti_inv_err=%.4g seeded=%.4g nnf=%.4g expected=0 derivation=algebraic_reversal\n",
                            order, string(c), label, e_inv, e_zero, e_ti, e_seeded, e_nnf)
                end

                if !static && order == 4 && c == 0.7 && label == "x_a_b"
                    @printf("HEADLINE x_a_b inverse_p[X*a*b]=%.17g expected=%.17g derivation=algebraic_reversal\n",
                            result[2][[1, 0, 1, 1]], -2c)
                    for q in ([0.08, -0.03, 0.4, -0.6], [-0.06, 0.02, -0.2, 0.3])
                        Xq = 2q[1] + 0.3q[2]
                        Yq = -0.7q[1] + 0.395q[2] + c * Xq * q[3] * q[4]
                        forward = [Xq, Yq, q[3], q[4]]
                        actual = G.evaluate.(result[1:2], Ref(forward))
                        exact = G.evaluate.(expected[1:2], Ref(forward))
                        @assert maximum(abs, exact - q[1:2]) < 2e-16
                        @printf("POINT q=%s actual=%s exact=%s residual=%s\n",
                                string(q), string(actual), string(exact), string(actual - q[1:2]))
                        if maximum(abs, actual - q[1:2]) > tol
                            reproduced = true
                        end
                    end
                    for scale in (0.0, 0.5, 1.0, 2.0)
                        dest = [zero(x), zero(p), scale * a, scale * b]
                        G.inv!(dest, f)
                        got_c = dest[2][[1, 0, 1, 1]]
                        @printf("SEED scale=%.6g inverse_p[X*a*b]=%.17g expected=%.17g err=%.4g\n",
                                scale, got_c, -2c, abs(got_c - (-2c)))
                        note("inv!_scaled_param_rows", err(dest, expected))
                        if abs(got_c - (-2c)) > tol
                            reproduced = true
                        end
                    end
                end
            end
        end

        # Parameter-free control.
        d0 = Descriptor(2, 4)
        x0, p0 = vars(d0)
        f0 = [x0, p0 - 0.9x0^3]
        e0 = err(inv(f0), [x0, p0 + 0.9x0^3])
        @printf("NO_PARAMETERS coefficient_error=%.17g expected=0 derivation=algebraic_reversal\n", e0)
        @assert e0 < 1e-14

        # Parameterized shear (x, p + c*k*x^2, k) at orders 3 and 5, real and complex.
        for order in (3, 5), c in (1.0, 1.0 + 0.5im)
            d = desc(2, order, 1)
            xr, pr = vars(d)
            kr = only(prms(d))
            x, p, k = one(c) * xr, one(c) * pr, one(c) * kr
            f = [x, p + c * k * x^2, k]
            expected = [x, p - c * k * x^2, k]
            result = inv(f)
            seeded = [copy(x), copy(p), copy(k)]
            G.inv!(seeded, f)
            nnf = inv(N.DAMap(nv=2, v=copy.(f[1:2])))
            e_sh = err(result, expected)
            note("shear", e_sh)
            @assert err(seeded, expected) == 0 && err(nnf.v, expected) == 0
            @printf("SHEAR order=%d c=%s actual_p[x2*k]=%s expected=%s err=%.4g seeded=%.4g nnf=%.4g\n",
                    order, string(c), string(result[2][[2, 0, 1]]), string(-c), e_sh,
                    err(seeded, expected), err(nnf.v, expected))
            if e_sh > tol
                reproduced = true
            end
        end

        println("CASES_CHECKED=", ncases)
        for k in sort(collect(keys(worst)))
            @printf("MAX_ERROR %-24s %.4g\n", k, worst[k])
        end
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | GTPSA 1.5.6 (`a5790a7deaa6`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | GTPSA 1.5.6 (`a5790a7deaa6`), source, Julia 1.13.2, CPU, Float64, serial |

