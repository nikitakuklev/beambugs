---
title: "OPT-36: Cross-descriptor TPS replacement retains destination coefficients"
hide:
  - toc
---

# OPT-36 — Cross-descriptor TPS replacement retains destination coefficients

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-29 on GTPSA release [v1.5.6](https://github.com/bmad-sim/GTPSA.jl/tree/v1.5.6) (`a5790a7`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with GTPSA commit [`9dc78c1`](https://github.com/bmad-sim/GTPSA.jl/commit/9dc78c1e2b1e) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/GTPSA.jl/pull/188]], fix |
| Source | [`src/methods.jl:39-49`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L39-L49)<br>[`src/low.jl:8-27`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/low.jl#L8-L27)<br>[`src/low_level/rtpsa.jl:477-495`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/low_level/rtpsa.jl#L477-L495)<br>[`:613-625`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/low_level/rtpsa.jl#L613-L625)<br>[`TPSAInterface.jl/ext/TPSAInterfaceGTPSAExt.jl:66`](https://github.com/bmad-sim/TPSAInterface.jl/blob/59800445670c542ac4546a6562af31ca3c3335a9/ext/TPSAInterfaceGTPSAExt.jl#L66)<br>[`NonlinearNormalForm.jl/src/methods.jl:31-44`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/methods.jl#L31-L44)<br>[`src/sanity.jl:20-29`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/sanity.jl#L20-L29)<br>[`GTPSA.jl/src/methods.jl:17-19`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L17-L19)<br>[`TPSAInterface.jl/src/TPSAInterface.jl:102-105`](https://github.com/bmad-sim/TPSAInterface.jl/blob/59800445670c542ac4546a6562af31ca3c3335a9/src/TPSAInterface.jl#L102-L105) |

Copying into a destination with a different descriptor through GTPSA's `setTPS!(…; change=true)`, `copy_tps!` or orbital map `copy!` keeps old destination coefficients that are absent from the source. Whole-series replacement must instead equal the source projected onto the destination's admitted monomials, as independent coefficient enumeration and fresh-storage controls establish. Copying from total/parameter orders (6, 2) to (3, 1) leaves a stale constant 5.000 and a coefficient 1-norm error of 33.00. Copying a rotation over storage that held a sextupole shear gives a local Jacobian determinant of 0.6500 at x = 0.125 instead of 1, violating symplecticity. Explicit clearing, fresh destinations and same-descriptor copies pass.

Run `julia OPT-36.jl`.

??? example "Reproducer: OPT-36.jl"

    [Download OPT-36.jl](OPT-36.jl)

    ```julia
    # OPT-36: Cross-descriptor TPS replacement retains destination coefficients
    #
    # Copying into a destination with a different descriptor through GTPSA's `setTPS!(…; change=true)`,
    # `copy_tps!` or orbital map `copy!` keeps old destination coefficients that are absent from the
    # source. Whole-series replacement must instead equal the source projected onto the destination's
    # admitted monomials, as independent coefficient enumeration and fresh-storage controls establish.
    # Copying from total/parameter orders (6, 2) to (3, 1) leaves a stale constant 5.000 and a
    # coefficient 1-norm error of 33.00. Copying a rotation over storage that held a sextupole shear
    # gives a local Jacobian determinant of 0.6500 at x = 0.125 instead of 1, violating symplecticity.
    # Explicit clearing, fresh destinations and same-descriptor copies pass.
    #
    # The script copies the admitted part of 2x − 3pa + 0.25x²p − 4a² + 6x⁴, with parameter a, into a
    # destination holding 5 + 11p + 13a² + 17x³ + 19x²p + 23x⁵, in both cap directions, for real and
    # complex coefficients, dynamic and static descriptors and `setTPS!`, `copy_tps!` and
    # `convert_desc!`, and compares the result with a dense enumeration of every admitted monomial; it
    # also copies a zero series, with scalar-zero assignment, clearing before the copy, a fresh
    # destination and a same-descriptor copy as controls. `DAMap` and `TPSAMap` copies of a rotation
    # into a sextupole shear's storage are checked against the analytic Jacobian determinant, and a
    # separate module checks order-5→4 and order-3→5 polynomials and a drift copied over a lens map.

    module IndependentChecks
    # Independent whole-polynomial oracle: enumerate every destination-admissible
    # monomial, including zero source coefficients. No source iterator is used.
    using GTPSA, LinearAlgebra, Printf
    import TPSAInterface as TI
    import NonlinearNormalForm as N

    BLAS.set_num_threads(1)
    const G = GTPSA

    desc(nv, o, np, po) = np == 0 ? Descriptor(nv, o) : Descriptor(nv, o; np=np, po=po, ko=po, to=o)
    allowed(m, order, po) = sum(m) <= order && m[3] <= po
    monos(order, po) = [(i, j, k) for i in 0:order for j in 0:order for k in 0:po if i + j + k <= order]
    scale_of(T) = T === Float64 ? 1.0 : 1.0 + 0.25im

    function polynomial(d, T, terms, order, po; static=false)
        t = static ? G.tpstype(T, d)() : G.tpstype(T, G.Dynamic)(d)
        sc = scale_of(T)
        for (m, c) in terms
            allowed(m, order, po) && (t[collect(m)] = sc * c)
        end
        return t
    end

    function dense_error(t, terms, order, po, T)
        sc = scale_of(T)
        return sum(abs(t[collect(m)] - sc * get(terms, m, 0)) for m in monos(order, po))
    end

    function run()
        println("ENV Julia=", VERSION, " GTPSA=", pkgversion(G),
                " TPSAInterface=", pkgversion(TI), " NonlinearNormalForm=", pkgversion(N))
        source_terms = Dict((1, 0, 0) => 2, (0, 1, 1) => -3, (2, 1, 0) => 0.25,
                            (0, 0, 2) => -4, (4, 0, 0) => 6)
        old_terms = Dict((0, 0, 0) => 5, (0, 1, 0) => 11, (0, 0, 2) => 13,
                         (3, 0, 0) => 17, (2, 1, 0) => 19, (5, 0, 0) => 23)
        reproduced = false
        tol = 1e-14

        for (so, sp, do_, dp) in ((6, 2, 3, 1), (3, 1, 6, 2)), T in (Float64, ComplexF64), static in (false, true)
            ds = desc(2, so, 1, sp)
            dd = desc(2, do_, 1, dp)
            @assert ds != dd
            src = polynomial(ds, T, source_terms, so, sp; static)
            expected = Dict(m => c for (m, c) in source_terms if allowed(m, so, sp) && allowed(m, do_, dp))
            errors = Float64[]
            for api in (:setTPS, :interface, :convert_desc)
                dest = polynomial(dd, T, old_terms, do_, dp; static)
                if api === :setTPS
                    G.setTPS!(dest, src; change=true)
                elseif api === :interface
                    TI.copy_tps!(dest, src)
                else
                    G.convert_desc!(dest, src)
                end
                e = dense_error(dest, expected, do_, dp, T)
                push!(errors, e)
                if e > tol
                    reproduced = true
                end
                @assert dest[[2, 1, 0]] == 0.25 * scale_of(T)
                println("PROJECTION api=", api, " type=", T, " static=", static,
                        " orders=", (so, sp, do_, dp), " coefficient_l1_error=", e,
                        " expected=0 constant=", dest[0], " shared_x2p=", dest[[2, 1, 0]],
                        " derivation=dense_monomial_enumeration")
            end
            @assert errors[1] == errors[2] == errors[3]

            zero_source = zero(src)
            dest = polynomial(dd, T, old_terms, do_, dp; static)
            TI.copy_tps!(dest, zero_source)
            zero_norm = G.normTPS(dest)
            if zero_norm > tol
                reproduced = true
            end

            # Controls: scalar zero, explicit clear then copy, allocating conversion, same descriptor.
            dest_sc = polynomial(dd, T, old_terms, do_, dp; static)
            TI.copy_tps!(dest_sc, 0)
            @assert G.normTPS(dest_sc) == 0

            dest_cl = polynomial(dd, T, old_terms, do_, dp; static)
            G.clear!(dest_cl)
            TI.copy_tps!(dest_cl, src)
            @assert dense_error(dest_cl, expected, do_, dp, T) == 0

            converted = G.tpstype(T, G.Dynamic)(src, dd)
            @assert dense_error(converted, expected, do_, dp, T) == 0

            same = polynomial(ds, T, old_terms, so, sp; static)
            TI.copy_tps!(same, src)
            source_expected = Dict(m => c for (m, c) in source_terms if allowed(m, so, sp))
            @assert dense_error(same, source_expected, so, sp, T) == 0

            println("CONTROLS zero_TPS_after_copy_norm=", zero_norm,
                    " expected=0 scalar_zero_norm=0 clear_then_copy_error=0 allocating_error=0 same_descriptor_error=0")
        end

        # Hamiltonian rotation R = (c*x + s*p, -s*x + c*p), c = 3/5, s = 4/5, copied into storage
        # that held a thin sextupole shear (x, p + k*x^2). Exact local Jacobian determinant is 1.
        for Map in (N.DAMap, N.TPSAMap)
            ds = Descriptor(2, 4)
            xs, ps = vars(ds)
            dd = Descriptor(2, 6)
            x, p = vars(dd)
            k = 1.75
            c, s = 3 / 5, 4 / 5
            source = Map(nv=2, v=[c * xs + s * ps, -s * xs + c * ps])
            dest = Map(nv=2, v=[x, p + k * x^2])
            @assert source.q === nothing && dest.q === nothing
            copy!(dest, source)
            J = G.jacobian(dest.v)
            @assert J == [c s; -s c]
            for q in ([0.125, -0.0625], [-0.25, 0.03125])
                got = G.evaluate(dest.v, q)
                exact = [c * q[1] + s * q[2], -s * q[1] + c * q[2]]
                jq = [G.evaluate(G.deriv(dest.v[i], j), q) for i in 1:2, j in 1:2]
                if maximum(abs, got - exact) > tol || abs(det(jq) - 1.0) > tol
                    reproduced = true
                end
                println("MAP type=", Map, " ray=", q, " expected=", exact, " actual=", got,
                        " det_at_origin=", det(J), " expected_local_det=1 actual_local_det=", det(jq),
                        " derivation=symplectic_rotation")
            end
            fresh = Map(nv=2, v=[zero(x), zero(p)])
            copy!(fresh, source)
            @assert G.normTPS(fresh.v[1] - (c * x + s * p)) + G.normTPS(fresh.v[2] - (-s * x + c * p)) == 0
            println("MAP_CONTROL type=", Map, " fresh_destination_error=0")
        end
        println("IndependentChecks DONE reproduced=", reproduced)
        return reproduced
    end
    end

    module DiscoveryChecks
    using GTPSA, LinearAlgebra, Printf
    import TPSAInterface as TI
    import NonlinearNormalForm as N

    BLAS.set_num_threads(1)
    const G = GTPSA

    function run()
        reproduced = false
        tol = 1e-14

        for T in (Float64, ComplexF64), (mo1, mo2) in ((5, 4), (3, 5))
            d1 = Descriptor(2, mo1)
            d2 = Descriptor(2, mo2)
            x = G.vars(d1)
            y = G.vars(d2)
            c = T == Float64 ? 1.0 : 1.0 + 0.5im
            source = c * (1 + 2x[1] + 3x[1]^2 * x[2])
            expected = c * (1 + 2y[1] + 3y[1]^2 * y[2])
            old = c * (7 + 11y[2] + 13y[1]^3)
            target = copy(old)
            G.setTPS!(target, source; change=true)
            residual = G.normTPS(target - expected)
            println("SET type=", T, " orders=", (mo1, mo2), " expected_residual=0 actual_residual=", residual,
                    " coeff_y=", target[[0, 1]], " coeff_x3=", target[[3, 0]])
            if residual > tol
                reproduced = true
            end

            via_interface = copy(old)
            TI.copy_tps!(via_interface, source)
            @assert G.normTPS(via_interface - target) == 0

            G.setTPS!(target, zero(source); change=true)
            z_norm = G.normTPS(target)
            println("ZERO_SOURCE expected_norm=0 actual_norm=", z_norm)
            if z_norm > tol
                reproduced = true
            end

            clean = zero(old); G.setTPS!(clean, source; change=true)
            same = c * (7 + 11x[2] + 13x[1]^3); G.setTPS!(same, source; change=true)
            numeric = copy(old); G.setTPS!(numeric, 0; change=true)
            newcopy = G.tpstype(T, G.Dynamic)(source, d2)
            @assert G.normTPS(clean - expected) == 0
            @assert G.normTPS(same - source) == 0
            @assert G.normTPS(numeric) == 0
            @assert G.normTPS(newcopy - expected) == 0
            println("CONTROLS zero_destination=0 same_descriptor=0 numeric_zero=0 allocating_conversion=0")
        end

        # Free drift H = p^2/2 has q' = q + ell*p, p' = p (det = 1), copied over thin-lens DAMap.
        d1 = Descriptor(2, 3)
        d2 = Descriptor(2, 5)
        x = G.vars(d1)
        y = G.vars(d2)
        ell = 0.75
        k = 0.5
        src = N.DAMap(nv=2, v=[x[1] + ell * x[2], x[2]])
        dst = N.DAMap(nv=2, v=[y[1], y[2] - k * y[1]])
        copy!(dst, src)
        J = G.jacobian(dst.v)
        S = [0.0 1.0; -1.0 0.0]
        symp_res = maximum(abs, J' * S * J - S)
        println("MAP expected_jacobian=", [1.0 ell; 0.0 1.0], " actual_jacobian=", J)
        println("MAP expected_det=1 actual_det=", det(J), " symplectic_residual=", symp_res)
        if maximum(abs, J - [1.0 ell; 0.0 1.0]) > tol || abs(det(J) - 1.0) > tol || symp_res > tol
            reproduced = true
        end
        max_ray_err = 0.0
        for i in 1:16
            q = (i - 8.5) / 1000
            p = (i % 5 - 2) / 10000
            expected = [q + ell * p, p]
            actual = G.evaluate(dst.v, [q, p])
            max_ray_err = max(max_ray_err, maximum(abs, actual - expected))
            if maximum(abs, actual - expected) > tol
                reproduced = true
            end
        end
        @printf("RAYS count=16 max_error=%.4g expected=0 derivation=free_drift\n", max_ray_err)
        fresh = N.DAMap(nv=2, v=zero.(y))
        copy!(fresh, src)
        @assert G.jacobian(fresh.v) == [1.0 ell; 0.0 1.0]
        println("MAP_CONTROL fresh_destination_det=", det(G.jacobian(fresh.v)))
        println("DiscoveryChecks DONE reproduced=", reproduced)
        return reproduced
    end
    end

    r1 = IndependentChecks.run()
    r2 = DiscoveryChecks.run()
    println((r1 || r2) ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | GTPSA 1.5.6 (`a5790a7deaa6`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | GTPSA 1.5.6 (`a5790a7deaa6`), source, Julia 1.13.2, CPU, Float64, serial |

