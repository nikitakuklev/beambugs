---
title: "OPT-33: Scaled identity addition, subtraction and composition ignore the scale"
hide:
  - toc
---

# OPT-33 — Scaled identity addition, subtraction and composition ignore the scale

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) |
| Source | [`src/operators.jl:87`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/operators.jl#L87)<br>[`:126`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/operators.jl#L126)<br>[`:95`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/operators.jl#L95)<br>[`:134`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/operators.jl#L134)<br>[`src/map.jl:752-753`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L752-L753)<br>[`src/map.jl:754-757`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L754-L757)<br>[`docs/src/index.md:21`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/docs/src/index.md#L21) |

For a NonlinearNormalForm `DAMap`, `TPSAMap` or `VectorField` M and a scaled identity λI, `M + λI`, `λI + M` and `M - λI` ignore λ and change each orbital diagonal coefficient and the quaternion scalar part `q0` by +1 or −1; map composition `M ∘ (λI)` and `(λI) ∘ M` likewise ignore λ and return a copy of M. Coefficient arithmetic requires M + 0I = M and a shift of λ on the orbital diagonal and `q0`, while composition with λI scales the map's inputs or outputs by λ: for `(2x + 0.125p + 0.75x², −0.2x + 3p − 0.3x²)` with `q0 = 1 + 0.25x`, `M + 0I` returns diagonal `(3, 4)` and `q0 = 2`, `M - 3I` returns `(1, 2)` and `q0 = 0` instead of `(−1, 0)` and `−2`, and `M ∘ (2I)` returns `(x, x²)` coefficients `(2, 0.75)` instead of `(4, 3)`. Unit-scale addition, right subtraction and composition (`λ = 1`) agree, and scalar multiplication `M * (λI)` and `(λI) * M` honour λ.

Run `julia OPT-33.jl`.

??? example "Reproducer: OPT-33.jl"

    [Download OPT-33.jl](OPT-33.jl)

    ```julia
    # OPT-33: Scaled identity addition, subtraction and composition ignore the scale
    #
    # For a NonlinearNormalForm `DAMap`, `TPSAMap` or `VectorField` M and a scaled identity λI,
    # `M + λI`, `λI + M` and `M - λI` ignore λ and change each orbital diagonal coefficient and the
    # quaternion scalar part `q0` by +1 or −1; map composition `M ∘ (λI)` and `(λI) ∘ M` likewise
    # ignore λ and return a copy of M. Coefficient arithmetic requires M + 0I = M and a shift of λ on
    # the orbital diagonal and `q0`, while composition with λI scales the map's inputs or outputs by λ:
    # for `(2x + 0.125p + 0.75x², −0.2x + 3p − 0.3x²)` with `q0 = 1 + 0.25x`, `M + 0I` returns
    # diagonal `(3, 4)` and `q0 = 2`, `M - 3I` returns `(1, 2)` and `q0 = 0` instead of `(−1, 0)` and
    # `−2`, and `M ∘ (2I)` returns `(x, x²)` coefficients `(2, 0.75)` instead of `(4, 3)`. Unit-scale
    # addition, right subtraction and composition (`λ = 1`) agree, and scalar multiplication
    # `M * (λI)` and `(λI) * M` honour λ.
    #
    # The script imports `NonlinearNormalForm`, `GTPSA`, `TPSAInterface` and `LinearAlgebra` directly.
    # On `Descriptor(2, 3)` it builds the two-ray map `(2x + 0.125p + 0.75x², −0.2x + 3p − 0.3x²)`
    # with spin quaternion `(1 + 0.25x, 0.1p, −0.2x, 0.3xp)` as a `DAMap`, a `TPSAMap` and a
    # `VectorField`, and compares `M + λI`, `λI + M` and `M - λI` for λ = 0, 2, 3 and −3 (with λ = 1
    # as a passing control) against explicit scaled-identity objects on both orbital and spin
    # components. For the unit-diagonal `DAMap` `(x, p + 0.25x²)` it checks that `M - 3I` and
    # `M + (-3I)` give two distinct wrong diagonals. It then compares `M ∘ (λI)` and `(λI) ∘ M` for
    # λ = 0, 2 and −3 (with λ = 1, `M * (2I)` and `(2I) * M` as passing controls) against composition
    # with the explicit linear scaling map `S = (λx, λp)` on both `DAMap` and `TPSAMap`.
    using NonlinearNormalForm, GTPSA, LinearAlgebra, Printf
    import NonlinearNormalForm as NNF, TPSAInterface as TI
    BLAS.set_num_threads(1)

    function main()
        println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF),
                " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI))

        d = Descriptor(2, 3)
    x, p = vars(d)
    v_rays = [2x + 0.125p + 0.75x * x, -0.2x + 3p - 0.3x * x]
    q_init = [1.0 + 0.25x, 0.1p, -0.2x, 0.3x * p]

    add_reproduced = true
    for (tname, ctor) in (
        ("DAMap",       (v, q) -> DAMap(nv=2, v=copy.(v), q=copy.(q))),
        ("TPSAMap",     (v, q) -> TPSAMap(nv=2, v=copy.(v), q=copy.(q))),
        ("VectorField", (v, q) -> VectorField(v=copy.(v), q=copy.(q))),
    )
        m = ctor(v_rays, q_init)
        id1 = ctor([x, p], [1.0 + 0 * x, 0 * x, 0 * x, 0 * x])
        @assert norm((m + id1) - (m + I)) == 0
        @assert norm((id1 + m) - (I + m)) == 0
        @assert norm((m - id1) - (m - I)) == 0

        for scale in (0.0, 2.0, 3.0, -3.0)
            J = scale * I
            id_s = ctor([scale * x, scale * p], [scale + 0 * x, 0 * x, 0 * x, 0 * x])
            for (opname, actual, oracle) in (
                ("M+lambdaI", m + J, m + id_s),
                ("lambdaI+M", J + m, id_s + m),
                ("M-lambdaI", m - J, m - id_s),
            )
                d_act = [TI.geti(actual.v[i], i) for i in 1:2]
                d_exp = [TI.geti(oracle.v[i], i) for i in 1:2]
                q0_act = TI.scalar(actual.q.q0)
                q0_exp = TI.scalar(oracle.q.q0)
                res_v = maximum(TI.norm_tps(actual.v[i] - oracle.v[i]) for i in 1:2)
                res_q = maximum(TI.norm_tps(actual.q[i] - oracle.q[i]) for i in 1:4)
                add_reproduced &= (res_v > 0.5 && res_q > 0.5)
                if scale in (0.0, 3.0) || tname == "DAMap"
                    @printf("ADD type=%-11s lambda=%g op=%-9s diag=%s expected=%s q0=%g expected_q0=%g res_v=%.16g res_q=%.16g\n",
                            tname, scale, opname, string(d_act), string(d_exp), q0_act, q0_exp, res_v, res_q)
                end
            end
        end
    end

    original = DAMap(nv=2, v=[x, p + 0.25x * x])
    d_sub = diag(NNF.jacobian(original - 3I))
    d_add = diag(NNF.jacobian(original + (-3I)))
    println("unit_diagonal_map_direct_M_minus_3I_diag=", d_sub,
            " M_plus_negative_3I_diag=", d_add, " both_should_equal=", [-2.0, -2.0])
    add_reproduced &= (d_sub == [0.0, 0.0] && d_add == [2.0, 2.0])

    comp_reproduced = true
    for (tname, ctor) in (
        ("DAMap",   v -> DAMap(nv=2, v=copy.(v))),
        ("TPSAMap", v -> TPSAMap(nv=2, v=copy.(v))),
    )
        m = ctor(v_rays)
        # Passing controls: λ = 1 composition and scalar multiplication with 2I
        s1 = ctor([x, p])
        @assert norm((m ∘ (1.0 * I)) - (m ∘ s1)) == 0
        @assert norm(((1.0 * I) ∘ m) - (s1 ∘ m)) == 0
        ms = m * (2I)
        sm = (2I) * m
        @assert norm(ms - 2 * m) == 0 && norm(sm - 2 * m) == 0
        @printf("CONTROL type=%-7s m*(2I)_(x,x2)=(%.4g,%.4g) residual_vs_2m=%.4g (2I)*m_residual=%.4g\n",
                tname, ms.v[1][[1, 0]], ms.v[1][[2, 0]], norm(ms - 2 * m), norm(sm - 2 * m))

        for scale in (0.0, 2.0, -3.0)
            J = scale * I
            S = ctor([scale * x, scale * p])
            r_right = m ∘ J
            r_left = J ∘ m
            o_right = m ∘ S
            o_left = S ∘ m
            res_r = norm(r_right - o_right)
            res_l = norm(r_left - o_left)
            diff_r_m = norm(r_right - m)
            diff_l_m = norm(r_left - m)
            comp_reproduced &= (diff_r_m == 0 && diff_l_m == 0 && res_r > 1.0 && res_l > 1.0)
            @printf("COMP type=%-7s lambda=%g m∘λI_(x,x2)=(%.4g,%.4g) expected=(%.4g,%.4g) res_right=%.6g res_left=%.6g diff_vs_m=(%.4g,%.4g)\n",
                    tname, scale,
                    r_right.v[1][[1, 0]], r_right.v[1][[2, 0]],
                    o_right.v[1][[1, 0]], o_right.v[1][[2, 0]],
                    res_r, res_l, diff_r_m, diff_l_m)
        end
    end

        println((add_reproduced && comp_reproduced) ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |

