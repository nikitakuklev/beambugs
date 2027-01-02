---
title: "OPT-27: q_map initialization is skipped unless q is supplied"
hide:
  - toc
---

# OPT-27 — `q_map` initialization is skipped unless `q` is supplied

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-28 on NonlinearNormalForm release [v0.5.3](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.5.3) (`7e40539`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/93]], fix |
| Source | [`src/vectorfield.jl:176-177`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L176-L177)<br>[`src/map.jl:387-388`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/map.jl#L387-L388)<br>[`vectorfield.jl:164-169`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L164-L169)<br>[`src/set.jl:56-84`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/set.jl#L56-L84) |

NonlinearNormalForm's `VectorField`, `DAMap` and `TPSAMap` keyword constructors allocate spin storage when given `q_map`, a matrix of linear quaternion coefficients, but leave those coefficients zero unless the constant quaternion `q` is also given. With explicit orbital rays and map dimensions, requesting (q1[x], q3[p]) = (0.375, −0.125) returns (0, 0) in all three constructors. An explicit zero `q` or a direct `setquat!` call preserves both coefficients exactly. A pure linear `VectorField` spin generator legitimately has a zero constant quaternion, so this is a genuine spin-initialization failure. The map tests establish the omitted coefficients without asserting that a zero constant quaternion represents a physical spin rotation.

Run `julia OPT-27.jl`.

??? example "Reproducer: OPT-27.jl"

    [Download OPT-27.jl](OPT-27.jl)

    ```julia
    # OPT-27: `q_map` initialization is skipped unless `q` is supplied
    #
    # NonlinearNormalForm's `VectorField`, `DAMap` and `TPSAMap` keyword constructors allocate spin
    # storage when given `q_map`, a matrix of linear quaternion coefficients, but leave those
    # coefficients zero unless the constant quaternion `q` is also given. With explicit orbital rays and
    # map dimensions, requesting (q1[x], q3[p]) = (0.375, −0.125) returns (0, 0) in all three
    # constructors. An explicit zero `q` or a direct `setquat!` call preserves both coefficients
    # exactly. A pure linear `VectorField` spin generator legitimately has a zero constant quaternion,
    # so this is a genuine spin-initialization failure. The map tests establish the omitted coefficients
    # without asserting that a zero constant quaternion represents a physical spin rotation.
    #
    # The script imports `NonlinearNormalForm`, `GTPSA`, `TPSAInterface` and `LinearAlgebra` directly on
    # `Descriptor(2, 3)`. For `VectorField`, `DAMap` and `TPSAMap`, it requests `(q1[x], q3[p]) =
    # (0.375, -0.125)` through `q_map` alone, with explicit `q = zeros(4)`, with `q = [1, 0, 0, 0]`,
    # with `q = I`, and without `v` (`tpsa=d, nv=2`), comparing each against a direct `setquat!` call.
    using NonlinearNormalForm, GTPSA, LinearAlgebra
    import NonlinearNormalForm as NNF, TPSAInterface as TI

    function main()
        println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF),
                " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI))
        BLAS.set_num_threads(1)

        d = Descriptor(2, 3)
        x, p = vars(d)
        z = zero(x)
        qm = zeros(4, 2)
        qm[2, 1] = 0.375
        qm[4, 2] = -0.125
        expected_pair = (qm[2, 1], qm[4, 2])

        pair(m) = (TI.geti(m.q.q1, 1), TI.geti(m.q.q3, 2))
        lin(m) = [TI.geti(m.q[i], j) for i in 1:4, j in 1:2]
        con(m) = [TI.scalar(m.q[i]) for i in 1:4]

        reproduced = false
        for kind in (VectorField, DAMap, NNF.TPSAMap)
            kw = kind === VectorField ? (; v = [z, z]) : (; nv = 2, v = [x, p])
            a = kind(; kw..., q_map = qm)
            c0 = kind(; kw..., q = zeros(4), q_map = qm)
            c1 = kind(; kw..., q = [1.0, 0.0, 0.0, 0.0], q_map = qm)
            cI = kind(; kw..., q = I, q_map = qm)
            nv_only = kind(; tpsa = d, nv = 2, q_map = qm)

            @assert a.q !== nothing
            # Independent check: direct setquat! on a fresh zero destination.
            ref = zero(a)
            NNF.setquat!(ref.q; q_map = qm)
            @assert lin(ref) == qm && con(ref) == zeros(4)

            bad = lin(a) != qm || con(a) != zeros(4) ||
                  lin(c0) != qm || con(c0) != zeros(4) ||
                  lin(c1) != qm || con(c1) != [1.0, 0.0, 0.0, 0.0] ||
                  lin(cI) != qm || con(cI) != [1.0, 0.0, 0.0, 0.0] ||
                  lin(nv_only) != qm || con(nv_only) != zeros(4)
            bad && (reproduced = true)

            println(rpad(string(nameof(kind)), 12),
                    " alone = ", pair(a),
                    "  q=0 = ", pair(c0),
                    "  q=[1,0,0,0] = ", pair(c1),
                    "  q=I = ", pair(cI),
                    "  no v = ", pair(nv_only),
                    "  direct setquat! = ", pair(ref),
                    "  expected = ", expected_pair)
        end
        println("VectorField zero constant is a valid spin generator")
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |

