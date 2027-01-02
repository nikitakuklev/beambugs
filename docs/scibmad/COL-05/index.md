---
title: "COL-05: DAMap keyword constructor misinfers coasting nv and fails on short descriptors"
hide:
  - toc
---

# COL-05 — `DAMap` keyword constructor misinfers coasting `nv` and fails on short descriptors

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) |
| Pull request | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/107]], fix |
| Source | [`NonlinearNormalForm.jl/src/map.jl:317-343`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L317-L343)<br>[`NonlinearNormalForm.jl/src/map.jl:133-138`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L133-L138)<br>[`NonlinearNormalForm.jl/src/utils.jl:382-390`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/utils.jl#L382-L390)<br>[`map.jl:291`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L291)<br>[`map.jl:317-334`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L317-L334)<br>[`map.jl:343`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L343)<br>[`map.jl:324-328`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L324-L328)<br>[`map.jl:322-323`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L322-L323)<br>[`utils.jl:382-390`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/utils.jl#L382-L390)<br>[`map.jl:338`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L338)<br>[`map.jl:343`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L343)<br>[`map.jl:133-138`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/map.jl#L133-L138) |

Constructing a `DAMap` or `TPSAMap` without an explicit orbital-variable count `nv` silently misclassifies non-coasting maps as coasting and throws `BoundsError` on truncated power series (TPSA) descriptors with fewer than six differentials. Map composition requires every dynamical coordinate to evolve rather than stay fixed as a parameter. For a 6×8 linear map with parameter coupling `M[6, 7] = 0.5000`, `nv` is inferred as 5 instead of 6, giving `(m ∘ m)[6, 7] = 0.5000` instead of 1.000; rays with `v₆ = x₆ + x₁²` similarly infer `nv = 5` and yield 1.000 instead of 2.000 for the `x₁²` coefficient of `(m ∘ m).v[6]`. Passing `nv` explicitly produces exact compositions and constructs two-differential maps without error.

Run `julia COL-05.jl`.

??? example "Reproducer: COL-05.jl"

    [Download COL-05.jl](COL-05.jl)

    ```julia
    # COL-05: `DAMap` keyword constructor misinfers coasting `nv` and fails on short descriptors
    #
    # Constructing a `DAMap` or `TPSAMap` without an explicit orbital-variable count `nv` silently
    # misclassifies non-coasting maps as coasting and throws `BoundsError` on truncated power series
    # (TPSA) descriptors with fewer than six differentials. Map composition requires every dynamical
    # coordinate to evolve rather than stay fixed as a parameter. For a 6×8 linear map with parameter
    # coupling `M[6, 7] = 0.5000`, `nv` is inferred as 5 instead of 6, giving `(m ∘ m)[6, 7] = 0.5000`
    # instead of 1.000; rays with `v₆ = x₆ + x₁²` similarly infer `nv = 5` and yield 1.000 instead of
    # 2.000 for the `x₁²` coefficient of `(m ∘ m).v[6]`. Passing `nv` explicitly produces exact
    # compositions and constructs two-differential maps without error.
    #
    # The script builds `DAMap` and `TPSAMap` instances without `nv` for a 6×8 matrix with
    # `M[6, 7] = 0.5`, a 6×6 matrix with `M[6, 6] = 1 + 1e-9`, rays with `v₆ = x₆ + x₁²` and
    # `v₆ = x₆ + 0.5 p₁`, and a two-differential `Descriptor(2, 2)`, comparing each against an explicit
    # `nv` and exact algebraic map composition. Fixed-part controls verify that `v0 = zeros(6)`,
    # bunched 6×6 `v_matrix`, `s = zeros(6, 6)` and argument-free calls on `Descriptor(6, 2)` now infer
    # `nv = 6` without crashing.
    using NonlinearNormalForm, GTPSA, LinearAlgebra, Printf
    import NonlinearNormalForm as NNF, TPSAInterface as TI

    rot2(q) = [cospi(2q) sinpi(2q); -sinpi(2q) cospi(2q)]

    function main()
        println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF), " GTPSA=", pkgversion(GTPSA))

        d6 = Descriptor(6, 2)
        d8 = Descriptor(8, 2)
        d2 = Descriptor(2, 2)

        A = zeros(6, 6)
        for (j, q) in enumerate((0.21, 0.31, 0.07))
            A[2j-1:2j, 2j-1:2j] = rot2(q)
        end

        reproduced = false

        # Case 1: 6x8 matrix with parameter coupling M[6,7] = 0.5 (x6 -> x6 + 0.5 p1).
        # Exact composition twice: x6 -> x6 + 1.0 p1.
        M = zeros(6, 8)
        M[1:2, 1:2] = rot2(0.21)
        M[3:4, 3:4] = rot2(0.31)
        M[5, 5] = 1.0
        M[6, 6] = 1.0
        M[6, 7] = 0.5
        for K in (DAMap, NNF.TPSAMap)
            m_inf = K(tpsa = d8, v_matrix = M)
            m_exp = K(tpsa = d8, v_matrix = M, nv = 6)
            c_inf = TI.geti((m_inf ∘ m_inf).v[6], 7)
            c_exp = TI.geti((m_exp ∘ m_exp).v[6], 7)
            bad = NNF.nvars(m_inf) != 6 || abs(c_inf - 1.0) > 1e-12
            bad && (reproduced = true)
            @assert NNF.nvars(m_exp) == 6 && abs(c_exp - 1.0) < 1e-14
            @printf("MATRIX_PARAM %-7s inferred=(nv=%d,np=%d) mm67=%.6g explicit_nv6=%.6g expected=1 derivation=linear_map_square\n",
                    string(nameof(K)), NNF.nvars(m_inf), NNF.nparams(m_inf), c_inf, c_exp)
        end

        # Case 2: 6x6 matrix with near-unit diagonal M[6,6] = 1 + 1e-9.
        # Exact composition twice: (1 + 1e-9)^2 - 1 = 2e-9 + 1e-18.
        C = copy(A)
        C[5:6, 5:6] = [1.0 0.3; 0.0 1.0 + 1e-9]
        exact_diag = (1.0 + 1e-9)^2 - 1.0
        for K in (DAMap, NNF.TPSAMap)
            m_inf = K(tpsa = d6, v_matrix = C)
            m_exp = K(tpsa = d6, v_matrix = C, nv = 6)
            d_inf = TI.geti((m_inf ∘ m_inf).v[6], 6) - 1.0
            d_exp = TI.geti((m_exp ∘ m_exp).v[6], 6) - 1.0
            bad = NNF.nvars(m_inf) != 6 || abs(d_inf - exact_diag) > 1e-12
            bad && (reproduced = true)
            @assert NNF.nvars(m_exp) == 6 && abs(d_exp - exact_diag) < 1e-15
            @printf("MATRIX_NEAR1 %-7s inferred=(nv=%d,np=%d) mm66_minus1=%.6e explicit_nv6=%.6e expected=%.6e derivation=linear_map_square\n",
                    string(nameof(K)), NNF.nvars(m_inf), NNF.nparams(m_inf), d_inf, d_exp, exact_diag)
        end

        # Case 3: rays with v6 = x6 + x1^2 (check_coast inspects only the first nonzero monomial).
        # Exact composition twice: x6 -> x6 + 2 x1^2.
        x = vars(d6)
        v_nl = [x[1:5]; x[6] + x[1]^2]
        mono = [2, 0, 0, 0, 0, 0]
        for K in (DAMap, NNF.TPSAMap)
            m_inf = K(v = v_nl)
            m_exp = K(v = v_nl, nv = 6)
            q_inf = TI.getm((m_inf ∘ m_inf).v[6], mono)
            q_exp = TI.getm((m_exp ∘ m_exp).v[6], mono)
            bad = NNF.nvars(m_inf) != 6 || abs(q_inf - 2.0) > 1e-12
            bad && (reproduced = true)
            @assert NNF.nvars(m_exp) == 6 && abs(q_exp - 2.0) < 1e-14
            @printf("RAYS_NONLIN  %-7s inferred=(nv=%d,np=%d) mm6_x1sq=%.6g explicit_nv6=%.6g expected=2 derivation=polynomial_map_square\n",
                    string(nameof(K)), NNF.nvars(m_inf), NNF.nparams(m_inf), q_inf, q_exp)
        end

        # Case 4: rays with v6 = x6 + 0.5 p1 on Descriptor(8, 2).
        # Exact composition twice: x6 -> x6 + 1.0 p1.
        y = vars(d8)
        v_p = [y[1:5]; y[6] + 0.5 * y[7]]
        for K in (DAMap, NNF.TPSAMap)
            m_inf = K(v = v_p)
            m_exp = K(v = v_p, nv = 6)
            c_inf = TI.geti((m_inf ∘ m_inf).v[6], 7)
            c_exp = TI.geti((m_exp ∘ m_exp).v[6], 7)
            bad = NNF.nvars(m_inf) != 6 || abs(c_inf - 1.0) > 1e-12
            bad && (reproduced = true)
            @assert NNF.nvars(m_exp) == 6 && abs(c_exp - 1.0) < 1e-14
            @printf("RAYS_PARAM   %-7s inferred=(nv=%d,np=%d) mm67=%.6g explicit_nv6=%.6g expected=1 derivation=linear_map_square\n",
                    string(nameof(K)), NNF.nvars(m_inf), NNF.nparams(m_inf), c_inf, c_exp)
        end

        # Case 5: fewer than DEFAULT_NVARS (6) differentials -> np = 2 - 6 = -4, BoundsError in init_map_x.
        for (label, K, kw) in (
            ("DAMap_tpsa_only",   DAMap,       (;)),
            ("DAMap_with_q",      DAMap,       (; q = [1.0, 0.0, 0.0, 0.0])),
            ("DAMap_vmat_I",      DAMap,       (; v_matrix = I)),
            ("TPSAMap_tpsa_only", NNF.TPSAMap, (;)),
        )
            m_ok = K(; tpsa = d2, nv = 2, kw...)
            @assert NNF.nvars(m_ok) == 2 && NNF.nparams(m_ok) == 0
            try
                m_bad = K(; tpsa = d2, kw...)
                @printf("SHORT_DESC %-18s inferred=(nv=%d,np=%d) explicit_nv2=(2,0)\n",
                        label, NNF.nvars(m_bad), NNF.nparams(m_bad))
            catch err
                err isa BoundsError && (reproduced = true)
                msg = first(split(sprint(showerror, err), '\n'))
                @printf("SHORT_DESC %-18s error=%s explicit_nv2=(2,0) expected=construct_or_clear_error derivation=ndiffs_lt_DEFAULT_NVARS\n",
                        label, msg)
            end
        end

        # Fixed-part controls (repaired by NonlinearNormalForm#107): Descriptor(6, 2) without v.
        for K in (DAMap, NNF.TPSAMap)
            n_v0 = NNF.nvars(K(tpsa = d6, v0 = zeros(6)))
            n_A = NNF.nvars(K(tpsa = d6, v_matrix = A))
            n_s = NNF.nvars(K(tpsa = d6, s = zeros(6, 6)))
            n_none = NNF.nvars(K(tpsa = d6))
            m_I6 = K(tpsa = d6, v_matrix = Matrix(1.0I, 6, 6))
            @printf("FIXED_CTRL %-7s v0=%d bunched_A=%d s=%d none=%d I6=(nv=%d,np=%d) expected=6_for_noncoasting\n",
                    string(nameof(K)), n_v0, n_A, n_s, n_none, NNF.nvars(m_I6), NNF.nparams(m_I6))
            @assert n_v0 == 6 && n_A == 6 && n_s == 6 && n_none == 6
        end

        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source, Julia 1.13.2, CPU, Float64, serial |

