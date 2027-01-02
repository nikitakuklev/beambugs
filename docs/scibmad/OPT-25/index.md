---
title: "OPT-25: VectorField keyword constructor fails unless v is given"
hide:
  - toc
---

# OPT-25 — `VectorField` keyword constructor fails unless `v` is given

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-24 on NonlinearNormalForm release [v0.5.3](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.5.3) (`7e40539`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/107]], fix |
| Source | [`src/vectorfield.jl:138-180`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L138-L180)<br>[`nv = length(v)`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L156)<br>[`setray!`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L175)<br>[`vectorfield.jl:138-145`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L138-L145)<br>[`:162`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L162) |

With a valid TPSA definition `init`, NonlinearNormalForm's `VectorField` keyword constructor throws `MethodError: no method matching length(::Nothing)` whenever the orbital rays `v` are omitted. This blocks `init` with a matrix `v_matrix`, `init` with spin-only input, and `init` alone, because the constructor counts `v` before reaching the branch intended to allocate missing rays. For a 2×2 rotation generator on `Descriptor(2, 2)`, explicit rays build the expected field and the `DAMap` matrix constructor reproduces the matrix exactly. Literal `VectorField()` instead fails earlier because no TPSA definition was supplied; it does not demonstrate this counting error.

Run `julia OPT-25.jl`.

??? example "Reproducer: OPT-25.jl"

    [Download OPT-25.jl](OPT-25.jl)

    ```julia
    # OPT-25: `VectorField` keyword constructor fails unless `v` is given
    #
    # With a valid TPSA definition `init`, NonlinearNormalForm's `VectorField` keyword constructor
    # throws `MethodError: no method matching length(::Nothing)` whenever the orbital rays `v` are
    # omitted. This blocks `init` with a matrix `v_matrix`, `init` with spin-only input, and `init`
    # alone, because the constructor counts `v` before reaching the branch intended to allocate missing
    # rays. For a 2×2 rotation generator on `Descriptor(2, 2)`, explicit rays build the expected field
    # and the `DAMap` matrix constructor reproduces the matrix exactly. Literal `VectorField()` instead
    # fails earlier because no TPSA definition was supplied; it does not demonstrate this counting
    # error.
    #
    # The script imports `NonlinearNormalForm`, `GTPSA` and `TPSAInterface` directly and tests the
    # `VectorField` keyword constructor without `v` on `Descriptor(2, 2)` and `Descriptor(6, 2)`. It
    # checks `v_matrix = M` with both `tpsa` and legacy `init`, verifies `exp(VectorField(tpsa=d2,
    # v_matrix=0.1M), m)` against the exact 0.1 rad rotation matrix, checks `q`-only and `tpsa`-only
    # calls with and without explicit `nv`, and runs the explicit-ray `VectorField` and `DAMap`
    # controls.
    using NonlinearNormalForm, GTPSA
    import NonlinearNormalForm as NNF, TPSAInterface as TI

    function main()
        println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF),
                " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI))

        d2 = Descriptor(2, 2)
        d6 = Descriptor(6, 2)
        x, p = vars(d2)
        M = [0.0 1.0; -1.0 0.0]

        lin(F) = [TI.geti(F.v[i], j) for i in 1:length(F.v), j in 1:length(F.v)]
        res(f) = try
            (true, f())
        catch err
            (false, string(typeof(err)) * ": " * first(split(sprint(showerror, err), '\n')))
        end

        ok_mat, r_mat = res(() -> lin(VectorField(tpsa = d2, v_matrix = M)))
        ok_init, r_init = res(() -> lin(VectorField(init = d2, v_matrix = M)))
        ok_q2, r_q2 = res(() -> NNF.nvars(VectorField(tpsa = d2, q = [1.0, 0.0, 0.0, 0.0])))
        ok_t2, r_t2 = res(() -> NNF.nvars(VectorField(tpsa = d2)))
        ok_q2nv, r_q2nv = res(() -> NNF.nvars(VectorField(tpsa = d2, nv = 2, q = [1.0, 0.0, 0.0, 0.0])))
        ok_t2nv, r_t2nv = res(() -> NNF.nvars(VectorField(tpsa = d2, nv = 2)))
        ok_q6, r_q6 = res(() -> NNF.nvars(VectorField(tpsa = d6, q = [1.0, 0.0, 0.0, 0.0])))
        ok_t6, r_t6 = res(() -> NNF.nvars(VectorField(tpsa = d6)))

        println("VectorField(tpsa=d2, v_matrix=M)            -> ", r_mat, "  expected ", M)
        println("VectorField(init=d2, v_matrix=M)            -> ", r_init, "  expected ", M)
        println("VectorField(tpsa=d2, q=[1,0,0,0])           -> ", r_q2)
        println("VectorField(tpsa=d2)                        -> ", r_t2)
        println("VectorField(tpsa=d2, nv=2, q=[1,0,0,0])     -> nv = ", r_q2nv, "  expected 2")
        println("VectorField(tpsa=d2, nv=2)                  -> nv = ", r_t2nv, "  expected 2")
        println("VectorField(tpsa=d6, q=[1,0,0,0])           -> nv = ", r_q6, "  expected 6")
        println("VectorField(tpsa=d6)                        -> nv = ", r_t6, "  expected 6")

        # Analytic check: exp(0.1 M) = [cos(0.1) sin(0.1); -sin(0.1) cos(0.1)].
        m_id = DAMap(v = [x, p], nv = 2)
        F_rot = VectorField(tpsa = d2, v_matrix = 0.1 * M)
        R_exact = [cos(0.1) sin(0.1); -sin(0.1) cos(0.1)]
        exp_err = maximum(abs, NNF.jacobian(exp(F_rot, m_id)) - R_exact)
        println("exp(VectorField(tpsa=d2, v_matrix=0.1M))    -> max|J - exp(0.1M)| = ", exp_err,
                "  expected = 0  derivation=exact_rotation_matrix")

        # Independent controls: explicit rays and DAMap with v_matrix.
        F_v = VectorField(v = [M[1, 1] * x + M[1, 2] * p, M[2, 1] * x + M[2, 2] * p])
        m_mat = DAMap(tpsa = d2, nv = 2, v_matrix = M)
        println("independent: VectorField(v = M*[x,p]) rays  = ", lin(F_v))
        println("independent: DAMap(tpsa=d2, nv=2, v_matrix) = ", lin(m_mat))
        @assert lin(F_v) == M && lin(m_mat) == M

        # Fixed contract (#107): v_matrix infers nv = size(v_matrix, 1), omitted v/v_matrix defaults to
        # DEFAULT_NVARS = 6 and rejects nv > ndiffs(tpsa) with a clear error rather than length(::Nothing).
        reproduced = !(ok_mat && r_mat == M) ||
                     !(ok_init && r_init == M) ||
                     exp_err > 1e-14 ||
                     !(ok_q2nv && r_q2nv == 2) ||
                     !(ok_t2nv && r_t2nv == 2) ||
                     !(ok_q6 && r_q6 == 6) ||
                     !(ok_t6 && r_t6 == 6) ||
                     ok_q2 || occursin("length(::Nothing)", r_q2) ||
                     ok_t2 || occursin("length(::Nothing)", r_t2)
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-24</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), source with the proposed fix for COL-05 applied, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-24</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), pinned and main-branch sources, Julia 1.13.2, CPU, Float64 |

