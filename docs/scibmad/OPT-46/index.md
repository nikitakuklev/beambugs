---
title: "OPT-46: normal crashes on spin maps when only one of res or spin_res is passed, and docs use wrong keywords"
hide:
  - toc
---

# OPT-46 — `normal` crashes on spin maps when only one of `res` or `spin_res` is passed, and docs use wrong keywords

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) |
| Source | [`src/normal.jl:8`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L8)<br>[`src/normal.jl:259`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L259)<br>[`src/normal.jl:509-515`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L509-L515)<br>[`src/normal.jl:466-473`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/src/normal.jl#L466-L473)<br>[`docs/src/index.md:48`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/docs/src/index.md#L48)<br>[`README.md:50`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/e21cf88831f2f627548d16229866d15698b0bbde/README.md#L50) |

On a `DAMap` with spin, calling `normal(m; res=...)` with default `spin_res=nothing` throws `MethodError: no method matching length(::Nothing)` at `src/normal.jl:515`, and the mirror call `normal(m; spin_res=...)` with default `res=nothing` throws `MethodError: no method matching size(::Nothing, ::Int64)`. Although `normal` defaults both keywords independently to `nothing`, `is_spin_resonance` guards only `isnothing(res) && isnothing(spin_res)` before comparing `size(res, 2) == length(spin_res)`, blocking single-keyword calls such as the `res = [1; -1]` equal-tune workaround on spin maps. Calling `normal(m)` with both omitted, calling `normal(m_nospin; res=[1; -1])` without spin, or passing both keywords (`res = [1; -1], spin_res = [0]`) succeeds. In addition, the only user documentation of these keywords (`docs/src/index.md:48` and `README.md:50`) writes nonexistent keywords `m = [0; 1], m_spin = [-1]`, which throw `MethodError`.

Run `julia OPT-46.jl`.

??? example "Reproducer: OPT-46.jl"

    [Download OPT-46.jl](OPT-46.jl)

    ```julia
    # OPT-46: `normal` crashes on spin maps when only one of `res` or `spin_res` is passed, and docs use wrong keywords
    #
    # On a `DAMap` with spin, calling `normal(m; res=...)` with default `spin_res=nothing` throws
    # `MethodError: no method matching length(::Nothing)` at `src/normal.jl:515`, and the mirror call
    # `normal(m; spin_res=...)` with default `res=nothing` throws
    # `MethodError: no method matching size(::Nothing, ::Int64)`. Although `normal` defaults both
    # keywords independently to `nothing`, `is_spin_resonance` guards only
    # `isnothing(res) && isnothing(spin_res)` before comparing `size(res, 2) == length(spin_res)`,
    # blocking single-keyword calls such as the `res = [1; -1]` equal-tune workaround on spin maps.
    # Calling `normal(m)` with both omitted, calling `normal(m_nospin; res=[1; -1])` without spin, or
    # passing both keywords (`res = [1; -1], spin_res = [0]`) succeeds. In addition, the only user
    # documentation of these keywords (`docs/src/index.md:48` and `README.md:50`) writes nonexistent
    # keywords `m = [0; 1], m_spin = [-1]`, which throw `MethodError`.
    #
    # Imports `NonlinearNormalForm`, `GTPSA`, `TPSAInterface`, and `LinearAlgebra` directly. Constructs
    # self-contained 4D symplectic spin maps (both distinct-tune and equal-tune) and a spinless twin,
    # verifies `MethodError` on `normal(m; res=...)` (default `spin_res=nothing`),
    # `normal(m; spin_res=...)` (default `res=nothing`), and the documented call
    # `normal(m; m=[0; 1], m_spin=[-1])`, checks the passing controls and two-keyword workaround, and
    # verifies the documented call in the installed `README.md` and `docs/src/index.md`.
    using NonlinearNormalForm, GTPSA, LinearAlgebra, Printf
    import NonlinearNormalForm as NNF, TPSAInterface as TI
    BLAS.set_num_threads(1)

    function build_maps(Q1, Q2, nu_s; k2=0.1, k_coup=0.05, cs=0.05, order=2)
        d = Descriptor(4, order)
        x, px, y, py = vars(d)
        px1 = px + k2 * x^2 + k_coup * y^2
        py1 = py + 2 * k_coup * x * y
        c1, s1 = cospi(2 * Q1), sinpi(2 * Q1)
        c2, s2 = cospi(2 * Q2), sinpi(2 * Q2)
        v = [c1 * x + s1 * px1, -s1 * x + c1 * px1,
             c2 * y + s2 * py1, -s2 * y + c2 * py1]
        q = Quaternion(cospi(nu_s) + 0 * x, 0 * x, sinpi(nu_s) + 0 * x, 0 * x) *
            exp(Quaternion(0 * x, cs * y, 0 * x, 0 * x))
        return DAMap(nv=4, v=copy.(v), q=q), DAMap(nv=4, v=copy.(v))
    end

    function run_expect_error(f)
        try
            r = f()
            return (false, nothing, "unexpected success: $(typeof(r))")
        catch e
            return (true, typeof(e), first(split(sprint(showerror, e), '\n')))
        end
    end

    max_v(a) = maximum(TI.norm_tps(a.v[i]) for i in 1:4)
    diff_v(a, b) = maximum(TI.norm_tps(a.v[i] - b.v[i]) for i in 1:4)
    symp_err(a) = maximum(TI.norm_tps(t) for t in checksymp(a))

    function main()
        println("NonlinearNormalForm ", pkgversion(NNF), ", GTPSA ", pkgversion(GTPSA),
                ", TPSAInterface ", pkgversion(TI), ", Julia ", VERSION)

        # Distinct-tune spin map and spinless twin
        m_spin, m_nospin = build_maps(0.213, 0.317, 0.19; order=3)
        # Equal-tune spin map (Q1 = Q2) where res=[1; -1] is the standard orbital resonance workaround
        m_eq_spin, m_eq_nospin = build_maps(0.213, 0.213, 0.19; order=2)

        # --- Controls ---
        a_default = normal(m_spin)
        a_nospin_res = normal(m_nospin; res=[1; -1])
        a_both_res = normal(m_spin; res=[1; -1], spin_res=[0])
        a_both_spin = normal(m_spin; res=[0; 1], spin_res=[-1])
        a_eq_both = normal(m_eq_spin; res=[1; -1], spin_res=[0])
        a_eq_nospin = normal(m_eq_nospin; res=[1; -1])

        ctrl_ok = (symp_err(a_default) < 1e-13 &&
                   diff_v(a_both_res, a_nospin_res) == 0.0 &&
                   symp_err(a_both_spin) < 1e-13 &&
                   symp_err(a_eq_both) < 1e-13 &&
                   diff_v(a_eq_both, a_eq_nospin) == 0.0)
        @printf("CONTROL normal(m_spin) (both omitted):                 max_v=%.4g symp_err=%.3e\n",
                max_v(a_default), symp_err(a_default))
        @printf("CONTROL normal(m_nospin; res=[1;-1]):                  max_v=%.4g\n", max_v(a_nospin_res))
        @printf("CONTROL normal(m_spin; res=[1;-1], spin_res=[0]):      max_v=%.4g diff_v_vs_nospin=%.3e\n",
                max_v(a_both_res), diff_v(a_both_res, a_nospin_res))
        @printf("CONTROL normal(m_spin; res=[0;1], spin_res=[-1]):      max_v=%.4g symp_err=%.3e\n",
                max_v(a_both_spin), symp_err(a_both_spin))
        @printf("CONTROL equal-tune spin map res=[1;-1], spin_res=[0]:  max_v=%.4g symp_err=%.3e diff_v_vs_nospin=%.3e\n",
                max_v(a_eq_both), symp_err(a_eq_both), diff_v(a_eq_both, a_eq_nospin))

        # --- Defect 1: res passed with default spin_res=nothing ---
        t1, e1, msg1 = run_expect_error(() -> normal(m_spin; res=[1; -1]))
        t2, e2, msg2 = run_expect_error(() -> normal(m_spin; res=[0; 1]))
        t3, e3, msg3 = run_expect_error(() -> normal(m_eq_spin; res=[1; -1]))
        d1_ok = (t1 && e1 === MethodError && occursin("length(::Nothing)", msg1) &&
                 t2 && e2 === MethodError && occursin("length(::Nothing)", msg2) &&
                 t3 && e3 === MethodError && occursin("length(::Nothing)", msg3))
        println("DEFECT  normal(m_spin; res=[1;-1])              => ", msg1)
        println("DEFECT  normal(m_spin; res=[0;1])               => ", msg2)
        println("DEFECT  normal(m_eq_spin; res=[1;-1])           => ", msg3)

        # --- Defect 2: mirror case spin_res passed with default res=nothing ---
        t4, e4, msg4 = run_expect_error(() -> normal(m_spin; spin_res=[-1]))
        d2_ok = t4 && e4 === MethodError && occursin("size(::Nothing, ::Int64)", msg4)
        println("DEFECT  normal(m_spin; spin_res=[-1])           => ", msg4)

        # --- Defect 3: documented nonexistent keywords m, m_spin ---
        t5, e5, msg5 = run_expect_error(() -> normal(m_spin; m=[0; 1], m_spin=[-1]))
        d3_ok = t5 && e5 === MethodError && occursin("m_spin", msg5)
        println("DEFECT  normal(m_spin; m=[0;1], m_spin=[-1])    => ", msg5)

        # Verify the documented lines in the loaded package's README.md and docs/src/index.md
        pkg_root = pkgdir(NNF)
        doc_ok = true
        for rel in ("README.md", joinpath("docs", "src", "index.md"))
            path = joinpath(pkg_root, rel)
            hits = [(i, strip(l)) for (i, l) in enumerate(readlines(path)) if occursin("m_spin", l)]
            doc_ok &= !isempty(hits)
            for (ln, txt) in hits
                println("DOC     ", rel, ":", ln, " => ", txt)
            end
        end

        println(ctrl_ok && d1_ok && d2_ok && d3_ok && doc_ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | NonlinearNormalForm 0.7.0 (`e21cf88831f2f627548d16229866d15698b0bbde`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | NonlinearNormalForm 0.7.0 (`e21cf88831f2f627548d16229866d15698b0bbde`) |

