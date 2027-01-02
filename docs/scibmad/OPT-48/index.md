---
title: "OPT-48: GTPSA in-place TPSAInterface methods reject complex outputs for real TPS inputs"
hide:
  - toc
---

# OPT-48 — GTPSA in-place TPSAInterface methods reject complex outputs for real TPS inputs

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on GTPSA commit [`9dc78c1`](https://github.com/bmad-sim/GTPSA.jl/commit/9dc78c1e2b1e), committed 2026-12-28 |
| Source | [`src/tpsainterface.jl:49-78`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/tpsainterface.jl#L49-L78)<br>[`src/tpsainterface.jl:160-161`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/tpsainterface.jl#L160-L161)<br>[`src/inplace_operators.jl:23-81`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/inplace_operators.jl#L23-L81)<br>[`src/methods.jl:369-373`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L369-L373)<br>[`src/low_level/ctpsa.jl:3046-3049`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low_level/ctpsa.jl#L3046-L3049)<br>[`src/methods.jl:496-500`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L496-L500)<br>[`src/low_level/rtpsa.jl:2168-2170`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low_level/rtpsa.jl#L2168-L2170)<br>[`src/methods.jl:142-147`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L142-L147)<br>[`src/low_level/rtpsa.jl:2004`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low_level/rtpsa.jl#L2004)<br>[`src/methods.jl:184-187`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L184-L187)<br>[`src/methods.jl:260-263`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L260-L263)<br>[`src/methods.jl:281-283`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L281-L283)<br>[`src/low.jl:68-69`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low.jl#L68-L69)<br>[`src/low.jl:84-85`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low.jl#L84-L85)<br>[`src/tpsainterface.jl:58-59`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/tpsainterface.jl#L58-L59)<br>[`src/inplace_operators.jl:145-150`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/inplace_operators.jl#L145-L150)<br>[`TPSAInterface.jl/src/TPSAInterface.jl:24-26`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/TPSAInterface.jl#L24-L26)<br>[`TPSAInterface.jl/docs/src/implementing.md:78-94`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/docs/src/implementing.md#L78-L94)<br>[`docs/src/implementing.md:9-10`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/docs/src/implementing.md#L9-L10) |

`TPSAInterface` specifies that the output (first argument) of every in-place function may have a different number type whenever the result can be converted to it, giving a complex output for real inputs as its explicit example (`src/TPSAInterface.jl:24-26`, `docs/src/implementing.md:78-81`). In `GTPSA` v2.0.0, the reference implementation of `TPSAInterface`, all 13 in-place operations and map methods in Section 4 of `implementing.md` fail when given a `ComplexTPS64` destination and `TPS64` inputs: the 5 TPS–TPS arithmetic methods (`add!`, `sub!`, `mul!`, `div!`, `pow!`) throw method-ambiguity `MethodError`s, 2 map methods (`compose!`, `inv!`) throw `ErrorException`s, and 6 methods (`pminv!`, `fgrad!`, `liebra!`, `deriv!`, `getord!`, `cutord!`) throw no-method `MethodError`s. By contrast, `copy_tps!`, `slice!`, `par!`, `muldiff!`, `divdiff!`, `cutdiff!`, `gradient!`, `jacobian!`, and scalar-operand arithmetic (`add!(c, r, 1.0)`, `sub!(c, r, 1.0)`, `mul!(c, r, 2.0)`, `div!(c, r, 2.0)`, `pow!(c, r, 2)`) succeed.

Run `julia OPT-48.jl`.

??? example "Reproducer: OPT-48.jl"

    [Download OPT-48.jl](OPT-48.jl)

    ```julia
    # OPT-48: GTPSA in-place TPSAInterface methods reject complex outputs for real TPS inputs
    #
    # `TPSAInterface` specifies that the output (first argument) of every in-place function may have a
    # different number type whenever the result can be converted to it, giving a complex output for
    # real inputs as its explicit example (`src/TPSAInterface.jl:24-26`,
    # `docs/src/implementing.md:78-81`). In `GTPSA` v2.0.0, the reference implementation of
    # `TPSAInterface`, all 13 in-place operations and map methods in Section 4 of `implementing.md`
    # fail when given a `ComplexTPS64` destination and `TPS64` inputs: the 5 TPS–TPS arithmetic methods
    # (`add!`, `sub!`, `mul!`, `div!`, `pow!`) throw method-ambiguity `MethodError`s, 2 map methods
    # (`compose!`, `inv!`) throw `ErrorException`s, and 6 methods (`pminv!`, `fgrad!`, `liebra!`,
    # `deriv!`, `getord!`, `cutord!`) throw no-method `MethodError`s. By contrast, `copy_tps!`,
    # `slice!`, `par!`, `muldiff!`, `divdiff!`, `cutdiff!`, `gradient!`, `jacobian!`, and
    # scalar-operand arithmetic (`add!(c, r, 1.0)`, `sub!(c, r, 1.0)`, `mul!(c, r, 2.0)`,
    # `div!(c, r, 2.0)`, `pow!(c, r, 2)`) succeed.
    #
    # Imports `GTPSA` and `TPSAInterface` directly. Probes all 13 Section 4 in-place methods (and
    # GTPSA's `real!`/`imag!` overrides) with `ComplexTPS64` destinations and `TPS64` inputs, compares
    # against exact `ComplexTPS64` promotion controls (`complex.(inputs)`), and verifies the passing
    # mixed-type methods (`copy_tps!`, `slice!`, `par!`, `muldiff!`, `divdiff!`, `cutdiff!`,
    # `gradient!`, `jacobian!`, and scalar-operand arithmetic).
    using GTPSA, Printf
    import TPSAInterface as TI

    function run_expect_error(f)
        try
            r = f()
            return (false, nothing, "unexpected success: $(typeof(r))")
        catch e
            return (true, typeof(e), first(split(sprint(showerror, e), '\n')))
        end
    end

    function main()
        println("GTPSA ", pkgversion(GTPSA), ", TPSAInterface ", pkgversion(TI), ", Julia ", VERSION)

        d = Descriptor(2, 3)
        x, p = vars(d)
        r1 = 2.0 + x + 0.5 * p^2
        r2 = 1.5 - 0.3 * x + p + 0.2 * x * p
        rmap = [x + 0.2 * p + 0.1 * x^2, p - 0.1 * x + 0.05 * p^2]
        rmap2 = [0.5 * x + p, -x + 0.5 * p + 0.2 * x * p]

        c = ComplexTPS64(d)
        cmap = ComplexTPS64.(zero.(rmap))

        # --- 5 TPS-TPS arithmetic methods: ambiguity MethodError ---
        ambig_cases = (
            ("TI.add!(c, r1, r2)", () -> TI.add!(c, r1, r2)),
            ("TI.sub!(c, r1, r2)", () -> TI.sub!(c, r1, r2)),
            ("TI.mul!(c, r1, r2)", () -> TI.mul!(c, r1, r2)),
            ("TI.div!(c, r1, r2)", () -> TI.div!(c, r1, r2)),
            ("TI.pow!(c, r1, r2)", () -> TI.pow!(c, r1, r2)),
        )
        ambig_ok = true
        for (label, fn) in ambig_cases
            threw, etype, msg = run_expect_error(fn)
            ok = threw && etype === MethodError && occursin("is ambiguous", msg)
            ambig_ok &= ok
            println("DEFECT  ", rpad(label, 24), " => ", msg)
        end

        # --- 2 map methods: ErrorException ---
        err_cases = (
            ("TI.compose!(cm, rm2, rm)", () -> TI.compose!(cmap, rmap2, rmap), "ma must have eltype <: ComplexTPS"),
            ("TI.inv!(cm, rm)",          () -> TI.inv!(cmap, rmap),            "mc must have eltype <: RealTPS"),
        )
        errex_ok = true
        for (label, fn, needle) in err_cases
            threw, etype, msg = run_expect_error(fn)
            ok = threw && etype === ErrorException && occursin(needle, msg)
            errex_ok &= ok
            println("DEFECT  ", rpad(label, 24), " => ErrorException: ", msg)
        end

        # --- 6 methods: no-method MethodError ---
        nometh_cases = (
            ("TI.pminv!(cm, rm, 1:2)", () -> TI.pminv!(cmap, rmap, 1:2)),
            ("TI.fgrad!(c, rm, r1)",   () -> TI.fgrad!(c, rmap, r1)),
            ("TI.liebra!(cm, rm, rm2)",() -> TI.liebra!(cmap, rmap, rmap2)),
            ("TI.deriv!(c, r1, 1)",    () -> TI.deriv!(c, r1, 1)),
            ("TI.getord!(c, r1, 2)",   () -> TI.getord!(c, r1, 2)),
            ("TI.cutord!(c, r1, 2)",   () -> TI.cutord!(c, r1, 2)),
        )
        nometh_ok = true
        for (label, fn) in nometh_cases
            threw, etype, msg = run_expect_error(fn)
            ok = threw && etype === MethodError && occursin("no method matching", msg)
            nometh_ok &= ok
            println("DEFECT  ", rpad(label, 24), " => ", msg)
        end

        # --- Additional Section 5 override check: real!/imag! into ComplexTPS64 ---
        extra_ok = true
        for (label, fn) in (
            ("TI.real!(c, r1)", () -> TI.real!(c, r1)),
            ("TI.imag!(c, r1)", () -> TI.imag!(c, r1)),
        )
            threw, etype, msg = run_expect_error(fn)
            ok = threw && etype === MethodError && occursin("no method matching", msg)
            extra_ok &= ok
            println("EXTRA   ", rpad(label, 24), " => ", msg)
        end

        # --- Controls: promoted ComplexTPS64 inputs work for all 13 methods ---
        cr1, cr2 = complex(r1), complex(r2)
        crmap, crmap2 = complex.(rmap), complex.(rmap2)
        TI.add!(c, cr1, cr2);          ctrl_add = TI.norm_tps(c - complex(r1 + r2)) == 0.0
        TI.sub!(c, cr1, cr2);          ctrl_sub = TI.norm_tps(c - complex(r1 - r2)) == 0.0
        TI.mul!(c, cr1, cr2);          ctrl_mul = TI.norm_tps(c - complex(r1 * r2)) == 0.0
        TI.div!(c, cr1, cr2);          ctrl_div = TI.norm_tps(c - complex(r1 / r2)) < 1e-14
        TI.pow!(c, cr1, cr2);          ctrl_pow = TI.norm_tps(c - complex(r1 ^ r2)) < 1e-14
        TI.compose!(cmap, crmap2, crmap)
        ctrl_comp = maximum(TI.norm_tps.(cmap .- complex.(compose(rmap2, rmap)))) < 1e-14
        TI.inv!(cmap, crmap)
        ctrl_inv = maximum(TI.norm_tps.(cmap .- complex.(inv(rmap)))) < 1e-14
        TI.pminv!(cmap, crmap, 1:2)
        ctrl_pminv = maximum(TI.norm_tps.(cmap .- complex.(inv(rmap)))) < 1e-14
        TI.fgrad!(c, crmap, cr1);      ctrl_fgrad = TI.norm_tps(c - complex(fgrad(rmap, r1))) < 1e-14
        TI.liebra!(cmap, crmap, crmap2)
        lie_ora = [complex(fgrad(rmap, rmap2[i]) - fgrad(rmap2, rmap[i])) for i in 1:2]
        ctrl_lie = maximum(TI.norm_tps.(cmap .- lie_ora)) < 1e-14
        TI.deriv!(c, cr1, 1);          ctrl_deriv = TI.norm_tps(c - complex(deriv(r1, 1))) == 0.0
        TI.getord!(c, cr1, 2);         ctrl_getord = TI.norm_tps(c - complex(getord(r1, 2))) == 0.0
        TI.cutord!(c, cr1, 2);         ctrl_cutord = TI.norm_tps(c - complex(cutord(r1, 2))) == 0.0
        promoted_ok = (ctrl_add && ctrl_sub && ctrl_mul && ctrl_div && ctrl_pow &&
                       ctrl_comp && ctrl_inv && ctrl_pminv && ctrl_fgrad && ctrl_lie &&
                       ctrl_deriv && ctrl_getord && ctrl_cutord)
        println("CONTROL all 13 methods with ComplexTPS64 inputs match oracle: ", promoted_ok)

        # --- Controls: mixed-type methods that already succeed ---
        TI.copy_tps!(c, r1);           ok_copy = TI.norm_tps(c - cr1) == 0.0
        TI.slice!(c, r1, 1 => 1);      ok_slice = TI.norm_tps(c - complex(x)) == 0.0
        TI.par!(c, r1, 1 => 1);        ok_par = c[0] == 1.0 + 0.0im && TI.norm_tps(c) == 1.0
        TI.muldiff!(c, r1, 1);         ok_muldiff = TI.norm_tps(c - complex(r1 * x)) == 0.0
        TI.divdiff!(c, r1, 2);         ok_divdiff = TI.norm_tps(c - complex(0.5 * p)) == 0.0
        TI.cutdiff!(c, r1, 1);         ok_cutdiff = TI.norm_tps(c - cr1) == 0.0
        cg = zeros(ComplexF64, 2);     TI.gradient!(cg, r1); ok_grad = cg == ComplexF64[1.0, 0.0]
        cJ = zeros(ComplexF64, 2, 2);  TI.jacobian!(cJ, rmap); ok_jac = cJ == ComplexF64[1.0 0.2; -0.1 1.0]
        TI.add!(c, r1, 1.0);           ok_adds = TI.norm_tps(c - complex(r1 + 1.0)) == 0.0
        TI.sub!(c, r1, 1.0);           ok_subs = TI.norm_tps(c - complex(r1 - 1.0)) == 0.0
        TI.mul!(c, r1, 2.0);           ok_muls = TI.norm_tps(c - complex(2.0 * r1)) == 0.0
        TI.div!(c, r1, 2.0);           ok_divs = TI.norm_tps(c - complex(r1 / 2.0)) == 0.0
        TI.pow!(c, r1, 2);             ok_pows = TI.norm_tps(c - complex(r1^2)) == 0.0
        TI.add!(c, cr2, r1);           ok_mixed = TI.norm_tps(c - complex(r2 + r1)) == 0.0
        working_ok = (ok_copy && ok_slice && ok_par && ok_muldiff && ok_divdiff && ok_cutdiff &&
                      ok_grad && ok_jac && ok_adds && ok_subs && ok_muls && ok_divs && ok_pows && ok_mixed)
        println("CONTROL working mixed-type methods (copy_tps!/slice!/par!/muldiff!/divdiff!/cutdiff!/gradient!/jacobian!/scalar ops): ", working_ok)

        all_ok = ambig_ok && errex_ok && nometh_ok && extra_ok && promoted_ok && working_ok
        println(all_ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | GTPSA 2.0.0 (`9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | GTPSA 2.0.0 (`9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34`) |

