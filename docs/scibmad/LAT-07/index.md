---
title: "LAT-07: GTPSA special functions of a DefExpr discard the evaluation Context"
hide:
  - toc
---

# LAT-07 — GTPSA special functions of a `DefExpr` discard the evaluation Context

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-22 on Beamlines release [v0.11.0](https://github.com/bmad-sim/Beamlines.jl/tree/v0.11.0) (`35fe016`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with Beamlines release [v0.15.2](https://github.com/bmad-sim/Beamlines.jl/tree/v0.15.2) (`0606c71`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/Beamlines.jl/pull/216]], fix |
| Source | [`Beamlines.jl/ext/BeamlinesGTPSAExt/BeamlinesGTPSAExt.jl:43-47`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/ext/BeamlinesGTPSAExt/BeamlinesGTPSAExt.jl#L43-L47)<br>[`Beamlines.jl/src/defexpr.jl:111-139`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/defexpr.jl#L111-L139)<br>[`Beamlines.jl/src/defexpr.jl:64-69`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/defexpr.jl#L64-L69)<br>[`Beamlines.jl/src/defexpr.jl:60`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/defexpr.jl#L60)<br>[`Beamlines.jl/src/context.jl:205-220`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/context.jl#L205-L220)<br>[`Beamlines.jl/src/context.jl:88-97`](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/context.jl#L88-L97) |

Applying `sincu` (sin x / x) to a deferred expression (`DefExpr`) discards the Context supplied at evaluation and looks up variables in the global `DEFAULT_CONTEXT` instead. With `d` reading `a`, evaluating `sincu(d)` in `Context(a=0.3)` raises "Variable a is not defined" when no global `a` exists. A global `a = 0.1` instead returns 0.9983 without warning, rather than sin(0.3)/0.3 = 0.9851, and a Beamline quadrupole's `Kn1` built from the expression takes that wrong value; the generic `sin` uses the supplied Context. The same dropped Context affects the other special-function `DefExpr` wrappers (`sinhcu`, `asincu`, `erf`, `erfc`, `erfcx` and `erfi`, plus the seven GTPSA-only wrappers removed in Beamlines 0.15).

Run `julia LAT-07.jl`.

??? example "Reproducer: LAT-07.jl"

    [Download LAT-07.jl](LAT-07.jl)

    ```julia
    # LAT-07: GTPSA special functions of a `DefExpr` discard the evaluation Context
    #
    # Applying `sincu` (sin x / x) to a deferred expression (`DefExpr`) discards the Context supplied at
    # evaluation and looks up variables in the global `DEFAULT_CONTEXT` instead. With `d` reading `a`,
    # evaluating `sincu(d)` in `Context(a=0.3)` raises "Variable a is not defined" when no global `a`
    # exists. A global `a = 0.1` instead returns 0.9983 without warning, rather than sin(0.3)/0.3 =
    # 0.9851, and a Beamline quadrupole's `Kn1` built from the expression takes that wrong value; the
    # generic `sin` uses the supplied Context. The same dropped Context affects the other
    # special-function `DefExpr` wrappers (`sinhcu`, `asincu`, `erf`, `erfc`, `erfcx` and `erfi`, plus
    # the seven GTPSA-only wrappers removed in Beamlines 0.15).
    #
    # The script evaluates `TPSAInterface.sincu`, `sinhcu`, `asincu`, and `SpecialFunctions` `erf`,
    # `erfc`, `erfcx`, `erfi` (re-exported by `GTPSA`) on `DefExpr(c -> c.a)` in `Context(a=0.3)`, first
    # with no global `a`, then after setting `a = 0.1` in `DEFAULT_CONTEXT`, and finally through a
    # quadrupole `Kn1` in a Beamline whose Context has `a = 0.3`. Each must equal `f(0.3)`; `sin` of the
    # same expression is printed as a control.
    using Beamlines, TPSAInterface, GTPSA, BeamTracking

    d = DefExpr(c -> c.a)
    # Loading GTPSA pulls in SpecialFunctions (activating BeamlinesSpecialFunctionsExt) and re-exports
    # SpecialFunctions.{erf, erfc, erfcx, erfi}. TPSAInterface owns {sincu, sinhcu, asincu} (BeamTracking
    # 0.11 dropped its internal GTPSA.sincu(::Float64) method in favor of TPSAInterface.sincu).
    funcs = (
        ("sincu", TPSAInterface.sincu),
        ("sinhcu", TPSAInterface.sinhcu),
        ("asincu", TPSAInterface.asincu),
        ("erf", GTPSA.erf),
        ("erfc", GTPSA.erfc),
        ("erfcx", GTPSA.erfcx),
        ("erfi", GTPSA.erfi),
    )
    exp_sincu = TPSAInterface.sincu(0.3)
    println("expected sincu(0.3) = ", exp_sincu,
            " (generic control: sin(d)(Context(a=0.3)) = ", sin(d)(Context(a=0.3)),
            ", sin(0.3) = ", sin(0.3), ")")

    tryeval(f) = try
        f()
    catch e
        "ERROR: " * first(split(sprint(showerror, e), '\n'))
    end

    # (a) no global a in DEFAULT_CONTEXT
    r1 = Dict(name => tryeval(() -> fn(d)(Context(a=0.3))) for (name, fn) in funcs)
    println("(a) no global a:   sincu(d)(Context(a=0.3)) = ", r1["sincu"])

    # (b) global a = 0.1 in DEFAULT_CONTEXT
    DEFAULT_CONTEXT.a = 0.1
    r2 = Dict(name => tryeval(() -> fn(d)(Context(a=0.3))) for (name, fn) in funcs)
    println("(b) global a=0.1:  sincu(d)(Context(a=0.3)) = ", r2["sincu"],
            "  (sincu(0.1) = ", TPSAInterface.sincu(0.1), ")")

    # (c) same through a lattice: quadrupole strength defined in the Beamline's Context
    r3 = Dict{String,Any}()
    for (name, fn) in funcs
        q = Quadrupole(L=0.5, Kn1=fn(DefExpr(c -> c.a)))
        bl = Beamline([q], species_ref=Species("electron"), E_ref=1e9, context=Context(a=0.3))
        r3[name] = tryeval(() -> bl.line[1].Kn1)
    end
    println("(c) Beamline context a=0.3, global a=0.1: Kn1(sincu) = ", r3["sincu"])

    bad = false
    for (name, fn) in funcs
        exp = fn(0.3)
        ok = (r1[name] isa Number && r1[name] == exp) && r2[name] == exp && r3[name] == exp
        println("  ", rpad(name, 7), " (a)=", r1[name], "  (b)=", r2[name], "  (c)=", r3[name], "  expected=", exp)
        global bad |= !ok
    end
    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | Beamlines 0.11.0 (`35fe0162c72d`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | Beamlines 0.11.0 (`35fe0162c72d`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | Beamlines 0.11.0 (`35fe0162c72d`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

