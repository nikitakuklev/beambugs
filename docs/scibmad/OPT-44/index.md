---
title: "OPT-44: @FastTPSA fails when combining ForwardDiff.Dual with TPS64"
hide:
  - toc
---

# OPT-44 — `@FastTPSA` fails when combining `ForwardDiff.Dual` with `TPS64`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on GTPSA commit [`9dc78c1`](https://github.com/bmad-sim/GTPSA.jl/commit/9dc78c1e2b1e), committed 2026-12-28 |
| Source | [`ext/GTPSAForwardDiffExt.jl:1-28`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/ext/GTPSAForwardDiffExt.jl#L1-L28)<br>[`src/tpsainterface.jl:117-130`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/tpsainterface.jl#L117-L130)<br>[`:152-158`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/tpsainterface.jl#L152-L158)<br>[`src/fastgtpsa/operators.jl:38-45`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/fastgtpsa/operators.jl#L38-L45)<br>[`src/fastgtpsa/temptps.jl:55-71`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/fastgtpsa/temptps.jl#L55-L71)<br>[`src/fastgtpsa/operators.jl:29-37`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/fastgtpsa/operators.jl#L29-L37)<br>[`src/fastgtpsa/temptps.jl:125`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/fastgtpsa/temptps.jl#L125)<br>[`src/inplace_operators.jl:29`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/inplace_operators.jl#L29)<br>[`:75`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/inplace_operators.jl#L75)<br>[`src/fastgtpsa/operators.jl:173-185`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/fastgtpsa/operators.jl#L173-L185)<br>[`docs/src/man/m_all.md:16`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/docs/src/man/m_all.md#L16)<br>[`docs/src/upgrade.md:87`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/docs/src/upgrade.md#L87)<br>[`TPSAInterface.jl/src/fast.jl:275-276`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/fast.jl#L275-L276) |

GTPSA v2.0.0 adds a `ForwardDiff` extension (`ext/GTPSAForwardDiffExt.jl`) so that a `ForwardDiff.Dual` combines with a `TPS64` as a `Dual` with `TPS64` value and partials, but evaluating the same expressions inside `@FastTPSA` (or its alias `@FastGTPSA`) throws `TypeError` or `MethodError`. Because GTPSA's `TPSAInterface.fast` methods accept an untyped second operand and construct a `TempTPS` from `promote_type`, direct `TPS64`–`Dual` operations (`D * x`, `x * D`, `D + x`, `x - D`, `x / D`, `t ^ D`) throw `TypeError: in TempTPS, in T, expected T<:Union{Float64, ComplexF64}`, while expressions combining a `TempTPS` intermediate or two-argument `atan` with a `Dual` (`sin(x) * D + x`, `(2 + x)^D`, `atan(x, D)`) throw `MethodError: no method matching Float64(::Dual{...})`. This prevents `ForwardDiff.derivative` from differentiating through `@FastTPSA` kernels that mix `Dual` parameters with `TPS64` coordinates, whereas identical plain expressions succeed and match an independent TPSA-parameter derivative to machine precision (`≤ 5.829e-16`), and `@FastTPSA` on non-`Dual` scalars (`big(2.0) * x`) or `Dual`-only expressions without TPS leaves succeeds.

Run `julia OPT-44.jl`.

??? example "Reproducer: OPT-44.jl"

    [Download OPT-44.jl](OPT-44.jl)

    ```julia
    # OPT-44: `@FastTPSA` fails when combining `ForwardDiff.Dual` with `TPS64`
    #
    # GTPSA v2.0.0 adds a `ForwardDiff` extension (`ext/GTPSAForwardDiffExt.jl`) so that a
    # `ForwardDiff.Dual` combines with a `TPS64` as a `Dual` with `TPS64` value and partials, but
    # evaluating the same expressions inside `@FastTPSA` (or its alias `@FastGTPSA`) throws `TypeError`
    # or `MethodError`. Because GTPSA's `TPSAInterface.fast` methods accept an untyped second operand
    # and construct a `TempTPS` from `promote_type`, direct `TPS64`–`Dual` operations (`D * x`,
    # `x * D`, `D + x`, `x - D`, `x / D`, `t ^ D`) throw `TypeError: in TempTPS, in T, expected
    # T<:Union{Float64, ComplexF64}`, while expressions combining a `TempTPS` intermediate or
    # two-argument `atan` with a `Dual` (`sin(x) * D + x`, `(2 + x)^D`, `atan(x, D)`) throw
    # `MethodError: no method matching Float64(::Dual{...})`. This prevents `ForwardDiff.derivative`
    # from differentiating through `@FastTPSA` kernels that mix `Dual` parameters with `TPS64`
    # coordinates, whereas identical plain expressions succeed and match an independent TPSA-parameter
    # derivative to machine precision (`≤ 5.829e-16`), and `@FastTPSA` on non-`Dual` scalars
    # (`big(2.0) * x`) or `Dual`-only expressions without TPS leaves succeeds.
    #
    # Imports `GTPSA`, `TPSAInterface`, and `ForwardDiff` directly. Verifies plain `Dual`–`TPS64`
    # operations and `ForwardDiff.derivative` calls against an independent TPSA-parameter oracle,
    # demonstrates `TypeError` on direct `TPS64`–`Dual` macro operations and `MethodError` on
    # `TempTPS`–`Dual` and `atan` macro operations (including `@FastGTPSA` and
    # `ForwardDiff.derivative`), and checks passing controls (`@FastTPSA big(2.0) * x`, `Dual`-only
    # `@FastTPSA`, and `GTPSA.checktemps` cleanup after caught exceptions).
    using GTPSA, ForwardDiff, Printf
    import TPSAInterface as TI

    function check_oracle(d, dual_tps, tps_param)
        val_dual = ForwardDiff.value(dual_tps)
        der_dual = ForwardDiff.partials(dual_tps, 1)
        val_ora = TPS64(par(tps_param, prms=1=>0), d)
        der_ora = TPS64(par(tps_param, prms=1=>1), d)
        return normTPS(val_dual - val_ora), normTPS(der_dual - der_ora)
    end

    function run_expect_error(f)
        try
            r = f()
            return (false, nothing, "unexpected success: $(typeof(r))")
        catch e
            return (true, typeof(e), first(split(sprint(showerror, e), '\n')))
        end
    end

    function main()
        println("GTPSA ", pkgversion(GTPSA), ", TPSAInterface ", pkgversion(TI),
                ", ForwardDiff ", pkgversion(ForwardDiff), ", Julia ", VERSION)

        # Independent TPSA-parameter oracle (created first so `d` below is the current descriptor).
        dp = Descriptor(2, 4; np=1, po=1, ko=1, to=5)
        xp, _ = vars(dp)
        kp = 2.0 + prms(dp)[1]

        d = Descriptor(2, 4)
        x, _ = vars(d)
        t = 2.0 + x
        D = ForwardDiff.Dual(2.0, 1.0)

        # --- Plain expressions vs independent TPSA-parameter oracle ---
        plain_cases = (
            ("D * x",          D * x,          kp * xp),
            ("x * D",          x * D,          xp * kp),
            ("D + x",          D + x,          kp + xp),
            ("x - D",          x - D,          xp - kp),
            ("x / D",          x / D,          xp / kp),
            ("t ^ D",          t ^ D,          (2.0 + xp) ^ kp),
            ("sin(x)*D + x",   sin(x) * D + x, sin(xp) * kp + xp),
            ("atan(x, D)",     atan(x, D),     atan(xp, kp)),
        )
        max_val_err = 0.0
        max_der_err = 0.0
        for (_, dual_tps, tps_param) in plain_cases
            ev, ed = check_oracle(d, dual_tps, tps_param)
            max_val_err = max(max_val_err, ev)
            max_der_err = max(max_der_err, ed)
        end
        oracle_ok = max_val_err < 1e-14 && max_der_err < 1e-14
        @printf("CONTROL plain Dual-TPS64 (8 exprs vs TPSA-param oracle): max_val_err=%.3e max_der_err=%.3e\n",
                max_val_err, max_der_err)

        # --- Direct TPS64-Dual operations inside @FastTPSA / @FastGTPSA -> TypeError ---
        typeerr_cases = (
            ("@FastTPSA D * x",     () -> TI.@FastTPSA D * x),
            ("@FastTPSA x * D",     () -> TI.@FastTPSA x * D),
            ("@FastTPSA D + x",     () -> TI.@FastTPSA D + x),
            ("@FastTPSA x - D",     () -> TI.@FastTPSA x - D),
            ("@FastTPSA x / D",     () -> TI.@FastTPSA x / D),
            ("@FastTPSA t ^ D",     () -> TI.@FastTPSA t ^ D),
            ("@FastGTPSA D * x",    () -> @FastGTPSA D * x),
        )
        direct_all_typeerr = true
        for (label, fn) in typeerr_cases
            threw, etype, msg = run_expect_error(fn)
            ok = threw && etype === TypeError && occursin("TempTPS", msg) && occursin("Dual", msg)
            direct_all_typeerr &= ok
            println("DEFECT  ", rpad(label, 24), " => ", msg)
        end

        # --- TempTPS intermediate or atan with Dual inside @FastTPSA -> MethodError Float64(::Dual) ---
        metherr_cases = (
            ("@FastTPSA sin(x)*D + x", () -> TI.@FastTPSA sin(x) * D + x),
            ("@FastTPSA (2.0 + x)^D",  () -> TI.@FastTPSA (2.0 + x)^D),
            ("@FastTPSA atan(x, D)",   () -> TI.@FastTPSA atan(x, D)),
        )
        nested_all_metherr = true
        for (label, fn) in metherr_cases
            threw, etype, msg = run_expect_error(fn)
            ok = threw && etype === MethodError && occursin("Float64", msg) && occursin("Dual", msg)
            nested_all_metherr &= ok
            println("DEFECT  ", rpad(label, 24), " => ", msg)
        end

        # --- ForwardDiff.derivative on functions returning TPS64 ---
        fd_plain_1 = ForwardDiff.derivative(a -> a * x + 1.0, 2.0)
        fd_plain_2 = ForwardDiff.derivative(a -> sin(x) * a + x, 2.0)
        fd_plain_ok = normTPS(fd_plain_1 - x) == 0.0 && normTPS(fd_plain_2 - sin(x)) == 0.0
        @printf("CONTROL ForwardDiff.derivative plain (a*x+1, sin(x)*a+x): err1=%.3e err2=%.3e\n",
                normTPS(fd_plain_1 - x), normTPS(fd_plain_2 - sin(x)))

        threw_fd1, etype_fd1, msg_fd1 = run_expect_error(() -> ForwardDiff.derivative(a -> TI.@FastTPSA(a * x + 1.0), 2.0))
        threw_fd2, etype_fd2, msg_fd2 = run_expect_error(() -> ForwardDiff.derivative(a -> TI.@FastTPSA(sin(x) * a + x), 2.0))
        fd_defect = (threw_fd1 && etype_fd1 === TypeError && occursin("TempTPS", msg_fd1) &&
                     threw_fd2 && etype_fd2 === MethodError && occursin("Float64", msg_fd2))
        println("DEFECT  ForwardDiff.derivative @FastTPSA(a*x + 1.0)    => ", msg_fd1)
        println("DEFECT  ForwardDiff.derivative @FastTPSA(sin(x)*a + x) => ", msg_fd2)

        # --- Controls where @FastTPSA works ---
        ctrl_big = TI.@FastTPSA big(2.0) * x
        ctrl_big_ok = ctrl_big isa TPS64 && normTPS(ctrl_big - 2.0 * x) == 0.0
        ctrl_notps = ForwardDiff.derivative(a -> TI.@FastTPSA(a * 0.5 + sin(0.5)), 2.0)
        ctrl_notps_ok = abs(ctrl_notps - 0.5) < 1e-15
        temps_clean = GTPSA.checktemps(d)
        @printf("CONTROL @FastTPSA big(2.0)*x: type=%s err=%.3e\n", typeof(ctrl_big), normTPS(ctrl_big - 2.0 * x))
        @printf("CONTROL ForwardDiff.derivative @FastTPSA (no TPS leaf): observed=%.4f expected=0.5000\n", ctrl_notps)
        println("CONTROL GTPSA.checktemps(d) after caught exceptions: ", temps_clean)

        all_ok = oracle_ok && fd_plain_ok && ctrl_big_ok && ctrl_notps_ok && temps_clean &&
                 direct_all_typeerr && nested_all_metherr && fd_defect
        println(all_ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | GTPSA 2.0.0 (`9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | GTPSA 2.0.0 (`9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34`) |

