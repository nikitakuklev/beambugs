---
title: "OPT-19: Reading a monomial the descriptor does not hold terminates the process"
hide:
  - toc
---

# OPT-19 — Reading a monomial the descriptor does not hold terminates the process

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-30 on GTPSA release [v1.5.6](https://github.com/bmad-sim/GTPSA.jl/tree/v1.5.6) (`a5790a7`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with GTPSA commit [`9dc78c1`](https://github.com/bmad-sim/GTPSA.jl/commit/9dc78c1e2b1e) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/GTPSA.jl/pull/188]], fix |
| Source | [`src/getset.jl:87-100`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/getset.jl#L87-L100)<br>[`:130-142`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/getset.jl#L130-L142)<br>[`:55-66`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/getset.jl#L55-L66)<br>[`src/methods.jl:46`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L46)<br>[`SciBmad.jl/julia/src/adv.jl:62`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/adv.jl#L62) |

In GTPSA, reading the coefficient of a monomial that the descriptor does not hold ends the Julia process from the C library with `invalid monomial`, leaving no Julia exception or stack trace and skipping `catch`, `finally` and `atexit`. Out-of-range indexing is expected to throw a catchable exception, and GTPSA's `mad_desc_isvalidm` identifies invalid monomials. For t = (x + y)² under a degree-2 descriptor with per-variable caps of 1 (excluding every square), `t[[1,1,0]]` returns 2.000, while `t[[2,0,0]]` ends the session with exit status 1. Per-variable caps, such as those of default `twiss(chrom=2)`, make such accesses easy to issue; the monomial setter reaches the same C error path.

Run `julia OPT-19.jl`.

??? example "Reproducer: OPT-19.jl"

    [Download OPT-19.jl](OPT-19.jl)

    ```julia
    # OPT-19: Reading a monomial the descriptor does not hold terminates the process
    #
    # In GTPSA, reading the coefficient of a monomial that the descriptor does not hold ends the Julia
    # process from the C library with `invalid monomial`, leaving no Julia exception or stack trace and
    # skipping `catch`, `finally` and `atexit`. Out-of-range indexing is expected to throw a catchable
    # exception, and GTPSA's `mad_desc_isvalidm` identifies invalid monomials. For t = (x + y)² under a
    # degree-2 descriptor with per-variable caps of 1 (excluding every square), `t[[1,1,0]]` returns
    # 2.000, while `t[[2,0,0]]` ends the session with exit status 1. Per-variable caps, such as those of
    # default `twiss(chrom=2)`, make such accesses easy to issue; the monomial setter reaches the same C
    # error path.
    #
    # Setup: if the C library terminates the process on an invalid access, the run ends with a nonzero
    # exit status before printing the final verdict line.
    #
    # The script builds t = (x + y)² (real and complex) under `Descriptor(3, 2; no=[1, 1, 1])`, verifies
    # `mad_desc_isvalidm` / `TPSAInterface.isvalidm` and the valid control read `t[[1,1,0]] == 2.0`,
    # then exercises invalid monomial reads, invalid monomial writes, wrong-length monomials and
    # out-of-bounds flat indices inside `try`/`catch`. It checks that every invalid access throws a
    # catchable `GTPSA.GTPSAError`, leaves `t` unchanged and leaves GTPSA usable afterwards.
    using GTPSA, Printf
    import TPSAInterface as TI

    function main()
        println("ENV Julia=", VERSION, " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI))
        d = Descriptor(3, 2; no=[1, 1, 1])
        x = vars(d)
        t_real = (x[1] + x[2])^2
        t_cplx = complex(t_real)

        ok_c = GTPSA.mad_desc_isvalidm(d.desc, Cint(3), Cuchar[1, 1, 0])
        bad_c = GTPSA.mad_desc_isvalidm(d.desc, Cint(3), Cuchar[2, 0, 0])
        ok_ti = TI.isvalidm(d, [1, 1, 0])
        bad_ti = TI.isvalidm(d, [2, 0, 0])
        @assert ok_c && !bad_c && ok_ti && !bad_ti
        @assert t_real[[1, 1, 0]] == 2.0
        @assert t_cplx[[1, 1, 0]] == 2.0 + 0.0im
        println("CONTROL mad_desc_isvalidm([1,1,0])=", ok_c, " mad_desc_isvalidm([2,0,0])=", bad_c,
                " isvalidm([1,1,0])=", ok_ti, " isvalidm([2,0,0])=", bad_ti)
        println("CONTROL real t[[1,1,0]]=", t_real[[1, 1, 0]], " complex t[[1,1,0]]=", t_cplx[[1, 1, 0]],
                " expected=2.0 derivation=xy_coeff_of_(x+y)^2")
        flush(stdout)

        cases = [
            ("get_orders",  t -> t[[2, 0, 0]]),
            ("get_tuple",   t -> t[(2, 0, 0)]),
            ("get_pair",    t -> t[1 => 2]),
            ("get_ti",      t -> TI.getm(t, [2, 0, 0])),
            ("get_total",   t -> t[[1, 1, 1]]),
            ("set_orders",  t -> (t[[2, 0, 0]] = 1.0)),
            ("set_pair",    t -> (t[1 => 2] = 1.0)),
            ("set_ti",      t -> TI.setm!(t, 1.0, [2, 0, 0])),
            ("get_toolong", t -> t[[1, 0, 0, 1]]),
            ("set_toolong", t -> (t[[1, 0, 0, 1]] = 1.0)),
            ("get_oob",     t -> t[10^4]),
            ("set_oob",     t -> (t[10^4] = 1.0)),
            ("get_neg",     t -> t[-1]),
        ]

        reproduced = false
        caught_count = 0
        for (kind, t0) in (("real", t_real), ("complex", t_cplx))
            for (name, fn) in cases
                t = copy(t0)
                before = GTPSA.normTPS(t)
                outcome = try
                    v = fn(t)
                    reproduced = true
                    "RETURNED " * string(v)
                catch e
                    if e isa GTPSA.GTPSAError
                        caught_count += 1
                    else
                        reproduced = true
                    end
                    "THREW " * sprint(showerror, e)
                end
                after = GTPSA.normTPS(t)
                ctrl = t[[1, 1, 0]]
                trig_err = GTPSA.normTPS(sin(t)^2 + cos(t)^2 - 1)
                @assert after == before && ctrl == (kind == "real" ? 2.0 : 2.0 + 0.0im) && trig_err < 1e-14
                println("CASE kind=", kind, " access=", name, " ", outcome,
                        " norm_unchanged=", after == before, " trig_err=", trig_err)
            end
        end

        total = 2 * length(cases)
        println("SUMMARY caught_GTPSAError=", caught_count, "/", total,
                " expected=", total, "/", total, " derivation=catchable_C_error_handler")
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | GTPSA 1.5.6 (`a5790a7deaa6`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | GTPSA 1.5.6 (`a5790a7deaa6`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-30</span> | GTPSA 1.5.6 (`a5790a7deaa6`), source (SciBmad 5f0fb83ac889, NonlinearNormalForm 7e4053985736, GTPSA a5790a7deaa6, BeamTracking d8e45fdc25db, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, one thread |

