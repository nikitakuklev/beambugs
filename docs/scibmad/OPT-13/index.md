---
title: "OPT-13: Out-of-place F * m, a * m, lb, mixed-type exp(F, m) and VectorField(F; init) are unusable"
hide:
  - toc
---

# OPT-13 — Out-of-place `F * m`, `a * m`, `lb`, mixed-type `exp(F, m)` and `VectorField(F; init)` are unusable

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-10-22 on NonlinearNormalForm release [v0.5.3](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.5.3) (`7e40539`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with NonlinearNormalForm release [v0.7.0](https://github.com/bmad-sim/NonlinearNormalForm.jl/tree/v0.7.0) (`e21cf88`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/91]], fix<br>[[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/93]], fix<br>[[gh:https://github.com/bmad-sim/NonlinearNormalForm.jl/pull/96]], fix |
| Source | [`src/vectorfield.jl:477`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L477)<br>[`src/map.jl:759`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/map.jl#L759)<br>[`map.jl:759`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/map.jl#L759)<br>[`src/operators.jl:255`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/operators.jl#L255)<br>[`src/vectorfield.jl:469-473`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L469-L473)<br>[`src/vectorfield.jl:486-503`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L486-L503)<br>[`:489-491`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L489-L491)<br>[`:500`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L500)<br>[`src/vectorfield.jl:129-135`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L129-L135)<br>[`:130-131`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L130-L131)<br>[`vectorfield.jl:12-14`](https://github.com/bmad-sim/NonlinearNormalForm.jl/blob/c9eeff4fffe2b7b01d906e1ddf349930d2f7c09c/src/vectorfield.jl#L12-L14) |

Several out-of-place (allocating) operations on NonlinearNormalForm maps and vector fields throw instead of computing. `F * m` (a vector field acting on a `DAMap`) and `2.0 * m` are ambiguous method calls, the Lie bracket `lb(F, H)` references an undefined `G`, `exp(F, m)` with a real field and a complex map reads an undefined `m1prom`, and the copy constructor `VectorField(F)` reads an undefined `V0`. On the same inputs, the in-place kernels `mul!` and `lb!` give the analytic results, `exp` with both arguments complex runs, and `Test.detect_ambiguities` lists exactly the two `*` ambiguities. Every failure is a loud error; no wrong value is returned.

Run `julia OPT-13.jl`.

??? example "Reproducer: OPT-13.jl"

    [Download OPT-13.jl](OPT-13.jl)

    ```julia
    # OPT-13: Out-of-place `F * m`, `a * m`, `lb`, mixed-type `exp(F, m)` and `VectorField(F; init)` are
    # unusable
    #
    # Several out-of-place (allocating) operations on NonlinearNormalForm maps and vector fields throw
    # instead of computing. `F * m` (a vector field acting on a `DAMap`) and `2.0 * m` are ambiguous
    # method calls, the Lie bracket `lb(F, H)` references an undefined `G`, `exp(F, m)` with a real
    # field and a complex map reads an undefined `m1prom`, and the copy constructor `VectorField(F)`
    # reads an undefined `V0`. On the same inputs, the in-place kernels `mul!` and `lb!` give the
    # analytic results, `exp` with both arguments complex runs, and `Test.detect_ambiguities` lists
    # exactly the two `*` ambiguities. Every failure is a loud error; no wrong value is returned.
    #
    # The script imports `NonlinearNormalForm`, `GTPSA`, `TPSAInterface` and `Test` directly on
    # `Descriptor(2, 3)`. It exercises all five out-of-place operations (including spin and mixed
    # real/complex promotion, plus `VectorField(F; tpsa=...)` and `VectorField(F; init=...)`), compares
    # each returned value against its analytic, in-place or promoted reference, checks
    # `Test.detect_ambiguities(NonlinearNormalForm)`, and verifies map composition via `∘`.
    using NonlinearNormalForm, GTPSA, Test
    import NonlinearNormalForm as NNF, TPSAInterface as TI

    function main()
        println("ENV Julia=", VERSION, " NonlinearNormalForm=", pkgversion(NNF),
                " GTPSA=", pkgversion(GTPSA), " TPSAInterface=", pkgversion(TI))
        d = Descriptor(2, 3); x, p = vars(d); z = zero(x); o = one(x)
        F = VectorField(v = [p, -x]); H = VectorField(v = [x^2, z])
        m0 = DAMap(v = [x, p], nv = 2)

        Fs = VectorField(v = [0.2p, -0.2x], q = [z, 0.1 + 0.2x, 0.2p, z])
        Hs = VectorField(v = [0.2x^2, z], q = [z, z, 0.2p, 0.1 + 0.2x])
        ms = DAMap(v = [x + 0.1p^2, p], q = [o, 0.1x, z, z], nv = 2)

        err_or_val(f) = try
            (true, f())
        catch err
            (false, first(split(sprint(showerror, err), '\n')))
        end

        reproduced = false
        function check(label, f, derivation)
            ok, res = err_or_val(f)
            if !ok || !(res isa Real) || res > 1e-12
                reproduced = true
            end
            println(rpad(label, 52), ok ? "err = $(res)" : "ERROR: $(res)",
                    "  expected = 0  derivation=", derivation)
        end

        # (a) F * m (orbital-only against analytic F·∇id = (p, -x), plus spin and mixed real/complex)
        check("(a) F * m0 vs analytic (p, -x)",
              () -> (r = F * m0; GTPSA.normTPS(r.v[1] - p) + GTPSA.normTPS(r.v[2] + x)),
              "F.grad(id)")
        check("(a) Fs * ms vs in-place mul!",
              () -> (r = zero(ms); NNF.mul!(r, Fs, ms); norm(Fs * ms - r)),
              "in_place_mul!")
        check("(a) Fs * complex(ms) vs complex(Fs * ms)",
              () -> norm(Fs * complex(ms) - complex(Fs * ms)),
              "real_complex_promotion")
        check("(a) complex(Fs) * ms vs complex(Fs * ms)",
              () -> norm(complex(typeof(Fs))(Fs) * ms - complex(Fs * ms)),
              "complex_real_promotion")

        # (b) lb(F, H) (orbital-only against analytic (2xp, x²), plus spin and commutator)
        check("(b) lb(F, H) vs analytic (2xp, x^2)",
              () -> (G = NNF.lb(F, H); GTPSA.normTPS(G.v[1] - 2x * p) + GTPSA.normTPS(G.v[2] - x^2)),
              "F.grad(H)-H.grad(F)")
        check("(b) lb(Fs, Hs) vs in-place lb!",
              () -> (G = zero(Fs); NNF.lb!(G, Fs, Hs); norm(NNF.lb(Fs, Hs) - G)),
              "in_place_lb!")
        check("(b) lb(Fs, Hs)*ms vs [Fs, Hs]*ms commutator",
              () -> norm(NNF.lb(Fs, Hs) * ms - (Fs * (Hs * ms) - Hs * (Fs * ms))),
              "operator_commutator")

        # (c) Scalar scaling 2.0 * m, unary +, -, and / (with ∘ for composition)
        check("(c) 2.0 * m0 vs 2*m0",
              () -> (r = 2.0 * m0; GTPSA.normTPS(r.v[1] - 2x) + GTPSA.normTPS(r.v[2] - 2p)),
              "scalar_scaling")
        check("(c) 2.0 * ms vs 2*ms (orbit + spin)",
              () -> (r = 2.0 * ms; sum(GTPSA.normTPS(r.v[i] - 2ms.v[i]) for i in 1:2) +
                     sum(GTPSA.normTPS(r.q[i] - 2ms.q[i]) for i in 1:4)),
              "scalar_scaling_spin")
        check("(c) (+ms, -ms, ms/2) scaling identities",
              () -> norm(+ms - ms) + norm(-ms - (-1 * ms)) + norm(ms / 2 - 0.5 * ms),
              "unary_and_div_scaling")
        check("(c) composition via ∘ (ms ∘ one(ms) - ms)",
              () -> norm((ms ∘ one(ms)) - ms),
              "composition_identity")

        # (d) Mixed-type exp(F, m) in both promotion directions
        check("(d) exp(F, complex(m0)) vs complex(exp(F, m0))",
              () -> norm(exp(F, complex(m0)) - complex(exp(F, m0))),
              "exp_real_F_complex_m")
        check("(d) exp(Fs, complex(ms)) vs complex(exp(Fs, ms))",
              () -> norm(exp(Fs, complex(ms)) - complex(exp(Fs, ms))),
              "exp_spin_real_F_complex_m")
        check("(d) exp(complex(Fs), ms) vs complex(exp(Fs, ms))",
              () -> norm(exp(complex(typeof(Fs))(Fs), ms) - complex(exp(Fs, ms))),
              "exp_spin_complex_F_real_m")

        # (e) Copy constructor VectorField(F), with spin, non-aliasing, and tpsa/init keyword
        d4 = Descriptor(2, 4)
        check("(e) VectorField(F) vs F",
              () -> norm(VectorField(F) - F),
              "copy_ctor")
        check("(e) VectorField(Fs) vs Fs (spin + non-aliased)",
              () -> (c = VectorField(Fs); c.v[1] === Fs.v[1] ? Inf : norm(c - Fs)),
              "copy_ctor_spin")
        check("(e) VectorField(Fs; tpsa=d4) descriptor change",
              () -> (c = VectorField(Fs; tpsa = d4); abs(scalar(c.q.q1) - 0.1) + abs(c.v[1][[0, 1]] - 0.2)),
              "copy_ctor_tpsa")
        check("(e) VectorField(Fs; init=d4) legacy init kwarg",
              () -> (c = VectorField(Fs; init = d4); abs(scalar(c.q.q1) - 0.1) + abs(c.v[1][[0, 1]] - 0.2)),
              "copy_ctor_init")

        # Package-wide method ambiguities
        amb = Test.detect_ambiguities(NNF)
        if !isempty(amb)
            reproduced = true
        end
        println("Test.detect_ambiguities(NonlinearNormalForm): ", length(amb),
                "  expected = 0  derivation=method_ambiguity_audit")
        println(reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | NonlinearNormalForm 0.5.3 (`7e4053985736`), release sources, Julia 1.13.2, CPU, Float64 |

