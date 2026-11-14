---
title: "OPT-40: Newton convergence documentation omits linear-solver failure precedence"
hide:
  - toc
---

# OPT-40 — Newton convergence documentation omits linear-solver failure precedence

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on BatchSolve release [v0.1.6](https://github.com/mattsignorelli/BatchSolve.jl/tree/v0.1.6) (`64b2e9c`) |
| Source | [`src/rootfinders/newton.jl:164-170`](https://github.com/mattsignorelli/BatchSolve.jl/blob/ac41c095255df9a3d4f33c4242a4e5d69e32a7ec/src/rootfinders/newton.jl#L164-L170)<br>[`:215-235`](https://github.com/mattsignorelli/BatchSolve.jl/blob/ac41c095255df9a3d4f33c4242a4e5d69e32a7ec/src/rootfinders/newton.jl#L215-L235)<br>[`:254-276`](https://github.com/mattsignorelli/BatchSolve.jl/blob/ac41c095255df9a3d4f33c4242a4e5d69e32a7ec/src/rootfinders/newton.jl#L254-L276)<br>[`src/linear_solver.jl:18-79`](https://github.com/mattsignorelli/BatchSolve.jl/blob/ac41c095255df9a3d4f33c4242a4e5d69e32a7ec/src/linear_solver.jl#L18-L79)<br>[`test/newton_test.jl:110-114`](https://github.com/mattsignorelli/BatchSolve.jl/blob/ac41c095255df9a3d4f33c4242a4e5d69e32a7ec/test/newton_test.jl#L110-L114) |

The docstring of BatchSolve's `newton!`, which `newton` calls, says an iteration has converged when the residual norm is below `abstol` or the step is small relative to the iterate, for single and batched problems. Each iteration first computes the Newton step, and when the default CPU linear solver meets a singular Jacobian it returns NaN and the solve reports failure, even at an exact root. For F(x, y) = (x² + y² − 1, x − c) started at (1, 0), an exact root for c = 1 where the Jacobian has rank one, `newton` reports failure after zero iterations with residual 0 and `abstol` = 10⁻¹²; c = 1 − 2⁻⁴⁸ gives residual 3.553 × 10⁻¹⁵ and the same failure. BatchSolve's own tests require this failure, so the documentation needs the qualification.

Run `julia OPT-40.jl`.

??? example "Reproducer: OPT-40.jl"

    [Download OPT-40.jl](OPT-40.jl)

    ```julia
    # OPT-40: Newton convergence documentation omits linear-solver failure precedence
    #
    # The docstring of BatchSolve's `newton!`, which `newton` calls, says an iteration has converged
    # when the residual norm is below `abstol` or the step is small relative to the iterate, for single
    # and batched problems. Each iteration first computes the Newton step, and when the default CPU
    # linear solver meets a singular Jacobian it returns NaN and the solve reports failure, even at an
    # exact root. For F(x, y) = (x² + y² − 1, x − c) started at (1, 0), an exact root for c = 1 where
    # the Jacobian has rank one, `newton` reports failure after zero iterations with residual 0 and
    # `abstol` = 10⁻¹²; c = 1 − 2⁻⁴⁸ gives residual 3.553 × 10⁻¹⁵ and the same failure. BatchSolve's
    # own tests require this failure, so the documentation needs the qualification.
    #
    # The script reads the convergence section of the loaded `newton!` docstrings and checks whether it
    # qualifies the residual criterion. It then solves the circle-line system with an analytic Jacobian
    # through `newton!`, with automatic differentiation through `newton`, and in both batch
    # orientations beside a nonsingular exact root. A transverse intersection, a pseudoinverse linear
    # solver and a finite step that lands on a singular root are controls.
    using SciBmad, LinearAlgebra, Printf

    const BS = SciBmad.BatchSolve
    const ATOL = 1e-12
    const RTOL = 1e-14
    const EPSILON = 2.0^-48

    # Raw text of every `newton!` docstring of the loaded BatchSolve (DocStr pieces, no REPL needed).
    multidoc = Base.Docs.meta(BS)[Base.Docs.Binding(BS, :newton!)]
    doc = join((x for d in values(multidoc.docs) for x in d.text if x isa AbstractString), "\n")
    sections = [m.captures[1] for m in eachmatch(r"Convergence criteria[^\n]*\n(.*?)(?=\n#|\z)"s, doc)]
    isempty(sections) && error("no convergence-criteria section in the newton! docstrings")
    unconditional = any(s -> occursin("converged when either", s), sections)
    qualified = any(s -> occursin(r"singular|NaN|fail"i, s), sections)
    println("docstring convergence section:\n", rstrip(first(sections)))
    println("states that either criterion establishes convergence: ", unconditional,
            "; mentions singular Jacobians, NaN steps or failure: ", qualified)

    # F = (x² + y² − 1, x − c): substitution gives x = c, y = ±√(1 − c²). At (1, 0) with c = 1 − ε,
    # F = (0, ε) and J = [2 0; 1 0], whose rank is one; ε = 0 and 2⁻⁴⁸ are exact binary operations.
    residual(x, c) = [x[1]^2 + x[2]^2 - 1, x[1] - c]
    jacobian(x) = [2x[1] 2x[2]; 1.0 0.0]
    x0 = [1.0, 0.0]
    h = 2.0^-4
    fd = hcat([(residual(x0 + h * e, 1.0) - residual(x0 - h * e, 1.0)) / (2h) for e in eachcol(Matrix(1.0I, 2, 2))]...)
    fd == jacobian(x0) || error("central difference disagrees with the analytic Jacobian")
    @printf("Jacobian at (1, 0): central difference equals analytic [2 0; 1 0], rank %d, determinant %.4g\n",
            rank(fd), det(fd))

    contradictions = 0
    for epsilon in (0.0, EPSILON)
        c = 1.0 - epsilon
        fj! = (f, j, x) -> (f .= residual(x, c); j .= jacobian(x); nothing)
        core = BS.newton!(fj!, zeros(2), zeros(2, 2), copy(x0); abstol=ATOL, reltol=RTOL)
        public = BS.newton(x -> residual(x, c), copy(x0); abstol=ATOL, reltol=RTOL)
        for (label, sol) in (("newton! analytic Jacobian", core), ("newton default AD", public))
            r = norm(residual(sol.u, c))
            failed = sol.retcode == BS.RETCODE_FAILURE
            global contradictions += (r < ATOL && failed)
            @printf("%s, c = 1 - %.4g: residual %.4g < abstol %.4g, retcode %s after %d iterations (documented: converged)\n",
                    label, epsilon, r, ATOL, failed ? "FAILURE" : "SUCCESS", sol.iters)
        end
    end

    # Batches: tangent exact root, near-tangent point, and the nonsingular root (0, 1) of c = 0.
    for bd in (1, 2)
        cs = [1.0, 1.0 - EPSILON, 0.0]
        guesses = bd == 1 ? [1.0 0.0; 1.0 0.0; 0.0 1.0] : [1.0 1.0 0.0; 0.0 0.0 1.0]
        f(x) = bd == 1 ? hcat(x[:, 1] .^ 2 + x[:, 2] .^ 2 .- 1, x[:, 1] .- cs) :
                         vcat(permutedims(x[1, :] .^ 2 + x[2, :] .^ 2 .- 1), permutedims(x[1, :] .- cs))
        sol = BS.newton(f, copy(guesses); batchdim=bd, abstol=ATOL, reltol=RTOL)
        norms = [norm(r) for r in (bd == 1 ? eachrow(f(sol.u)) : eachcol(f(sol.u)))]
        codes = vec(sol.retcode)
        codes[3] == BS.RETCODE_SUCCESS || error("nonsingular batch lane did not succeed")
        global contradictions += count(i -> norms[i] < ATOL && codes[i] == BS.RETCODE_FAILURE, 1:3)
        println("batch batchdim=$bd: residual norms ", [@sprintf("%.4g", n) for n in norms],
                " retcodes ", [x == BS.RETCODE_SUCCESS ? "SUCCESS" : "FAILURE" for x in codes],
                " iterations ", vec(sol.iters))
    end

    # Controls. The nonsingular exact root (0, 1) of c = 0 converges at once.
    regular = BS.newton(x -> residual(x, 0.0), [0.0, 1.0]; abstol=ATOL, reltol=RTOL)
    regular.retcode == BS.RETCODE_SUCCESS || error("nonsingular control failed")
    # The Moore–Penrose pseudoinverse gives dx = 0 at the exact singular root and succeeds.
    fj1! = (f, j, x) -> (f .= residual(x, 1.0); j .= jacobian(x); nothing)
    custom = BS.newton!(fj1!, zeros(2), zeros(2, 2), copy(x0);
                        solver=(dx, j, b) -> (dx .= pinv(j) * b), abstol=ATOL, reltol=RTOL)
    custom.retcode == BS.RETCODE_SUCCESS || error("pseudoinverse control failed")
    # A finite step reaching a singular root is accepted by the step criterion before another solve:
    # f(x) = s t²(2 − t), t = (x − 1)/s, from x = 1 + s has f = s, f′ = 1 and step −s to the root x = 1.
    s = 2.0^-28
    function landing!(f, j, x)
        t = (x[1] - 1) / s
        f[1] = s * t^2 * (2 - t)
        j[1, 1] = 4t - 3t^2
        nothing
    end
    landed = BS.newton!(landing!, zeros(1), zeros(1, 1), [1 + s]; abstol=ATOL)
    (landed.retcode == BS.RETCODE_SUCCESS && landed.u == [1.0]) || error("step-acceptance control failed")
    println("controls: nonsingular root SUCCESS; pseudoinverse solver at the singular root SUCCESS; ",
            @sprintf("finite step %.4g onto a singular root SUCCESS after %d iteration", s, landed.iters))
    println("solves that meet the documented residual criterion and report failure: $contradictions")
    println(unconditional && !qualified && contradictions > 0 ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | BatchSolve 0.1.5 (`ac41c095255d`), release sources, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | BatchSolve 0.1.5 (`ac41c095255d`), installed release sources equal to the pin; SciBmad ae9423d703b4; Julia 1.13.2, CPU, Float64, one thread |

