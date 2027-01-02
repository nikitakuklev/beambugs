---
title: "LAT-27: BMultipoleParams example contradicts its ratio-preservation rule"
hide:
  - toc
---

# LAT-27 — `BMultipoleParams` example contradicts its ratio-preservation rule

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on Beamlines release [v0.15.2](https://github.com/bmad-sim/Beamlines.jl/tree/v0.15.2) (`0606c71`) |
| Source | [`Beamlines.jl/src/bmultipole.jl:46-55`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/bmultipole.jl#L46-L55)<br>[`:46-55`](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/bmultipole.jl#L46-L55)<br>[Parameter Groups page](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/docs/src/parameters.md#L13-L16)<br>[`Beamlines.jl/src/virtual.jl:140-145`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/virtual.jl#L140-L145)<br>[`bmultipole.jl:22-32`](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/bmultipole.jl#L22-L32) |

The last line of the `BMultipoleParams` docstring example comments that a normalization change preserves the ratio of a multipole's normal and skew strengths, and asserts a value that violates that rule. For an element of length 0.4000 m built with `Kn1=0.1, Ks1=0.2`, the example sets `Kn1L = 0.3`, which leaves the integrated skew strength at 0.08000 m⁻¹ and the skew/normal ratio at 0.2667, and then sets `Bn1 = 0.5` T/m. Preserving the ratio requires `Bs1` = 0.1333 T/m, as exact arithmetic and two assignment sequences that change one convention at a time give; the docstring asserts 0.3333 T/m, the value the strength setter produces, which changes the ratio to 0.6667. The asserted expression uses the skew coefficient before integration.

Run `julia LAT-27.jl`.

??? example "Reproducer: LAT-27.jl"

    [Download LAT-27.jl](LAT-27.jl)

    ```julia
    # LAT-27: `BMultipoleParams` example contradicts its ratio-preservation rule
    #
    # The last line of the `BMultipoleParams` docstring example comments that a normalization change
    # preserves the ratio of a multipole's normal and skew strengths, and asserts a value that violates
    # that rule. For an element of length 0.4000 m built with `Kn1=0.1, Ks1=0.2`, the example sets
    # `Kn1L = 0.3`, which leaves the integrated skew strength at 0.08000 m⁻¹ and the skew/normal ratio
    # at 0.2667, and then sets `Bn1 = 0.5` T/m. Preserving the ratio requires `Bs1` = 0.1333 T/m, as
    # exact arithmetic and two assignment sequences that change one convention at a time give; the
    # docstring asserts 0.3333 T/m, the value the strength setter produces, which changes the ratio to
    # 0.6667. The asserted expression uses the skew coefficient before integration.
    #
    # The script extracts the Julia example from the loaded `BMultipoleParams` docstring, evaluates it
    # and reads the final `Bs1` value the example asserts. It compares that value with the
    # ratio-preserving value from exact rational arithmetic on the example's literals and with two
    # public assignment sequences that change one strength convention at a time; lengths 1 m and 2 m
    # and a zero skew strength are controls.
    using Beamlines, AtomicAndPhysicalConstants, Printf

    # The raw docstring text of the loaded Beamlines (a `Base.Docs.DocStr` without the REPL).
    doc = join(x for x in (@doc BMultipoleParams).text if x isa AbstractString)
    m = match(r"```julia\n(.*?)```"s, doc)
    isnothing(m) && error("the BMultipoleParams docstring has no Julia example")
    example = m.captures[1]
    println("docstring example:\n", rstrip(example))

    # The oracle below is derived from these literals; a revised example needs a revised oracle.
    literals = ("Kn1=0.1, Ks1=0.2, L=0.4", "ele.Kn1L = 0.3", "ele.Bn1 = 0.5")
    same_literals = all(s -> occursin(s, example), literals)

    # Evaluate the example statement by statement, as a reader would, keeping each comparison.
    module Example
    using Beamlines
    end
    asserted_Bs1 = nothing
    for ex in Meta.parseall(example).args
        ex isa LineNumberNode && continue
        value = Core.eval(Example, ex)
        if Meta.isexpr(ex, :call) && ex.args[1] in (:(==), :≈) && ex.args[2] == :(ele.Bs1)
            global asserted_Bs1 = Core.eval(Example, ex.args[3])
        end
        value isa Bool && println("example comparison `", ex, "` evaluates to ", value)
    end

    # Exact oracle. Integration multiplies by L, and normal and skew strengths of one order share
    # units in every convention, so L and the signed rigidity R (B = R·K) cancel from their ratio:
    #   Ks1L = 0.2 · 0.4 = 2/25,  r = Ks1L / Kn1L = (2/25)/(3/10) = 4/15,  Bs1 = Bn1 · r = 2/15.
    # The docstring's expression 0.2 · 0.5 / 0.3 = 1/3 uses Ks1 = 0.2 in place of Ks1L = 0.08.
    Lq, Ks1q, Kn1Lq, Bn1q = 2//5, 1//5, 3//10, 1//2
    oracle_Bs1 = Bn1q * (Ks1q * Lq / Kn1Lq)
    @assert oracle_Bs1 == 2//15

    # Public single-change paths after the example's first two lines, at several lengths and skews:
    # remove integration first (Kn1 = Kn1, physical value unchanged), or change normalization first
    # at the same integrated field (Bn1L = 0.5·L); then assign Bn1 = 0.5. Both must give the oracle.
    # Beamlines 0.12 renames `LineElement` to `LatElement`; use the one the loaded version defines.
    const Element = isdefined(Beamlines, :LatElement) ? getfield(Beamlines, :LatElement) : LineElement
    function paths(L, Ks1)
        expected = 0.5 * (Ks1 * L / 0.3)
        function start()
            ele = Element(Kn1=0.1, Ks1=Ks1, L=L)
            ele.Kn1L = 0.3
            ele
        end
        direct = start(); direct.Bn1 = 0.5
        a = start(); a.Kn1 = a.Kn1; a.Bn1 = 0.5
        b = start(); b.Bn1L = 0.5 * L; b.Bn1 = 0.5
        for e in (a, b)
            isapprox(e.Bs1, expected; rtol=8eps(), atol=1e-17) ||
                error("single-change control disagrees with the ratio rule at L=$L, Ks1=$Ks1: $(e.Bs1) vs $expected")
        end
        @printf("control L=%.4g m Ks1=%.4g: integration_first_Bs1=%.4g normalization_first_Bs1=%.4g ratio_rule_Bs1=%.4g (one-step Bs1=%.4g)\n",
                L, Ks1, a.Bs1, b.Bs1, expected, direct.Bs1)
    end
    for (L, Ks1) in ((0.4, 0.2), (1.0, 0.2), (2.0, 0.2), (0.4, 0.0))
        paths(L, Ks1)
    end

    if !same_literals || asserted_Bs1 === nothing
        println("the example's literals or its final Bs1 assertion differ from the analysed text")
        println("NOT REPRODUCED")
    else
        @printf("docstring asserts Bs1 = %.4g T/m (ratio %.4g); ratio rule gives Bs1 = %.4g T/m (ratio %.4g)\n",
                asserted_Bs1, asserted_Bs1 / 0.5, Float64(oracle_Bs1), Float64(oracle_Bs1 / Bn1q))
        println(isapprox(asserted_Bs1, Float64(oracle_Bs1); rtol=8eps()) ? "NOT REPRODUCED" : "DEFECT REPRODUCED")
    end

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | Beamlines 0.11.0 (`35fe0162c72d`), source (SciBmad 5f0fb83ac889, BeamTracking d8e45fdc25db, Beamlines 35fe0162c72d), Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | Beamlines 0.11.0 (`35fe0162c72d`), installed release sources equal to the pin; SciBmad ae9423d703b4; Julia 1.13.2, CPU, Float64, one thread |

