---
title: "TRK-12: Sagan tracking guide uses nonexistent names"
hide:
  - toc
---

# TRK-12 — Sagan tracking guide uses nonexistent names

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-22 on SciBmad release [v0.6.0](https://github.com/bmad-sim/SciBmad.jl/tree/v0.6.0) (`62399f9`) |
| Status | **Fixed upstream**: not reproduced on 2026-12-05 with SciBmad release [v0.9.1](https://github.com/bmad-sim/SciBmad.jl/tree/v0.9.1) (`b93a922`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/165]], fix |
| Source | [docs/src/sagancavity-tracking.md:16](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-tracking.md#L16)<br>[docs/src/sagancavity-tracking.md:28](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-tracking.md#L28)<br>[docs/src/sagancavity-tracking.md:32](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-tracking.md#L32)<br>[docs/src/sagancavity-tracking.md:42](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-tracking.md#L42)<br>[docs/src/sagancavity-tracking.md:56–58](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-tracking.md#L56-L58)<br>[docs/src/sagancavity-physics.md:37](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-physics.md#L37)<br>[docs/src/sagancavity-physics.md:95](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-physics.md#L95)<br>[src/tracking_methods.jl:79–89](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/tracking_methods.jl#L79-L89)<br>[src/rf.jl:9](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/rf.jl#L9)<br>[src/rf.jl:23](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/rf.jl#L23)<br>[src/rf.jl:61–68](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/rf.jl#L61-L68) |

The `SaganCavity` tracking guide's examples fail when copied, because they use the keyword `num_cells`, the nonexistent enum name `PhaseReference`, and `zero_phase` as a `SaganCavity` keyword. The constructor and export list instead provide `n_cells` and `PhaseRef`, and `zero_phase` belongs to the cavity element's `RFParams`. The guide's two-cell call with active length 1.600 m raises `MethodError`, while `SaganCavity(n_cells=2, L_active=1.6)` succeeds; passing `zero_phase` to that constructor also raises `MethodError`. The physics guide repeats the wrong cell-count keyword.

Run `julia TRK-12.jl`.

??? example "Reproducer: TRK-12.jl"

    [Download TRK-12.jl](TRK-12.jl)

    ```julia
    # TRK-12: Sagan tracking guide uses nonexistent names
    #
    # The `SaganCavity` tracking guide's examples fail when copied, because they use the keyword
    # `num_cells`, the nonexistent enum name `PhaseReference`, and `zero_phase` as a `SaganCavity`
    # keyword. The constructor and export list instead provide `n_cells` and `PhaseRef`, and
    # `zero_phase` belongs to the cavity element's `RFParams`. The guide's two-cell call with active
    # length 1.600 m raises `MethodError`, while `SaganCavity(n_cells=2, L_active=1.6)` succeeds;
    # passing `zero_phase` to that constructor also raises `MethodError`. The physics guide repeats the
    # wrong cell-count keyword.
    #
    # Setup: `SCIBMAD_SOURCE` set to a SciBmad.jl checkout of the commit under test; the script reads
    # the names and the example from its `docs/src/sagancavity-tracking.md` and
    # `docs/src/sagancavity-physics.md`.
    #
    # The script reads the tracking guide's `SaganCavity` parameter list, the cell-count keyword named
    # in the prose of both guides, the enum named for `zero_phase` and the guide's `RFCavity` example,
    # and checks each name against the loaded code: the constructor's keywords, a two-cell call with
    # active length 1.6 m, the names SciBmad defines, and a run of the example as written. The control
    # `SaganCavity(n_cells = 2, L_active = 1.6)` must succeed, and
    # `SaganCavity(zero_phase = PhaseRef.BelowTransition)` shows that the constructor takes no
    # `zero_phase`. It prints `DEFECT REPRODUCED` when any guide name fails.
    haskey(ENV, "SCIBMAD_SOURCE") || error("set SCIBMAD_SOURCE to a SciBmad.jl checkout")
    function guide(name)
        path = joinpath(ENV["SCIBMAD_SOURCE"], "docs", "src", name)
        isfile(path) || error("guide not found at $path")
        return read(path, String)
    end
    const TRACKING = guide("sagancavity-tracking.md")
    const PHYSICS = guide("sagancavity-physics.md")

    # The fenced code block that follows the sentence ending in `intro` (a regular expression); a guide
    # reworded beyond it stops the run.
    function block(intro)
        m = match(Regex(intro * raw"[ \t]*\n```[^\n]*\n(.*?)\n```", "s"), TRACKING)
        m === nothing && error("no code block after \"$intro\" in the tracking guide")
        return m[1]
    end
    # The guide's example: the first fenced code block that builds an `RFCavity`.
    function example_block()
        for m in eachmatch(r"```[^\n]*\n(.*?)\n```"s, TRACKING)
            occursin("RFCavity(", m[1]) && return m[1]
        end
        error("no code block with an RFCavity example in the tracking guide")
    end
    # Backquoted names containing "cells": the cell-count keyword as the prose names it.
    function cell_names(text, which)
        names = unique(m[1] for m in eachmatch(r"`(\w*cells\w*)`", text))
        isempty(names) && error("the $which guide names no cell-count parameter")
        return names
    end

    params = [(m[1], m[2]) for m in eachmatch(r"(?m)^\s*(\w+)::(\S+)", block(raw"tracking method itself has (?:\w+ )?parameters:"))]
    isempty(params) && error("the tracking guide's SaganCavity parameter list is empty")
    rf_line = match(r"(?m)^\s*zero_phase::(\w+)\.T\b", block("Other RF parameters that can be set are:"))
    rf_line === nothing && error("the tracking guide's RF parameter list has no `zero_phase::<Enum>.T` line")
    example_text = example_block()
    example = Meta.parseall(example_text)

    # Every call in the example with its keyword arguments, `f(k = v)` or `f(; k = v)`.
    calls = Tuple{Symbol, Vector{Pair{Symbol, Any}}}[]
    function collect_calls(ex)
        ex isa Expr || return
        if ex.head == :call && ex.args[1] isa Symbol
            kws = Pair{Symbol, Any}[]
            for a in ex.args[2:end]
                a isa Expr || continue
                a.head == :kw && push!(kws, a.args[1] => a.args[2])
                a.head == :parameters && append!(kws, [p.args[1] => p.args[2] for p in a.args if p isa Expr && p.head == :kw])
            end
            push!(calls, (ex.args[1], kws))
        end
        foreach(collect_calls, ex.args)
    end
    collect_calls(example)
    sagan_calls = [kws for (f, kws) in calls if f == :SaganCavity]
    length(sagan_calls) == 1 || error("the example has $(length(sagan_calls)) SaganCavity calls, expected one")
    sagan_kws = only(sagan_calls)
    zp_callers = [f for (f, kws) in calls if any(first(p) == :zero_phase for p in kws)]
    # The example may leave zero_phase at its default; when it sets it, it sets it once to `<Enum>.<value>`.
    length(zp_callers) <= 1 || error("the example passes zero_phase $(length(zp_callers)) times, expected at most once")
    zp_value = isempty(zp_callers) ? nothing : only(last(p) for (f, kws) in calls for p in kws if first(p) == :zero_phase)
    isnothing(zp_value) || zp_value isa Expr && zp_value.head == :. && zp_value.args[1] isa Symbol ||
        error("the example's zero_phase value $(zp_value) is not `<Enum>.<value>`")

    using SciBmad
    const SC = SciBmad.SaganCavity

    # A keyword the constructor does not declare raises MethodError whatever its value, so the keyword
    # test asks the method table; `attempt` then runs the call and reports what a reader sees.
    accepts(k) = hasmethod(SC, Tuple{}, (Symbol(k),))
    function attempt(f)
        try
            f(); return "OK"
        catch err
            msg = first(split(sprint(showerror, err), '\n'))
            name = string(nameof(typeof(err)))
            return startswith(msg, name) ? msg : name * ": " * msg
        end
    end
    sandbox() = (m = Module(:GuideExample); Core.eval(m, :(using SciBmad)); m)

    control = attempt(() -> SC(n_cells = 2, L_active = 1.6))
    println(rpad("control: SaganCavity(n_cells = 2, L_active = 1.6)", 62), control)
    control == "OK" || error("the control constructor call failed; the loaded SaganCavity is not the one this script tests")
    # The constructor contract the guide must follow: zero_phase is an RFParams field, not a keyword here.
    println(rpad("contract: SaganCavity(zero_phase = PhaseRef.BelowTransition)", 62),
            attempt(() -> SC(zero_phase = PhaseRef.BelowTransition)))

    claims = Bool[]
    expected = "expected every name a keyword of the loaded SaganCavity constructor"
    bad_params = [n for (n, _) in params if !accepts(n)]
    push!(claims, !isempty(bad_params))
    println("tracking guide parameter list: ", join(("$n::$t" for (n, t) in params), ", "),
            "; not constructor keywords: ", isempty(bad_params) ? "none" : join(bad_params, ", "), "; ", expected)

    for (which, text) in (("tracking", TRACKING), ("physics", PHYSICS))
        for n in cell_names(text, which)
            r = attempt(() -> SC(; Symbol(n) => 2, :L_active => 1.6))
            push!(claims, r != "OK")
            println(which, " guide cell count `", n, "`: SaganCavity(", n, " = 2, L_active = 1.6) -> ", r,
                    "; expected OK, as the control")
        end
    end

    enums = unique([rf_line[1]; isnothing(zp_value) ? String[] : [string(zp_value.args[1])]])
    undefined = [e for e in enums if !isdefined(SciBmad, Symbol(e))]
    push!(claims, !isempty(undefined))
    println("zero_phase enum: guide names ", join(enums, ", "), "; undefined in SciBmad: ",
            isempty(undefined) ? "none" : join(undefined, ", "), "; expected a name SciBmad defines")

    bad_kws = [k for (k, _) in sagan_kws if !accepts(k)]
    push!(claims, !isempty(bad_kws))
    println("example SaganCavity keywords: ", join(first.(sagan_kws), ", "), "; not constructor keywords: ",
            isempty(bad_kws) ? "none" : join(bad_kws, ", "), "; zero_phase passed to ", isempty(zp_callers) ? "no call (default)" : only(zp_callers), "; ", expected)
    for (k, v) in sagan_kws
        # The value as written, evaluated where the example runs.
        r = attempt(() -> (val = Core.eval(sandbox(), v); SC(; k => val)))
        println("  SaganCavity(", k, " = ", v, ") -> ", r)
    end

    r = attempt(() -> include_string(sandbox(), example_text))
    push!(claims, r != "OK")
    println("example as written: ", replace(strip(example_text), r"\s+" => " "), " -> ", r, "; expected OK")

    println("mismatches: ", count(claims), " of ", length(claims))
    println(any(claims) ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources (BeamTracking 0.8.7 65e343f9afda), Julia 1.13.2, CPU, Float64 |
| Found | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources (BeamTracking 0.8.7 65e343f9afda), Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources (BeamTracking 0.8.7 65e343f9afda), Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources (BeamTracking 0.8.7 65e343f9afda), Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources (BeamTracking 0.8.7 65e343f9afda), Julia 1.13.2, CPU, Float64 |

