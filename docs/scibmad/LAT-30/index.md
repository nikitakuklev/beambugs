---
title: "LAT-30: In-place mutation of a DEFAULT_CONTEXT vector through a Beamline Context escapes withvalues"
hide:
  - toc
---

# LAT-30 — In-place mutation of a `DEFAULT_CONTEXT` vector through a Beamline Context escapes `withvalues`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on Beamlines release [v0.15.2](https://github.com/bmad-sim/Beamlines.jl/tree/v0.15.2) (`0606c71`) |
| Source | [`Beamlines.jl/src/context.jl:85-103`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/context.jl#L85-L103)<br>[`Beamlines.jl/src/context.jl:87-91`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/context.jl#L87-L91)<br>[`Beamlines.jl/src/context.jl:55-59`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/context.jl#L55-L59)<br>[`Beamlines.jl/src/private.jl:90-91`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/private.jl#L90-L91)<br>[`Beamlines.jl/src/context.jl:95-99`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/context.jl#L95-L99)<br>[`Beamlines.jl/src/context.jl:98`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/context.jl#L98)<br>[`Beamlines.jl/src/context.jl:83`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/context.jl#L83)<br>[`Beamlines.jl/src/withvalues.jl:5-6`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/withvalues.jl#L5-L6)<br>[`Beamlines.jl/src/withvalues.jl:41`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/withvalues.jl#L41)<br>[`Beamlines.jl/src/withvalues.jl:54`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/withvalues.jl#L54)<br>[`Beamlines.jl/src/withvalues.jl:69-72`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/withvalues.jl#L69-L72)<br>[`Beamlines.jl/src/context.jl:89`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/context.jl#L89)<br>[`Beamlines.jl/test/runtests.jl:3970`](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/test/runtests.jl#L3970) |

Mutating a vector stored in `DEFAULT_CONTEXT` in place through a `Beamline`'s `Context` inside a `withvalues` block alters the shared global vector permanently and leaks across nested blocks and concurrent tasks. By contract, `withvalues` keeps changes private to the block and thread-safe, as occurs when mutating an own-context vector (`bl.context.w[1] = 7.0`) or `DEFAULT_CONTEXT` directly (`DEFAULT_CONTEXT.v[1] = 7.0`). Writing `bl.context.v[1] = 7.0` inside `withvalues` instead leaves `DEFAULT_CONTEXT.v[1]` at 7.000 instead of 1.000, leaves a quadrupole whose `Kn1` reads that entry at 0.4000 m⁻² instead of 0.3600 m⁻², and makes two concurrent tasks writing 10.00 and 20.00 both read 20.00. Reassigning the whole vector (`bl.context.v = ...`) stays private to the block.

Run `julia LAT-30.jl`.

??? example "Reproducer: LAT-30.jl"

    [Download LAT-30.jl](LAT-30.jl)

    ```julia
    # LAT-30: In-place mutation of a `DEFAULT_CONTEXT` vector through a Beamline Context escapes `withvalues`
    #
    # Mutating a vector stored in `DEFAULT_CONTEXT` in place through a `Beamline`'s `Context` inside a
    # `withvalues` block alters the shared global vector permanently and leaks across nested blocks and
    # concurrent tasks. By contract, `withvalues` keeps changes private to the block and thread-safe, as
    # occurs when mutating an own-context vector (`bl.context.w[1] = 7.0`) or `DEFAULT_CONTEXT` directly
    # (`DEFAULT_CONTEXT.v[1] = 7.0`). Writing `bl.context.v[1] = 7.0` inside `withvalues` instead leaves
    # `DEFAULT_CONTEXT.v[1]` at 7.000 instead of 1.000, leaves a quadrupole whose `Kn1` reads that entry
    # at 0.4000 m⁻² instead of 0.3600 m⁻², and makes two concurrent tasks writing 10.00 and 20.00 both
    # read 20.00. Reassigning the whole vector (`bl.context.v = ...`) stays private to the block.
    #
    # The script mutates a `DEFAULT_CONTEXT` vector in place through a `Beamline`'s untyped and typed
    # `Context` inside `withvalues`, inside a nested `withvalues` block, through a quadrupole `DefExpr`
    # strength `Kn1`, and across two channel-synchronized tasks. It checks each case against the initial
    # values and against controls that mutate an own-context vector, mutate `DEFAULT_CONTEXT` directly,
    # or rebind the whole vector.
    using Beamlines, Printf

    function main()
        println("Beamlines ", pkgversion(Beamlines), ", Julia ", VERSION)

        # Control 1: vector owned by the Beamline's own Context
        c_own = Context(w=[1.0, 2.0], tw=[1.0, 0.0])
        q_own = Quadrupole(L=0.5, Kn1=0.36)
        bl_own = Beamline([q_own]; species_ref=Species("electron"), E_ref=5e9, context=c_own)

        own_in = withvalues() do
            bl_own.context.w[1] = 7.0
            bl_own.context.w[1]
        end
        own_after = copy(bl_own.context.w)
        @printf("CONTROL own-context bl.context.w[1]=7.0: inside=%.4g, after=%s (expected [1.0, 2.0])\n",
                own_in, string(own_after))

        # Control 2: vector in DEFAULT_CONTEXT mutated directly through DEFAULT_CONTEXT
        DEFAULT_CONTEXT.v = [1.0, 2.0]
        bl = Beamline([Quadrupole(L=0.5, Kn1=0.36)]; species_ref=Species("electron"), E_ref=5e9)

        dc_in, dc_seen_via_bl = withvalues() do
            DEFAULT_CONTEXT.v[1] = 7.0
            (DEFAULT_CONTEXT.v[1], bl.context.v[1])
        end
        dc_after = copy(DEFAULT_CONTEXT.v)
        @printf("CONTROL direct DEFAULT_CONTEXT.v[1]=7.0: inside=%.4g (via bl=%.4g), after=%s (expected [1.0, 2.0])\n",
                dc_in, dc_seen_via_bl, string(dc_after))

        # Control 3: whole-vector reassignment through bl.context
        rebind_in = withvalues() do
            bl.context.v = [8.0, 2.0]
            copy(bl.context.v)
        end
        rebind_after = copy(DEFAULT_CONTEXT.v)
        @printf("CONTROL whole-vector rebind bl.context.v=[8,2]: inside=%s, after=%s (expected [1.0, 2.0])\n",
                string(rebind_in), string(rebind_after))

        # Case 1: in-place mutation of DEFAULT_CONTEXT vector via bl.context fallback
        leak_in = withvalues() do
            bl.context.v[1] = 7.0
            bl.context.v[1]
        end
        leak_after = copy(DEFAULT_CONTEXT.v)
        @printf("LEAK bl.context.v[1]=7.0 (v in DEFAULT_CONTEXT): inside=%.4g, after=%s (expected [1.0, 2.0])\n",
                leak_in, string(leak_after))

        # Case 2: typed Context{Vector{Float64}} fallback
        DEFAULT_CONTEXT.vt = [1.0, 2.0]
        bl_typed = Beamline([Quadrupole(L=0.5, Kn1=0.36)]; species_ref=Species("electron"), E_ref=5e9,
                            context=Context{Vector{Float64}}())
        withvalues() do
            bl_typed.context.vt[1] = 9.0
        end
        typed_after = copy(DEFAULT_CONTEXT.vt)
        @printf("LEAK typed Context{Vector{Float64}} bl.context.vt[1]=9.0: after=%s (expected [1.0, 2.0])\n",
                string(typed_after))

        # Case 3: nested withvalues leak into outer block's private DEFAULT_CONTEXT
        DEFAULT_CONTEXT.nv = [1.0, 2.0]
        outer_after_inner = withvalues(DEFAULT_CONTEXT; nv=[5.0, 2.0]) do
            withvalues() do
                bl.context.nv[1] = 9.0
            end
            copy(DEFAULT_CONTEXT.nv)
        end
        nested_global_after = copy(DEFAULT_CONTEXT.nv)
        @printf("LEAK nested withvalues: outer sees %s (expected [5.0, 2.0]), global after=%s\n",
                string(outer_after_inner), string(nested_global_after))

        # Case 4: DefExpr quadrupole strength Kn1 persists permanently after withvalues
        DEFAULT_CONTEXT.kv = [0.36, 0.0]
        q_def = Quadrupole(L=0.5, Kn1=DefExpr(c -> c.kv[1]))
        bl_def = Beamline([q_def]; species_ref=Species("electron"), E_ref=5e9)
        kn1_before = bl_def.line[1].Kn1
        kn1_in = withvalues() do
            bl_def.context.kv[1] = 0.40
            bl_def.line[1].Kn1
        end
        kn1_after = bl_def.line[1].Kn1
        @printf("LEAK DefExpr Kn1=c.kv[1]: before=%.4f, inside=%.4f, after=%.4f (expected 0.3600)\n",
                kn1_before, kn1_in, kn1_after)

        # Case 5: deterministic channel-synchronized two-task interference
        function two_task_probe(bl_target, sym::Symbol)
            ch12 = Channel{Nothing}(1)
            ch21 = Channel{Nothing}(1)
            t1 = @async withvalues() do
                getproperty(bl_target.context, sym)[1] = 10.0
                put!(ch12, nothing)
                take!(ch21)
                getproperty(bl_target.context, sym)[1]
            end
            t2 = @async withvalues() do
                take!(ch12)
                getproperty(bl_target.context, sym)[1] = 20.0
                val = getproperty(bl_target.context, sym)[1]
                put!(ch21, nothing)
                val
            end
            return (fetch(t1), fetch(t2))
        end

        DEFAULT_CONTEXT.tv = [1.0, 0.0]
        r1_leak, r2_leak = two_task_probe(bl, :tv)
        tv_after = copy(DEFAULT_CONTEXT.tv)
        @printf("LEAK two-task DEFAULT_CONTEXT.tv: task1=%.4g, task2=%.4g (expected 10, 20), after=%s (expected [1.0, 0.0])\n",
                r1_leak, r2_leak, string(tv_after))

        r1_ctrl, r2_ctrl = two_task_probe(bl_own, :tw)
        tw_after = copy(bl_own.context.tw)
        @printf("CONTROL two-task own-context tw: task1=%.4g, task2=%.4g (expected 10, 20), after=%s (expected [1.0, 0.0])\n",
                r1_ctrl, r2_ctrl, string(tw_after))

        controls_ok = (own_in == 7.0 && own_after == [1.0, 2.0]) &&
                      (dc_in == 7.0 && dc_seen_via_bl == 7.0 && dc_after == [1.0, 2.0]) &&
                      (rebind_in == [8.0, 2.0] && rebind_after == [1.0, 2.0]) &&
                      (r1_ctrl == 10.0 && r2_ctrl == 20.0 && tw_after == [1.0, 0.0])

        any_leaked = (leak_after != [1.0, 2.0]) ||
                     (typed_after != [1.0, 2.0]) ||
                     (outer_after_inner != [5.0, 2.0]) ||
                     (kn1_after != 0.36) ||
                     (r1_leak != 10.0 || r2_leak != 20.0 || tv_after != [1.0, 0.0])

        println(controls_ok && any_leaked ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | Beamlines 0.15.2 (`0606c7135cfd4a58848a628d937a4c79eb645deb`) |

