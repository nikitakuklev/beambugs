---
title: "LAT-10: Exported ParticleView cannot be constructed"
hide:
  - toc
---

# LAT-10 — Exported `ParticleView` cannot be constructed

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [`BeamTracking.jl/src/types.jl:210-220`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L210-L220)<br>[`:219`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L219)<br>[`BeamTracking.jl/src/types.jl:222-227`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L222-L227)<br>[`:226`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L226)<br>[`BeamTracking.jl/src/BeamTracking.jl:22`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/BeamTracking.jl#L22)<br>[`BeamTracking.jl/src/types.jl:131-143`](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/types.jl#L131-L143) |

Constructing the exported `ParticleView(bunch, i)`, meant as a view of particle i of a `Bunch`, fails with “too many parameters for type ParticleView”: the struct declares six type parameters while its inner constructor supplies eight, one per field, as reflection confirms. For a three-particle bunch whose particle 2 has coordinates [2, 5, 8, 11, 14, 17], the call raises instead of returning that row. A second fault lies behind the arity mismatch: the outer constructor slices columns `view(v, :, i)` and `view(q, :, i)` rather than rows of the N×6 and N×4 arrays, so with only the arity corrected it returns column 2 ([4, 5, 6] for `v`; [0, 0, 0] for `q`) and throws `BoundsError` for particle 7 of an eight-particle bunch. No package code calls `ParticleView`.

Run `julia LAT-10.jl`.

??? example "Reproducer: LAT-10.jl"

    [Download LAT-10.jl](LAT-10.jl)

    ```julia
    # LAT-10: Exported `ParticleView` cannot be constructed
    #
    # Constructing the exported `ParticleView(bunch, i)`, meant as a view of particle i of a `Bunch`,
    # fails with “too many parameters for type ParticleView”: the struct declares six type parameters
    # while its inner constructor supplies eight, one per field, as reflection confirms. For a
    # three-particle bunch whose particle 2 has coordinates [2, 5, 8, 11, 14, 17], the call raises
    # instead of returning that row. A second fault lies behind the arity mismatch: the outer
    # constructor slices columns `view(v, :, i)` and `view(q, :, i)` rather than rows of the N×6 and
    # N×4 arrays, so with only the arity corrected it returns column 2 ([4, 5, 6] for `v`; [0, 0, 0]
    # for `q`) and throws `BoundsError` for particle 7 of an eight-particle bunch. No package code
    # calls `ParticleView`.
    #
    # The script builds a three-particle spin-enabled Bunch whose coordinates are 1 to 18 and calls
    # ParticleView(bunch, 2), comparing against row 2 of the coordinate and quaternion matrices, and
    # prints the counts of type parameters and fields of ParticleView. When construction fails on the
    # arity mismatch, it evaluates the package's ParticleView definition in an isolated scratch module
    # with only the inner-constructor type-parameter slice corrected, verifying that
    # ParticleView(bunch, 2) returns column 2 of v and q and that particle 7 of an eight-particle Bunch
    # throws BoundsError.
    using BeamTracking

    b = Bunch(v=reshape(collect(1.0:18.0), 3, 6), spin=true)
    b8 = Bunch(v=reshape(collect(1.0:48.0), 8, 6))
    attempt(f) = try
        f()
    catch e
        "ERROR: " * first(split(sprint(showerror, e), '\n'))
    end

    # Fault 1: ParticleView declares six type parameters {B,T,S,V,Q,W}, but its inner constructor
    # passes the types of all eight fields (including index::Int and species::Species).
    pv_res = attempt(() -> ParticleView(b, 2))
    T = Base.unwrap_unionall(ParticleView)
    println("observed ParticleView(bunch, 2) = ", pv_res isa String ? pv_res : pv_res.v)
    println("expected particle row 2 of v (N x 6) = ", b.v[2, :], ", row 2 of q (N x 4) = ", b.q[2, :])
    println("type parameters = ", length(T.parameters), ", fields = ", fieldcount(T),
            ", exported = ", :ParticleView in names(BeamTracking))

    bad = false
    if pv_res isa String
        global bad = true
        # Fault 2: evaluate the installed ParticleView source with only the inner-constructor arity
        # corrected to execute the outer constructor's column views directly.
        types_src = read(joinpath(pkgdir(BeamTracking), "src", "types.jl"), String)
        pos = findfirst("struct ParticleView", types_src)
        pv_src = types_src[first(pos):end]
        fixed_arity = replace(pv_src, "new{typeof.(args)...}(args...)" => "new{typeof.(args[3:end])...}(args...)")
        @assert fixed_arity != pv_src
        m = Module(:PVCheck)
        Core.eval(m, :(using BeamTracking: Species, Bunch))
        include_string(m, fixed_arity)
        pv2 = Base.invokelatest(getfield(m, :ParticleView), b, 2)
        r8 = attempt(() -> Base.invokelatest(getfield(m, :ParticleView), b8, 7).v)
        println("with arity corrected: ParticleView(bunch, 2).v = ", collect(pv2.v),
                " (column 2; expected row 2 ", b.v[2, :], ")")
        println("with arity corrected: ParticleView(bunch, 2).q = ", collect(pv2.q),
                " (column 2; expected row 2 ", b.q[2, :], ")")
        println("with arity corrected: ParticleView(b8, 7).v    = ", r8,
                " (expected row 7 ", b8.v[7, :], ")")
    else
        r8 = attempt(() -> ParticleView(b8, 7).v)
        global bad = (pv_res.v != b.v[2, :]) || (pv_res.q != b.q[2, :]) || (r8 != b8.v[7, :])
        println("observed ParticleView(bunch, 2).q = ", pv_res.q)
        println("observed ParticleView(b8, 7).v    = ", r8)
    end

    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Found | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

