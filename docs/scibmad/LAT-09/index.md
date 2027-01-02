---
title: "LAT-09: track(...; use_KA=true) on CPU errors; SIMD default ignores the override"
hide:
  - toc
---

# LAT-09 — `track(...; use_KA=true)` on CPU errors; SIMD default ignores the override

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2027-01-02 on SciBmad commit [`10ee7eb`](https://github.com/bmad-sim/SciBmad.jl/commit/10ee7ebb700e), committed 2026-12-30 |
| Source | [`SciBmad.jl/julia/src/track.jl:426`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/track.jl#L426)<br>[`:65`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/track.jl#L65)<br>[`SciBmad.jl/julia/src/track.jl:443-444`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/track.jl#L443-L444)<br>[`track.jl:210`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/track.jl#L210)<br>[`BeamTracking.jl/src/kernel.jl:319-320`](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernel.jl#L319-L320)<br>[`SciBmad.jl/julia/src/track.jl:377-378`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/track.jl#L377-L378) |

On the CPU, `track(bl; v0, use_KA=true)`, which selects KernelAbstractions (KA) kernels, raises “Cannot use both KernelAbstractions (KA) and explicit SIMD”, because `use_explicit_SIMD` keeps its CPU default `true` instead of following `use_KA`. The `track` docstring gives the default of `use_explicit_SIMD` as `!use_KA`, and both `TrackConfig(use_KA=true)` and the lower-level `launch!` apply that rule. The single-keyword call fails, while adding `use_explicit_SIMD=false` or passing `config=TrackConfig(use_KA=true)` returns identical coordinates. The failure is loud.

Run `julia LAT-09.jl`.

??? example "Reproducer: LAT-09.jl"

    [Download LAT-09.jl](LAT-09.jl)

    ```julia
    # LAT-09: `track(...; use_KA=true)` on CPU errors; SIMD default ignores the override
    #
    # On the CPU, `track(bl; v0, use_KA=true)`, which selects KernelAbstractions (KA) kernels, raises
    # “Cannot use both KernelAbstractions (KA) and explicit SIMD”, because `use_explicit_SIMD` keeps its
    # CPU default `true` instead of following `use_KA`. The `track` docstring gives the default of
    # `use_explicit_SIMD` as `!use_KA`, and both `TrackConfig(use_KA=true)` and the lower-level
    # `launch!` apply that rule. The single-keyword call fails, while adding `use_explicit_SIMD=false`
    # or passing `config=TrackConfig(use_KA=true)` returns identical coordinates. The failure is
    # loud.
    #
    # The script tracks one electron through a 1.5 m drift with `use_KA=true` alone, with `use_KA=true`
    # and `use_explicit_SIMD=false`, with `config=TrackConfig(use_KA=true)` and with the defaults.
    # The single-keyword call should behave as the explicit pair.
    using SciBmad
    bl = Beamline([Drift(L=1.5)], species_ref=Species("electron"), E_ref=1e9)
    v0 = [1e-3 2e-3 -1e-3 1e-3 0 0]
    function run(; kw...)
        try
            return track(bl; v0=v0, kw...).v[turn=1, particle=1]
        catch e
            return "ERROR: " * first(split(sprint(showerror, e), '\n'))
        end
    end
    # The CPU default config has use_KA=false and hence use_explicit_SIMD=true; each track keyword defaults
    # independently from that config, so use_KA=true alone keeps explicit SIMD on and the kernel launch rejects both.
    a = run(use_KA=true)
    b = run(use_KA=true, use_explicit_SIMD=false)
    c = run(config=TrackConfig(use_KA=true))
    d = run()
    println("track(bl; v0, use_KA=true)                          -> ", a)
    println("track(bl; v0, use_KA=true, use_explicit_SIMD=false) -> ", b)
    println("track(bl; v0, config=TrackConfig(use_KA=true))   -> ", c)
    println("track(bl; v0) default                               -> ", d)
    println("expected: use_KA=true alone behaves as use_KA=true, use_explicit_SIMD=!use_KA=false")
    println(a isa String && !(b isa String) ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

