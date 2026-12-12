---
title: "LAT-14: TrackingResult.elapsed_time documented in minutes, stores seconds"
hide:
  - toc
---

# LAT-14 — `TrackingResult.elapsed_time` documented in minutes, stores seconds

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P5 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-22 on SciBmad release [v0.6.0](https://github.com/bmad-sim/SciBmad.jl/tree/v0.6.0) (`62399f9`) |
| Status | **Fixed upstream**: not reproduced on 2026-12-05 with SciBmad release [v0.9.1](https://github.com/bmad-sim/SciBmad.jl/tree/v0.9.1) (`b93a922`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/165]], fix |
| Source | [`SciBmad.jl/src/track.jl:76`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/track.jl#L76)<br>[`:84`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/track.jl#L84)<br>[`:277`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/track.jl#L277)<br>[`:101`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/track.jl#L101) |

The `TrackingResult` docstring and field comment state that `elapsed_time` is in minutes, but the value comes from Julia's `@elapsed`, which returns seconds, and the result's own display labels it seconds. For 10⁵ particles tracked over 10 000 turns, `elapsed_time` is 0.9718 while a wall clock around `track` reads 0.9767 s, a ratio of 0.9949, where a value in minutes would give 1/60 = 0.01667. Tracking results are unaffected.

Run `julia LAT-14.jl`.

??? example "Reproducer: LAT-14.jl"

    [Download LAT-14.jl](LAT-14.jl)

    ```julia
    # LAT-14: `TrackingResult.elapsed_time` documented in minutes, stores seconds
    #
    # The `TrackingResult` docstring and field comment state that `elapsed_time` is in minutes, but the
    # value comes from Julia's `@elapsed`, which returns seconds, and the result's own display labels it
    # seconds. For 10⁵ particles tracked over 10 000 turns, `elapsed_time` is 0.9718 while a wall clock
    # around `track` reads 0.9767 s, a ratio of 0.9949, where a value in minutes would give 1/60 =
    # 0.01667. Tracking results are unaffected.
    #
    # The script tracks 10⁵ electrons through a 1 m drift for 10 000 turns, times the `track` call with
    # a wall clock and divides `elapsed_time` by that time; the ratio is near 1 for seconds and 1/60 for
    # minutes. It also reads the unit that the loaded result type's docstring gives for `elapsed_time`.
    # The defect is reported when the docstring says minutes and the ratio lies in (0.5, 1].
    using SciBmad
    bl = Beamline([Drift(L=1.0)], species_ref=Species("electron"), E_ref=1e9)
    v0 = zeros(100_000, 6); v0[:, 1] .= 1e-3; v0[:, 2] .= 1e-4
    track(bl; v0=v0, n_turns=1)                       # compile
    n = 10_000
    t0 = time_ns()
    res = track(bl; v0=v0, n_turns=n, save_every_n_turns=n)
    wall = (time_ns() - t0) / 1e9
    println("wall-clock seconds around track() = ", wall)
    println("res.elapsed_time                  = ", res.elapsed_time)
    println("ratio elapsed_time / wall_seconds = ", res.elapsed_time / wall, " (1 if seconds, 1/60 = ", 1 / 60, " if minutes)")
    # The result type is TrackingResult up to SciBmad 0.6 and TrackResult from 0.7 on; read the loaded one's docstring.
    new = isdefined(SciBmad, :TrackResult)
    doc = replace(string(new ? (@doc SciBmad.TrackResult) : (@doc SciBmad.TrackingResult)), r"\s+" => " ")
    m = match(r"`elapsed_time`:? [^`]*?\b(minutes|seconds)\b", doc)
    println("docstring of ", new ? "TrackResult" : "TrackingResult", ": ", isnothing(m) ? "no unit given for elapsed_time" : "\"" * m.match * "\"")
    r = res.elapsed_time / wall
    println(!isnothing(m) && m.captures[1] == "minutes" && r > 0.5 && r <= 1.0 && wall > 0.2 ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Found | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

