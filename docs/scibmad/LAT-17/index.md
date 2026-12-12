---
title: "LAT-17: ags-spin-ramp.ipynb Python example calls the removed rotate_spins"
hide:
  - toc
---

# LAT-17 — `ags-spin-ramp.ipynb` Python example calls the removed `rotate_spins`

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-22 on SciBmad release [v0.6.0](https://github.com/bmad-sim/SciBmad.jl/tree/v0.6.0) (`62399f9`) |
| Status | **Fixed upstream**: not reproduced on 2026-12-05 with SciBmad release [v0.9.1](https://github.com/bmad-sim/SciBmad.jl/tree/v0.9.1) (`b93a922`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/166]], fix |
| Source | [`SciBmad.jl/examples/python/ags-spin-ramp.ipynb:272`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/examples/python/ags-spin-ramp.ipynb#L272)<br>[`:400`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/examples/python/ags-spin-ramp.ipynb#L400)<br>[`:234`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/examples/python/ags-spin-ramp.ipynb#L234)<br>[`SciBmad.jl/src/track.jl:311`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/track.jl#L311) |

The Python example notebook `ags-spin-ramp.ipynb` rotates spins with `jl.rotate_spins(b0.coords.q, s_initial)`, and its text also names `rotate_spins`, but SciBmad defines neither `rotate_spins` nor `rotate_spins!`. The spin-rotation function is `track_spin(q, s0)`, which takes the N×4×n_saved quaternion array of a `TrackingResult`; the repository history shows `rotate_spins` deleted and the Julia version of the same notebook moved to `track_spin`. The Python example therefore fails at its first spin step. The failure is loud.

Run `julia LAT-17.jl`.

??? example "Reproducer: LAT-17.jl"

    [Download LAT-17.jl](LAT-17.jl)

    ```julia
    # LAT-17: `ags-spin-ramp.ipynb` Python example calls the removed `rotate_spins`
    #
    # The Python example notebook `ags-spin-ramp.ipynb` rotates spins with `jl.rotate_spins(b0.coords.q,
    # s_initial)`, and its text also names `rotate_spins`, but SciBmad defines neither `rotate_spins`
    # nor `rotate_spins!`. The spin-rotation function is `track_spin(q, s0)`, which takes the
    # N×4×n_saved quaternion array of a `TrackingResult`; the repository history shows `rotate_spins`
    # deleted and the Julia version of the same notebook moved to `track_spin`. The Python example
    # therefore fails at its first spin step. The failure is loud.
    #
    # Setup: `SCIBMAD_SOURCE` set to a clone of bmad-sim/SciBmad.jl at the commit of the build under
    # test; the script reads an example notebook from the clone.
    #
    # The script prints the notebook lines that name `rotate_spins` or call `track_spin` and checks
    # whether SciBmad defines `rotate_spins`, `rotate_spins!`, `track_spin` and `track_spin!`. The
    # defect is reported while the notebook names `rotate_spins` and SciBmad does not define it.
    using SciBmad
    haskey(ENV, "SCIBMAD_SOURCE") || error("set SCIBMAD_SOURCE to a SciBmad.jl clone at the commit of the build under test")
    nb = joinpath(ENV["SCIBMAD_SOURCE"], "examples", "python", "ags-spin-ramp.ipynb")
    isfile(nb) || error("notebook not found at $nb")
    uses = 0
    for (i, l) in enumerate(readlines(nb))
        if occursin("rotate_spins", l)
            global uses += 1
            println("notebook line $i names rotate_spins: ", first(strip(l), 160))
        elseif occursin("track_spin(", l)
            println("notebook line $i calls track_spin: ", first(strip(l), 160))
        end
    end
    println("notebook lines naming rotate_spins: ", uses)
    has = [s => isdefined(SciBmad, s) for s in (:rotate_spins, :rotate_spins!, :track_spin, :track_spin!)]
    println("defined in SciBmad: ", has)
    println("track_spin methods: ", methods(track_spin))
    println("expected: the example's call target exists")
    println(uses > 0 && !isdefined(SciBmad, :rotate_spins) ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

