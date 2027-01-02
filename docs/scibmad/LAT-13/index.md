---
title: "LAT-13: Bunch docstring gives a three-argument callback; tracking calls nine"
hide:
  - toc
---

# LAT-13 — `Bunch` docstring gives a three-argument callback; tracking calls nine

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-22 on BeamTracking release [v0.8.7](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.8.7) (`65e343f`) |
| Status | **Fixed upstream**: not reproduced on 2027-01-02 with BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/370]], fix |
| Source | [`BeamTracking.jl/src/types.jl:80-86`](https://github.com/bmad-sim/BeamTracking.jl/blob/d8e45fdc25dbebf4be8195e69be04df13d7383b1/src/types.jl#L80-L86)<br>[`BeamTracking.jl/src/callbacks.jl:61`](https://github.com/bmad-sim/BeamTracking.jl/blob/d8e45fdc25dbebf4be8195e69be04df13d7383b1/src/callbacks.jl#L61)<br>[`SciBmad.jl/docs/src/track.md:155-177`](https://github.com/bmad-sim/SciBmad.jl/blob/5f0fb83ac8899c1e26d4522ccc8e54c59633307f/docs/src/track.md#L155-L177) |

The `Bunch` docstring tells users to write a tracking callback as `callback(coords, ds_step, g)`, but tracking calls each callback with nine arguments, `(i, coords, cur_s, cur_t_ref, cur_beta_gamma_ref, last_ds_step, last_g, transforms_out!, transforms_in!)`. The call site and the narrative tracking documentation agree on the nine-argument form. A callback written to the docstring raises a `MethodError` at its first call, while a nine-argument callback runs. The failure is loud.

Run `julia LAT-13.jl`.

??? example "Reproducer: LAT-13.jl"

    [Download LAT-13.jl](LAT-13.jl)

    ```julia
    # LAT-13: `Bunch` docstring gives a three-argument callback; tracking calls nine
    #
    # The `Bunch` docstring tells users to write a tracking callback as `callback(coords, ds_step, g)`,
    # but tracking calls each callback with nine arguments, `(i, coords, cur_s, cur_t_ref,
    # cur_beta_gamma_ref, last_ds_step, last_g, transforms_out!, transforms_in!)`. The call site and the
    # narrative tracking documentation agree on the nine-argument form. A callback written to the
    # docstring raises a `MethodError` at its first call, while a nine-argument callback runs. The
    # failure is loud.
    #
    # The script reads the `Bunch` docstring of the loaded package and tracks an electron through a 1 m
    # drift once with a callback of the docstring's three-argument form and once with a callback of the
    # form the tracking call site uses. It reports the defect only while the docstring prescribes the
    # three-argument form, that callback fails and the call-site form runs, so its verdict reflects the
    # build it runs on.
    using Beamlines, BeamTracking, AtomicAndPhysicalConstants
    const BT = BeamTracking
    const THREE = "callback(coords::Coords, ds_step, g)"
    const NINE = "callback(i, coords, cur_s, cur_t_ref, cur_beta_gamma_ref, last_ds_step, last_g, transforms_out!, transforms_in!)"
    const TRACKPOINT = "callback(i, coords, p::TrackPoint)"
    doc = replace(string(@doc BT.Bunch), r"\s+" => " ")
    doc_three = occursin(THREE, doc)
    println("Bunch docstring of the loaded BeamTracking: prescribes three-argument (coords, ds_step, g) form = ", doc_three,
            ", nine-argument form = ", occursin(NINE, doc), ", (i, coords, p::TrackPoint) form = ", occursin(TRACKPOINT, doc))
    bl = Beamline([Drift(L=1.0)], species_ref=Species("electron"), E_ref=1e9)
    v0 = [1e-3 0 0 0 0 0]
    runcb(cb) = try
        BT.track!(BT.Bunch(copy(v0); species=bl.species_ref, p_over_q_ref=bl.p_over_q_ref, callbacks=(cb,)), bl); "ran"
    catch e
        "ERROR: " * first(split(sprint(showerror, e; context=:limit => true), '\n'))
    end
    doc_cb = (coords::BT.Coords, ds_step, g) -> nothing
    r3 = runcb(doc_cb)
    println("docstring-form callback (coords::Coords, ds_step, g): ", r3)
    # The call site passes nine positional arguments up to BeamTracking 0.8 and (i, coords, p::TrackPoint) from 0.9 on.
    n = Ref(0)
    site_cb = isdefined(BT, :TrackPoint) ? (i, coords, p::BT.TrackPoint) -> (n[] += 1; nothing) :
                                           (i, coords, s, t, bg, ds, g, tout!, tin!) -> (n[] += 1; nothing)
    r_site = runcb(site_cb)
    println("call-site-form callback ", isdefined(BT, :TrackPoint) ? TRACKPOINT : NINE, ": ", r_site, ", called ", n[], " time(s)")
    println("expected (per docstring): the callback of the documented form runs")
    println(doc_three && startswith(r3, "ERROR") && n[] > 0 ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), SciBmad 0.6.0 release packages, Julia 1.13.2, CPU |

