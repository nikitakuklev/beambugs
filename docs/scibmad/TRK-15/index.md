---
title: "TRK-15: SciBmadStandard docstring names a nonexistent Yoshida integrator"
hide:
  - toc
---

# TRK-15 — `SciBmadStandard` docstring names a nonexistent `Yoshida` integrator

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-22 on BeamTracking release [v0.8.7](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.8.7) (`65e343f`) |
| Status | **Fixed upstream**: not reproduced on 2026-12-05 with Beamlines release [v0.14.1](https://github.com/bmad-sim/Beamlines.jl/tree/v0.14.1) (`5b90c01`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/Beamlines.jl/pull/198]], fix |
| Source | [src/element.jl:250–256](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/element.jl#L250-L256)<br>[ext/BeamTrackingBeamlinesExt/scibmadstandard_bl.jl:1–32](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/ext/BeamTrackingBeamlinesExt/scibmadstandard_bl.jl#L1-L32) |

The docstring of the default tracking method `SciBmadStandard` says that elements without an exact map use "the symplectic integrator `Yoshida(order=4, num_steps=1)`". No `Yoshida` type exists in SciBmad, Beamlines or BeamTracking, and no tracking method has a `num_steps` field. The default method maps to `Symplectic` with keyword `n_steps`, at order 2 for exact bodies and order 4 otherwise. A user who copies the documented method gets an `UndefVarError`; tracking itself is unaffected.

Run `julia TRK-15.jl`.

??? example "Reproducer: TRK-15.jl"

    [Download TRK-15.jl](TRK-15.jl)

    ```julia
    # TRK-15: `SciBmadStandard` docstring names a nonexistent `Yoshida` integrator
    #
    # The docstring of the default tracking method `SciBmadStandard` says that elements without an exact
    # map use "the symplectic integrator `Yoshida(order=4, num_steps=1)`". No `Yoshida` type exists in
    # SciBmad, Beamlines or BeamTracking, and no tracking method has a `num_steps` field. The default
    # method maps to `Symplectic` with keyword `n_steps`, at order 2 for exact bodies and order 4
    # otherwise. A user who copies the documented method gets an `UndefVarError`; tracking itself is
    # unaffected.
    #
    # The script reads the `SciBmadStandard` docstring of the loaded Beamlines and checks whether
    # `Yoshida` is defined in SciBmad, Beamlines or BeamTracking. It reports the defect while the
    # docstring names `Yoshida` and no such name is defined, so its verdict reflects the build it runs on.
    # Beamlines 0.12 removed `SciBmadStandard` and `Symplectic`; the script then reads the docstrings of
    # every tracking method Beamlines defines and reports any that names a `Yoshida(...)` call.
    using SciBmad
    const BL = SciBmad.Beamlines
    const BT = SciBmad.BeamTracking

    const METHODS = (:SciBmadStandard, :Symplectic, :DriftKick, :MatrixKick, :BendKick, :SolenoidKick,
                     :Implicit, :Exact, :SaganCavity, :RK4)
    docof(n) = replace(string(Core.eval(@__MODULE__, :(@doc BL.$n))), r"\s+" => " ")
    present = [n for n in METHODS if isdefined(BL, n)]
    println("tracking methods defined in Beamlines: ", join(present, ", "))
    println("SciBmadStandard defined: ", isdefined(BL, :SciBmadStandard))
    doc_yoshida = isdefined(BL, :SciBmadStandard) && occursin("Yoshida(order=4, num_steps=1)", docof(:SciBmadStandard))
    println("SciBmadStandard docstring names Yoshida(order=4, num_steps=1): ", doc_yoshida)
    calls = [n for n in present if occursin(r"Yoshida\(", docof(n))]
    println("tracking-method docstrings naming a Yoshida(...) call: ", isempty(calls) ? "none" : join(calls, ", "))
    # Control that the docstrings are read: the symplectic methods describe their `opt_scheme = false`
    # integrator as "the standard Yoshida scheme", a scheme name, not a binding.
    isdefined(BL, :DriftKick) && println("control: DriftKick docstring mentions the Yoshida scheme: ", occursin("Yoshida scheme", docof(:DriftKick)))
    defined = isdefined(SciBmad, :Yoshida) || isdefined(BL, :Yoshida) || isdefined(BT, :Yoshida)
    println("Yoshida defined in SciBmad, Beamlines or BeamTracking: ", defined)
    println((doc_yoshida || !isempty(calls)) && !defined ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | BeamTracking 0.8.7 (`65e343f9afda`), release sources, Julia 1.13.2, CPU, Float64 |

