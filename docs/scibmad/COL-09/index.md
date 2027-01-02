---
title: "COL-09: AGS spin-ramp example omits 1/(2π) from the crossing-rate factor"
hide:
  - toc
---

# COL-09 — AGS spin-ramp example omits 1/(2π) from the crossing-rate factor

| | |
|---|---|
| Code | [SciBmad](../index.md) · Collective effects and spin |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SciBmad commit [`10ee7eb`](https://github.com/bmad-sim/SciBmad.jl/commit/10ee7ebb700e), committed 2026-12-30 |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/165]], fix |
| Source | [`SciBmad.jl/examples/julia/ags-spin-ramp.ipynb:560`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L560)<br>[`723-724`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L723-L724)<br>[`ags-spin-ramp.ipynb:228`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L228)<br>[`ags-spin-ramp.ipynb:292`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L292)<br>[`ags-spin-ramp.ipynb:319`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L319)<br>[`ags-spin-ramp.ipynb:390`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L390)<br>[`ags-spin-ramp.ipynb:560`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L560)<br>[`ags-spin-ramp.ipynb:723-724`](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/examples/julia/ags-spin-ramp.ipynb#L723-L724) |

The Julia AGS spin-ramp example notebook omits a factor 1/(2π) from the resonance-crossing rate, so the resonance strength it infers is wrong. The notebook defines the Froissart–Stora crossing rate α as the change in spin tune Gγ (anomaly times Lorentz factor) per turn divided by 2π, and inverting the Froissart–Stora formula for synthetic data establishes the expected strength. For a spin-tune ramp of 2.000 over 1000 turns, α is taken as 0.002000 instead of 0.0003183, and synthetic data with resonance strength 0.01000 yield 0.02507. Tracking is unaffected, but readers reusing the α axis or the inferred strength inherit factors of 6.283 and 2.507, respectively.

Run `julia COL-09.jl`.

??? example "Reproducer: COL-09.jl"

    [Download COL-09.jl](COL-09.jl)

    ```julia
    # COL-09: AGS spin-ramp example omits 1/(2π) from the crossing-rate factor
    #
    # The Julia AGS spin-ramp example notebook omits a factor 1/(2π) from the resonance-crossing rate,
    # so the resonance strength it infers is wrong. The notebook defines the Froissart–Stora crossing
    # rate α as the change in spin tune Gγ (anomaly times Lorentz factor) per turn divided by 2π, and
    # inverting the Froissart–Stora formula for synthetic data establishes the expected strength. For a
    # spin-tune ramp of 2.000 over 1000 turns, α is taken as 0.002000 instead of 0.0003183, and
    # synthetic data with resonance strength 0.01000 yield 0.02507. Tracking is unaffected, but readers
    # reusing the α axis or the inferred strength inherit factors of 6.283 and 2.507, respectively.
    #
    # Setup: `SCIBMAD_SOURCE` set to a clone of bmad-sim/SciBmad.jl; the script reads the example
    # notebook from the clone, because the installed Julia package does not ship the examples.
    #
    # The script checks that the notebook's crossing-rate definition, resonance-strength line and α axis
    # are present verbatim and evaluates their arithmetic against the notebook's own definition of α.
    # It synthesizes a final vertical polarization from a known resonance strength with the
    # Froissart–Stora formula and recovers the strength with the notebook's formula. It also reports
    # whether the notebook's time axis labels saved turn k with time k·T_rev.
    haskey(ENV, "SCIBMAD_SOURCE") || error("set SCIBMAD_SOURCE to a SciBmad.jl checkout (the build under test)")
    nb = read(joinpath(ENV["SCIBMAD_SOURCE"], "examples", "julia", "ags-spin-ramp.ipynb"), String)
    # Notebook lines (in the .ipynb JSON):
    #   alpha = (change in G*gamma per turn)/(2 pi)            (Froissart-Stora convention, markdown)
    #   ring.E_ref = E_start + dE_dt*Time(), dE_dt = (E_end-E_start)/(1000 trev): dGgamma = 2 in 1000 turns
    #   epsilon = sqrt(2*(2/1000)/pi*log(2/(1+s_y[end])))      (uses alpha = 2/1000)
    #   scatter!(2 ./ turns, final_s_y)                         (the alpha axis is 2/N)
    lines = ["ring.E_ref = E_start + dE_dt*Time();", "epsilon = sqrt(2*(2/1000)/pi*log(2/(1+s_y[end])))",
             "scatter!(2 ./ turns, final_s_y)", "\\\\alpha = (\\\\text{Change in \$G\\\\gamma\$ per turn})/(2\\\\pi)"]
    for l in lines
        println("present in notebook: ", occursin(l, nb), "  ", l)
    end
    # Time axis: saved turn k (save_every_n_turns = 1) is at t = k*trev. SciBmad 0.6 divided by 10000.
    println("time axis T = approx_rev_time .* (0:1000) (turn k at k*trev): ", occursin("T = approx_rev_time .* (0:1000);", nb),
            "   divided by 10000: ", occursin("T = approx_rev_time .* (0:1000) ./ 10000;", nb))

    alpha_def = (2 / 1000) / (2pi)             # notebook's own definition: dGgamma = 2 over 1000 turns
    alpha_used = 2 / 1000
    println("alpha by definition = ", alpha_def, "   alpha used = ", alpha_used, "   ratio = ", alpha_used / alpha_def)
    # Froissart-Stora: S_y = 2 exp(-pi eps^2 / (2 alpha)) - 1. Synthesize S_y from a known eps:
    eps_true = 0.01
    Sy = 2exp(-pi * eps_true^2 / (2alpha_def)) - 1
    eps_nb = sqrt(2 * (2 / 1000) / pi * log(2 / (1 + Sy)))
    println("eps recovered by the notebook formula = ", eps_nb, "   true eps = ", eps_true,
            "   ratio = ", eps_nb / eps_true, "   sqrt(2 pi) = ", sqrt(2pi))
    ok = all(l -> occursin(l, nb), lines) && abs(eps_nb / eps_true - 1) > 0.1
    println(ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), source, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), source, Julia 1.13.2, CPU, Float64, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), source, Julia 1.13.2, CPU, Float64, serial |

