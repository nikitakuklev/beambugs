---
title: "OPT-06: Summary slip factor etac omits the closed-orbit longitudinal-advance term"
hide:
  - toc
---

# OPT-06 — Summary slip factor `etac` omits the closed-orbit longitudinal-advance term

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P1 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SciBmad commit [`10ee7eb`](https://github.com/bmad-sim/SciBmad.jl/commit/10ee7ebb700e), committed 2026-12-30 |
| Issue | [[gh:https://github.com/bmad-sim/SciBmad.jl/issues/152]], filed from this evidence |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/153]], filed from this evidence<br>[[gh:https://github.com/bmad-sim/SciBmad.jl/pull/165]], fix<br>[[gh:https://github.com/bmad-sim/SciBmad.jl/pull/234]], fix |
| Source | [`julia/src/twiss/twiss.jl:1008`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss.jl#L1008)<br>[`twiss_operators.jl:808-821`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss_operators.jl#L808-L821)<br>[`twiss.jl:572`](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/julia/src/twiss/twiss.jl#L572)<br>[`bmad/code/momentum_compaction.f90:47-59`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/bmad/code/momentum_compaction.f90#L47-L59)<br>[`tao_evaluate_a_datum.f90:1718`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/tao/code/tao_evaluate_a_datum.f90#L1718)<br>[`:2771`](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/tao/code/tao_evaluate_a_datum.f90#L2771)<br>[`src/twiss/twiss.jl:750-751`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L750-L751)<br>[`twiss_operators.jl:624-696`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss_operators.jl#L624-L696)<br>[`twiss.jl:358`](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/src/twiss/twiss.jl#L358) |

For a coasting beam, the `twiss` slip factor `etac`, η = (1/T₀) dT/dδ (T the closed-orbit turn time, T₀ the reference turn time, δ the relative momentum offset), omits the velocity derivative of the closed orbit's longitudinal advance Δz₀ per turn, shifting `etac` by −Δz₀/(Cγ²) on momentum (C the reference length, γ the reference Lorentz factor). For 1 GeV/c protons in a 2 m ring of thin quadrupoles, two bends and a 2×10⁻⁴ rad kicker, Δz₀ = 0.2025 mm and `etac` (−0.3039) differs from tracked turn-time differences by −4.741×10⁻⁵, matching −Δz₀/(Cγ²) to 2.4×10⁻¹³. Lattices with zero closed-orbit z advance, such as a straight cell or an ideal on-momentum ring, give the expected `etac`, and momentum compaction `alphac` is unaffected.

Run `julia OPT-06.jl`.

??? example "Reproducer: OPT-06.jl"

    [Download OPT-06.jl](OPT-06.jl)

    ```julia
    # OPT-06: Summary slip factor `etac` omits the closed-orbit longitudinal-advance term
    #
    # For a coasting beam, the `twiss` slip factor `etac`, η = (1/T₀) dT/dδ (T the closed-orbit turn
    # time, T₀ the reference turn time, δ the relative momentum offset), omits the velocity derivative
    # of the closed orbit's longitudinal advance Δz₀ per turn, shifting `etac` by −Δz₀/(Cγ²) on
    # momentum (C the reference length, γ the reference Lorentz factor). For 1 GeV/c protons in a 2 m
    # ring of thin quadrupoles, two bends and a 2×10⁻⁴ rad kicker, Δz₀ = 0.2025 mm and `etac` (−0.3039)
    # differs from tracked turn-time differences by −4.741×10⁻⁵, matching −Δz₀/(Cγ²) to 2.4×10⁻¹³.
    # Lattices with zero closed-orbit z advance, such as a straight cell or an ideal on-momentum ring,
    # give the expected `etac`, and momentum compaction `alphac` is unaffected.
    #
    # The script runs coasting `twiss` (RF off) for 1 GeV/c protons on a straight cell of thin
    # quadrupoles and drifts and on a cell of thick quadrupoles and two bends, and compares `alphac` and
    # `etac` with Bmad's formulas η = −(M₅₆ + M₅,₁:₄·D₀)/C and α_p = η + 1/γ², evaluated from the
    # ForwardDiff one-turn Jacobian M of `track`, with the closed-orbit dispersion D₀ from (I − M₄)D₀ =
    # M[1:4,6]; in the straight cell, analytically α_p = 0 and η = −1/γ². It then adds a kicker to a
    # two-bend ring, so that the closed orbit advances in z, and compares `etac` with central
    # differences in δ of the tracked turn time along the closed orbit.
    using SciBmad, LinearAlgebra
    const FD = SciBmad.ForwardDiff
    num(x) = x isa AmplitudeDependentValue ? getterm(x) : x
    sp = Species("proton"); pc = 1e9
    mp = 938.27208943e6; γ2 = 1 + (pc / mp)^2   # proton rest energy [eV]; γ² = 1 + (βγ)²

    # α_p = (1/C) dC/dδ and η = (1/T) dT/dδ = α_p − 1/γ² when the closed orbit has zero z advance. Bmad:
    # R56_closed = M[5,6] + M[5,1:4]·D₀ with (I − M₄) D₀ = M[1:4,6], η = −R56_closed/C.
    function expected(bl, C)
        M = FD.jacobian(v -> vec(track(bl, v0 = reshape(v, 1, 6)).v[turn=1, particle=1]), zeros(6))
        D0 = (I - M[1:4, 1:4]) \ M[1:4, 6]
        η = -(M[5, 6] + dot(M[5, 1:4], D0)) / C
        return η, η + 1 / γ2
    end

    qf = Multipole(Kn1L = 0.8); qd = Multipole(Kn1L = -0.7); d = Drift(L = 1.0)
    straight = Beamline([qf, d, qd, d], species_ref = sp, pc_ref = pc)
    qf2 = Quadrupole(Kn1 = 0.36, L = 0.5); qd2 = Quadrupole(Kn1 = -0.36, L = 0.5); b = SBend(L = 1.2, angle = pi / 32); d2 = Drift(L = 0.1)
    bent = Beamline([qf2, d2, b, d2, qd2, d2, b, d2], species_ref = sp, pc_ref = pc)

    bad = false
    for (name, bl, C) in (("straight", straight, 2.0), ("bends", bent, 2 * 0.5 + 4 * 0.1 + 2 * 1.2))
        tw = twiss(bl, rf_on = false, cols = ["beta1"])
        η, αp = expected(bl, C)
        println(name, ": observed alphac=", num(tw.alphac), " etac=", num(tw.etac))
        println(name, ": expected alphac=", αp, " etac=", η, "  (1/γ²=", 1 / γ2, ", C=", tw.s[end], ")")
        global bad |= abs(num(tw.alphac) - αp) > 1e-9
    end
    println("analytic straight cell: alphac=0, etac=-1/γ²=", -1 / γ2)

    # A closed orbit that advances in z: thin quadrupoles, two bends and a 2e-4 rad kicker (C = 2 m).
    # twiss normalizes by the reference turn time (t_ref = T₀ = C/(β₀c)), so η = (1/T₀) dT/dδ. Along the
    # closed orbit at δ the turn time is T = T₀ − Δz/(βc), Δz the tracked z advance (Bmad z = −βcΔt), so
    # T/T₀ = 1 − Δz β₀/(C β(δ)); dropping the δ dependence of 1/β in the Δz₀ term changes η by Δz₀/(Cγ²).
    kring = Beamline([qf, SBend(L = 1.0, angle = pi / 16), qd, SBend(L = 1.0, angle = pi / 16), Multipole(Kn0L = 2e-4)],
                     species_ref = sp, pc_ref = pc)
    βd(δ) = (1 + δ) / sqrt((1 + δ)^2 + (mp / pc)^2)
    function turn_time(δ)
        co = find_closed_orbit(kring; v0 = [0.0 0 0 0 0 δ], rf_on = false).v0
        Δz = track(kring, v0 = co, rf_on = false).z[turn=1, particle=1] - co[5]
        return 1 - Δz * βd(0.0) / (2.0 * βd(δ)), Δz
    end
    h = 1e-4
    ηt = (8 * (turn_time(h)[1] - turn_time(-h)[1]) - (turn_time(2h)[1] - turn_time(-2h)[1])) / (12h)
    Δz0 = turn_time(0.0)[2]
    tk = twiss(kring, rf_on = false, cols = ["beta1"])
    println("kicker ring: Δz₀=", Δz0, " observed etac=", num(tk.etac), " expected (tracked turn time) etac=", ηt)
    println("kicker ring: observed - expected = ", num(tk.etac) - ηt, "   -Δz₀/(Cγ²) = ", -Δz0 / (2.0 * γ2))
    bad |= abs(num(tk.etac) - ηt) > 1e-9
    println(bad ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | SciBmad 0.6.0 (`62399f930847`), release sources, Julia 1.13.2, CPU, Float64 |

