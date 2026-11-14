---
title: "TRK-11: Sagan physics guide: edge kicks ×2, contradictory signs, ponderomotive H sign"
hide:
  - toc
---

# TRK-11 — Sagan physics guide: edge kicks ×2, contradictory signs, ponderomotive H sign

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-10-22 on SciBmad release [v0.6.0](https://github.com/bmad-sim/SciBmad.jl/tree/v0.6.0) (`62399f9`) |
| Status | **Fixed upstream**: not reproduced on 2026-11-13 with SciBmad release [v0.7.1](https://github.com/bmad-sim/SciBmad.jl/tree/v0.7.1) (`c751bca`) (head build) |
| Pull request | [[gh:https://github.com/bmad-sim/SciBmad.jl/pull/165]], fix |
| Source | [docs/src/sagancavity-physics.md:59–69](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-physics.md#L59-L69)<br>[docs/src/sagancavity-physics.md:73–81](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-physics.md#L73-L81)<br>[docs/src/sagancavity-physics.md:83–84](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-physics.md#L83-L84)<br>[docs/src/sagancavity-physics.md:159–164](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-physics.md#L159-L164)<br>[docs/src/sagancavity-physics.md:170–181](https://github.com/bmad-sim/SciBmad.jl/blob/ae9423d703b4e612ae66e9deb0546aa79f62a340/docs/src/sagancavity-physics.md#L170-L181)<br>[src/kernels/sagan_cavity.jl:252–279](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/sagan_cavity.jl#L252-L279)<br>[bmad/low_level/track_a_lcavity.f90:265–308](https://github.com/bmad-sim/bmad-ecosystem/blob/19b8afb46a400d12a53a92d616e02359b3b2b71f/bmad/low_level/track_a_lcavity.f90#L265-L308)<br>[src/kernels/sagan_cavity.jl:222–231](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/kernels/sagan_cavity.jl#L222-L231) |

The `SaganCavity` physics guide doubles the edge kicks, gives Hamiltonians whose signs contradict its own listed kicks, and calls the entrance of an accelerating cavity defocusing. Hamilton's equations, the implemented kernels and Bmad's edge model instead give half the guide's edge kick, a focusing entrance and a positive ponderomotive Hamiltonian, which generates the kernel's focusing kick. For a proton with reference momentum p₀c = 2mc², twice its rest energy, charge-weighted accelerating gradient qG = 1.000 MeV/m and horizontal offset 1.000 mm, the guide's entrance kick in normalized horizontal momentum is −5.329 × 10⁻⁷ instead of −2.664 × 10⁻⁷, and its edge Hamiltonian implies +5.329 × 10⁻⁷. The kernels agree with Bmad.

Run `julia TRK-11.jl`.

??? example "Reproducer: TRK-11.jl"

    [Download TRK-11.jl](TRK-11.jl)

    ```julia
    # TRK-11: Sagan physics guide: edge kicks ×2, contradictory signs, ponderomotive H sign
    #
    # The `SaganCavity` physics guide doubles the edge kicks, gives Hamiltonians whose signs contradict
    # its own listed kicks, and calls the entrance of an accelerating cavity defocusing. Hamilton's
    # equations, the implemented kernels and Bmad's edge model instead give half the guide's edge kick,
    # a focusing entrance and a positive ponderomotive Hamiltonian, which generates the kernel's
    # focusing kick. For a proton with reference momentum p₀c = 2mc², twice its rest energy,
    # charge-weighted accelerating gradient qG = 1.000 MeV/m and horizontal offset 1.000 mm, the guide's
    # entrance kick in normalized horizontal momentum is −5.329 × 10⁻⁷ instead of −2.664 × 10⁻⁷, and its
    # edge Hamiltonian implies +5.329 × 10⁻⁷. The kernels agree with Bmad.
    #
    # Setup: `SCIBMAD_SOURCE` set to a SciBmad.jl checkout of the commit under test; the script reads
    # the guide's equations and prose from its `docs/src/sagancavity-physics.md`.
    #
    # The script reads the guide's edge and ponderomotive Hamiltonians, its kick equations and its
    # statement on entrance focusing, and evaluates them for a proton with p₀c = 2mc² at horizontal
    # offset 1 mm with qG = 1 MeV/m on crest, applying Hamilton's equations to each Hamiltonian. It calls
    # the `SaganCavity` edge and ponderomotive kernels directly for the same particle and checks four
    # claims: the guide's edge kick against the kernel's, the sign of the edge Hamiltonian against the
    # guide's own kick, the focusing at the entrance, and the sign of the ponderomotive Hamiltonian
    # against the kernel's focusing kick. It prints `DEFECT REPRODUCED` when any of the four holds.
    using Printf
    haskey(ENV, "SCIBMAD_SOURCE") || error("set SCIBMAD_SOURCE to a SciBmad.jl checkout")
    const GUIDE_PATH = joinpath(ENV["SCIBMAD_SOURCE"], "docs", "src", "sagancavity-physics.md")
    isfile(GUIDE_PATH) || error("guide not found at $GUIDE_PATH")
    const GUIDE = read(GUIDE_PATH, String)

    # Displayed equation with MyST label `label`: the lines between ":label: <label>" and the closing fence.
    function equation(label)
        m = match(Regex(":label: " * label * raw"[ \t]*\n(.*?)\n```", "s"), GUIDE)
        m === nothing && error("equation $label not found in the guide")
        return m[1]
    end

    # `<lhs> = <sign> \frac{num}{den} …` in an equation: the sign for the upper and the lower choice of
    # ± or ∓, the leading integers' ratio num/den, and the matched line. `num` and `den` are substrings
    # the fraction must contain, so a reworded equation stops the run instead of being misread.
    const BRACES = raw"((?:[^{}]|\{[^{}]*\})*)"   # brace contents with one nesting level (\text{active})
    function term(eq, lhs; num, den)
        m = match(Regex(lhs * raw"\s*&?=\s*(\\pm|\\mp|-)?\s*\\frac\{" * BRACES * raw"\}\s*\{" * BRACES * raw"\}[^\n]*"), eq)
        m === nothing && error("no `$lhs = …\\frac{…}{…}` in the guide equation:\n$eq")
        occursin(num, m[2]) && occursin(den, m[3]) || error("unexpected form of $lhs in the guide: $(m.match)")
        lead(s) = (k = match(r"^\s*(\d+)", s); k === nothing ? 1 : parse(Int, k[1]))
        s = m[1]
        upper, lower = s == "\\pm" ? (1, -1) : s == "\\mp" ? (-1, 1) : s == "-" ? (-1, -1) : (1, 1)
        return (; upper, lower, factor = lead(m[2]) / lead(m[3]), text = replace(m.match, r"\s+" => " "))
    end

    function prose(r)
        m = match(r, GUIDE)
        m === nothing && error("statement $r not found in the guide")
        return m[1]
    end

    Hf = term(equation("eq:Hf"), "H_f"; num = "q", den = "P_0 c")
    Kx = term(equation("eq:edgekick"), raw"\\Delta p_x"; num = "q", den = "P_0 c")
    Hp = term(equation("eq:Hp"), "H_p"; num = "q^2 G^2", den = "P_0^2 c^2 (1 + p_z)")
    Px = term(equation("eq:pond"), raw"\\Delta p_x"; num = "q^2 G^2", den = "P_0^2 c^2 (1 + p_z)")
    Hf.upper != Hf.lower || error("the guide's H_f carries no ± that distinguishes the two edges")
    Hp.upper == Hp.lower || error("the guide's H_p carries a ±")
    # The guide names the sign of H_f that applies at the entrance; its kick equations order ± and ∓ the
    # same way, so the kick's entrance sign is the one in the same (upper or lower) position.
    Hf_entrance = prose(r"the\s+(plus|minus)\s+sign\s+applies\s+at\s+the\s+entrance") == "plus" ? 1 : -1
    upper_at_entrance = Hf.upper == Hf_entrance
    Kx_entrance = upper_at_entrance ? Kx.upper : Kx.lower
    entrance_word = prose(r"entrance\s+kick\s+will\s+be\s+(focusing|defocusing)")
    println("guide H_f:           ", Hf.text, "  (", Hf_entrance > 0 ? "plus" : "minus", " sign at the entrance)")
    println("guide edge kick:     ", Kx.text)
    println("guide entrance:      \"entrance kick will be ", entrance_word, "\"")
    println("guide H_p:           ", Hp.text)
    println("guide ponderomotive: ", Px.text)

    using SciBmad
    const BT = SciBmad.BeamTracking

    sp = Species("proton"); M = massof(sp); P0c = 2M
    qG = 1e6; x = 1e-3; Lc = 0.1                    # eV/m, m, m
    # The kernel's RF phase is ω(t_phi0 + t_ref − z/(βc)) = 0 for t_phi0 = t_ref = z = 0: crest, cos φ = 1,
    # where the energy kick qκV cos φ/N accelerates.
    cosphi = 1.0
    b = Bunch([x 0.0 0.0 0.0 0.0 0.0], species = sp, p_over_q_ref = P0c / C_LIGHT)
    BT.sagan_cavity_fringe!(1, b.coords, 0.0, qG, 2pi * 1e8, 0.0, 0.0, M, P0c, +1)   # edge = +1: entrance
    dpx_kernel = b.v[1, 2]
    # Guide at the entrance: H_f = s_H f_H qG cos φ (x² + y²)/P0c and Δpx = s_K f_K qG cos φ x/P0c, with s
    # the entrance sign and f the numeric factor read above. Hamilton's equations across the thin edge give
    # Δpx = −∂H_f/∂x = −2 s_H f_H qG cos φ x/P0c.
    dpx_guide = Kx_entrance * Kx.factor * qG * cosphi * x / P0c
    dpx_Hf = -2 * Hf_entrance * Hf.factor * qG * cosphi * x / P0c

    b2 = Bunch([x 0.0 0.0 0.0 0.0 0.0], species = sp, p_over_q_ref = P0c / C_LIGHT)
    BT.rf_pondermotive_kick!(1, b2.coords, qG, 0.0, M, P0c, Lc)
    dpx_pk = b2.v[1, 2]
    # The guide's κ_n·L/N factor is the length the kernel receives (Lc), and p_z = 0. Then H_p =
    # s_P f_P qG² Lc (x² + y²)/P0c², so −∂H_p/∂x = −2 s_P f_P qG² Lc x/P0c², and the guide's listed kick is
    # Δpx = s f qG² Lc x/P0c².
    dpx_Hp = -2 * Hp.upper * Hp.factor * qG^2 * Lc * x / P0c^2
    dpx_pguide = Px.upper * Px.factor * qG^2 * Lc * x / P0c^2

    e(v) = @sprintf("%+.3e", v)
    verdict(bad) = bad ? "mismatch" : "consistent"
    rel(a, b) = abs(a - b) <= 1e-12 * abs(b)
    claims = Bool[]

    bad = !rel(dpx_guide, dpx_kernel)
    push!(claims, bad)
    println("edge-kick factor: guide entrance Δpx = ", e(dpx_guide), ", kernel Δpx = ", e(dpx_kernel),
            @sprintf(", ratio %.3f", dpx_guide / dpx_kernel), "; expected ratio 1, the guide describing the kernel: ",
            verdict(bad))
    bad = sign(dpx_Hf) != sign(dpx_guide)
    push!(claims, bad)
    println("edge Hamiltonian sign: −∂H_f/∂x from the guide's H_f = ", e(dpx_Hf), ", guide kick = ", e(dpx_guide),
            "; expected the same sign, Hamilton's equations generating the kick from H_f: ", verdict(bad))
    kernel_word = dpx_kernel * x < 0 ? "focusing" : "defocusing"
    bad = entrance_word != kernel_word
    push!(claims, bad)
    println("entrance focusing: kernel Δpx·x ", dpx_kernel * x < 0 ? "< 0" : ">= 0", " (", kernel_word,
            ") on the accelerating crest; guide says ", entrance_word, "; expected ", kernel_word, ": ", verdict(bad))
    bad = sign(dpx_Hp) != sign(dpx_pk)
    push!(claims, bad)
    println("ponderomotive Hamiltonian sign: −∂H_p/∂x from the guide's H_p = ", e(dpx_Hp), ", kernel Δpx = ",
            e(dpx_pk), ", guide kick = ", e(dpx_pguide), "; expected the kernel's sign, ",
            dpx_pk * x < 0 ? "focusing" : "defocusing", ": ", verdict(bad))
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

