---
title: "LAT-29: track(...; species) rejects a species whose charge sign differs from the reference species"
hide:
  - toc
---

# LAT-29 — `track(...; species)` rejects a species whose charge sign differs from the reference species

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on SciBmad commit [`10ee7eb`](https://github.com/bmad-sim/SciBmad.jl/commit/10ee7ebb700e), committed 2026-12-30 |
| Source | [julia/src/track.jl:395–403](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/track.jl#L395-L403)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:49–65](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L49-L65)<br>[julia/src/track.jl:320–321](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/src/track.jl#L320-L321)<br>[docs/src/track.md:369–389](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/track.md#L369-L389)<br>[AGENTS.md:414–415](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/AGENTS.md#L414-L415)<br>[julia/test/runtests.jl:376–382](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/julia/test/runtests.jl#L376-L382) |

Calling `track` with the `species` keyword for a particle whose charge sign differs from the beamline's reference species, such as a positron in an electron line, raises "bunch.p_over_q_ref = … has the wrong sign for species …" before the first element. The keyword is documented to track any species as a `Bunch` of that species would be tracked, and the tracking guide gives a positron in an electron ring as an example. Passing such a `Bunch` instead works: the particle reaches the analytic endpoint of a 0.7500 m drift, and a vertical kicker deflects electrons and positrons by +3.000×10⁻⁴ and −3.000×10⁻⁴. Particles whose charge has the reference sign, such as a muon in an electron line, are unaffected.

Run `julia LAT-29.jl`.

??? example "Reproducer: LAT-29.jl"

    [Download LAT-29.jl](LAT-29.jl)

    ```julia
    # LAT-29: `track(...; species)` rejects a species whose charge sign differs from the reference species
    #
    # Calling `track` with the `species` keyword for a particle whose charge sign differs from the
    # beamline's reference species, such as a positron in an electron line, raises "bunch.p_over_q_ref =
    # … has the wrong sign for species …" before the first element. The keyword is documented to track
    # any species as a `Bunch` of that species would be tracked, and the tracking guide gives a positron
    # in an electron ring as an example. Passing such a `Bunch` instead works: the particle reaches the
    # analytic endpoint of a 0.7500 m drift, and a vertical kicker deflects electrons and positrons by
    # +3.000×10⁻⁴ and −3.000×10⁻⁴. Particles whose charge has the reference sign, such as a muon in an
    # electron line, are unaffected.
    #
    # The script tracks one particle through a 0.7500 m drift in lines whose reference species is the
    # electron or the proton, giving the particle species to `track` once with the `species` keyword and
    # once as an explicit `Bunch`. It compares each surviving particle with the analytic drift endpoint
    # and the two routes with each other, for opposite-sign pairs (positron and ⁴He²⁺ in an electron line,
    # electron in a proton line) and same-sign controls (muon in an electron line, ⁴He²⁺ in a proton
    # line). A vertical kicker tracked with explicit electron and positron bunches checks that the
    # explicit route applies the particle's own charge.
    using SciBmad, Printf

    const Ld = 0.75                                  # drift length [m]
    const v_in = [0.001 0.012 -0.002 -0.016 0.0 0.0]  # x px y py z pz

    function attempt(f)
        try
            return f()
        catch err
            return String(first(split(sprint(showerror, err), '\n')))
        end
    end

    function main()
        println("SciBmad ", pkgversion(SciBmad), ", BeamTracking ", pkgversion(SciBmad.BeamTracking),
                ", Beamlines ", pkgversion(SciBmad.Beamlines), ", Julia ", VERSION)
        # Field-free drift: x and y advance by Ld·p/ps with ps = √((1+δ)² − px² − py²).
        ps = sqrt(1 - v_in[2]^2 - v_in[4]^2)
        x_exp, y_exp = v_in[1] + Ld * v_in[2] / ps, v_in[3] + Ld * v_in[4] / ps
        keyword_fails = true
        explicit_ok = true
        controls_ok = true
        for (ref, particle) in (("electron", "positron"), ("electron", "#4He+2"), ("proton", "electron"),
                                ("electron", "muon"), ("proton", "#4He+2"))
            bl = Beamline([Drift(L=Ld)]; species_ref=Species(ref), pc_ref=1.2e9)
            s = Species(particle)
            opposite = sign(chargeof(s)) != sign(chargeof(bl.species_ref))
            kw = attempt(() -> track(bl; v0=copy(v_in), species=s, verbose=false).v[turn=1])
            ex = attempt(() -> track(bl; bunch=Bunch(copy(v_in); species=s), verbose=false).v[turn=1])
            for (route, r) in (("species keyword", kw), ("explicit Bunch", ex))
                if r isa String
                    @printf("%s in %s line, %s: ERROR %s\n", particle, ref, route, r)
                else
                    @printf("%s in %s line, %s: x observed %.12e expected %.12e, y observed %.12e expected %.12e\n",
                            particle, ref, route, r[1, 1], x_exp, r[1, 3], y_exp)
                end
            end
            ex_good = !(ex isa String) && abs(ex[1, 1] - x_exp) < 5e-15 && abs(ex[1, 3] - y_exp) < 5e-15
            if opposite
                keyword_fails &= kw isa String && occursin("has the wrong sign for species", kw)
                explicit_ok &= ex_good
            else
                # Same sign: the two routes agree bit for bit, as the keyword's contract states.
                controls_ok &= ex_good && !(kw isa String) && isequal(kw, ex)
            end
        end

        # The explicit route applies the particle's own charge: a fixed vertical kick reverses sign.
        bl = Beamline([Kicker(Ks0L=3e-4)]; species_ref=Species("electron"), pc_ref=1.2e9)
        py(name) = only(track(bl; bunch=Bunch(zeros(1, 6); species=Species(name)), verbose=false).py[turn=1])
        pye, pyp = py("electron"), py("positron")
        @printf("CONTROL kicker Ks0L=3e-4, explicit Bunch: electron py %+.4e, positron py %+.4e\n", pye, pyp)
        controls_ok &= abs(pye) ≈ 3e-4 && pye ≈ -pyp

        println(keyword_fails && explicit_ok && controls_ok ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | SciBmad 0.9.1 (`b93a92230a99`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | SciBmad 0.9.1 (`b93a92230a99`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

