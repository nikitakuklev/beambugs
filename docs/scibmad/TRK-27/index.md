---
title: "TRK-27: SaganCavity ignores fringe_at and always applies both RF edge kicks"
hide:
  - toc
---

# TRK-27 — `SaganCavity` ignores `fringe_at` and always applies both RF edge kicks

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-05 on BeamTracking release [v0.10.4](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.10.4) (`6a11a33`) |
| Issue | [[gh:https://github.com/bmad-sim/BeamTracking.jl/issues/388]] |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/394]], fix |
| Source | [ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:229–258](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L229-L258)<br>[src/kernels/sagan_cavity.jl:89–90](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/sagan_cavity.jl#L89-L90)<br>[:143–144](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/sagan_cavity.jl#L143-L144)<br>[src/kernels/sagan_cavity.jl:304–309](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/src/kernels/sagan_cavity.jl#L304-L309)<br>[ext/BeamTrackingBeamlinesExt/symplectic_bl.jl:2–36](https://github.com/bmad-sim/BeamTracking.jl/blob/6a11a33f1d0050f9ba210a437b80462d80e4486a/ext/BeamTrackingBeamlinesExt/symplectic_bl.jl#L2-L36)<br>[src/universal.jl:3–8](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/universal.jl#L3-L8)<br>[:18](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/universal.jl#L18)<br>[:123](https://github.com/bmad-sim/Beamlines.jl/blob/5b90c01a93a2bc213c035777b376a5094cd10b87/src/universal.jl#L123)<br>[docs/src/sagancavity-physics.md:55–84](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/sagancavity-physics.md#L55-L84)<br>[docs/src/sagancavity-tracking.md](https://github.com/bmad-sim/SciBmad.jl/blob/b93a92230a99f35bb004cd3340a1d6e4393619c7/docs/src/sagancavity-tracking.md#L1-L58) |

Setting `fringe_at` on an `RFCavity` tracked with `SaganCavity` has no effect: `NoEnd`, `EntranceEnd` and `ExitEnd` give bitwise the same coordinates as the default `BothEnds`, so both RF edge kicks are always applied. `fringe_at` selects which element ends include fringe fields, and a one-cell calculation of the documented Sagan edge kicks at only the requested ends gives the expected values. For a 40.00 MeV/c positron 3.000 mm off axis in a 0.5000 m, 8.000 MV, 500.0 MHz on-crest cavity, the exit normalized momentum pₓ is −5.455×10⁻⁵ for every setting instead of 0 for `NoEnd`, −6.000×10⁻⁴ for `EntranceEnd` and +6.000×10⁻⁴ for `ExitEnd`. A cavity with zero active length has no edge kicks and is unaffected.

Run `julia TRK-27.jl`.

??? example "Reproducer: TRK-27.jl"

    [Download TRK-27.jl](TRK-27.jl)

    ```julia
    # TRK-27: `SaganCavity` ignores `fringe_at` and always applies both RF edge kicks
    #
    # Setting `fringe_at` on an `RFCavity` tracked with `SaganCavity` has no effect: `NoEnd`,
    # `EntranceEnd` and `ExitEnd` give bitwise the same coordinates as the default `BothEnds`, so both
    # RF edge kicks are always applied. `fringe_at` selects which element ends include fringe fields,
    # and a one-cell calculation of the documented Sagan edge kicks at only the requested ends gives the
    # expected values. For a 40.00 MeV/c positron 3.000 mm off axis in a 0.5000 m, 8.000 MV, 500.0 MHz
    # on-crest cavity, the exit normalized momentum pₓ is −5.455×10⁻⁵ for every setting instead of 0 for
    # `NoEnd`, −6.000×10⁻⁴ for `EntranceEnd` and +6.000×10⁻⁴ for `ExitEnd`. A cavity with zero active
    # length has no edge kicks and is unaffected.
    #
    # The script tracks a positron 3.000 mm off axis through a one-cell traveling-wave cavity with
    # L = L_active = 0.5000 m under `SaganCavity` for each of the four `fringe_at` settings, compares the
    # outputs bit for bit with `BothEnds`, and compares the exit x and pₓ with an independent one-cell
    # calculation that applies only the requested edge kicks. Controls: `BothEnds` agrees with that
    # calculation, a standing-wave single-kick cavity is equally insensitive to the setting, a cavity
    # with zero active length gives pₓ = 0, and a `DriftKick` cavity with a quadrupole component gives
    # four distinct results.
    using SciBmad, Printf
    using SciBmad: BeamTracking

    const sp = Species("positron")
    const p0c = 40e6             # reference momentum times c [eV]
    const mc2 = massof(sp)       # [eV]
    const volt = 8e6             # [V]; the positron charge is +1
    const f = 500e6              # [Hz]
    const L = 0.5                # [m]
    const c_light = 299792458.0  # [m/s]
    const v_in = [0.003, 0.0, 0.0, 0.0, 0.0, 0.0]
    const settings = ((Fringe.BothEnds, true, true), (Fringe.NoEnd, false, false),
                      (Fringe.EntranceEnd, true, false), (Fringe.ExitEnd, false, true))

    # On crest, with a fixed reference momentum (dE_ref = 0). The Branch's first line carries the
    # reference; the cavity line inherits it.
    function exit_coords(tm, setting; kwargs...)
        cav = RFCavity(; L, voltage=volt, rf_frequency=f, zero_phase=PhaseRef.Accelerating, phi0=0.0,
                       dE_ref=0.0, fringe_at=setting, tracking_method=tm, kwargs...)
        bl = Branch([Marker(species_ref=sp, pc_ref=p0c), cav]).beamlines[2]
        @assert only(bl.line).fringe_at == setting
        b = Bunch(reshape(copy(v_in), 1, 6); species=sp, p_over_q_ref=bl.p_over_q_ref)
        BeamTracking.track!(b, bl)   # track! is not exported by SciBmad
        @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
        return vec(copy(b.coords.v))
    end

    # One-cell Sagan model with the requested edges (SciBmad docs/src/sagancavity-physics.md). The edge
    # field E_r = −(r/2)∂E_s/∂s gives Δpₓ = −σ qG cos φ x/(2P₀c), gradient G = V/L_active, σ = +1 at the
    # entrance and −1 at the exit. On crest the entrance kick changes no energy; the body's half-voltage
    # energy fixes the speed through the cell, so x drifts by L·Pₓ/P_s and the exit edge is reached
    # with the phase slip of that flight time.
    function one_cell(entrance, exit)
        g = volt / (2L * p0c)
        x = v_in[1]
        px_in = entrance ? -g * x : 0.0
        E0 = hypot(p0c, mc2)
        Emid = E0 + volt / 2
        ps = sqrt(Emid^2 - mc2^2 - (px_in * p0c)^2)
        x_out = x + L * px_in * p0c / ps
        slip = L * (Emid / ps - E0 / p0c)
        phase = 2pi * f * slip / c_light
        return x_out, px_in + (exit ? g * cos(phase) * x_out : 0.0)
    end

    samebits(a, b) = reinterpret(UInt64, a) == reinterpret(UInt64, b)

    function main()
        println("SciBmad ", pkgversion(SciBmad), ", BeamTracking ", pkgversion(BeamTracking),
                ", Beamlines ", pkgversion(SciBmad.Beamlines), ", Julia ", VERSION)
        sagan = SaganCavity(n_cells=1, L_active=L)
        both = exit_coords(sagan, Fringe.BothEnds; traveling_wave=true)
        identical = true
        matches = Bool[]
        for (setting, entrance, exit) in settings
            v = exit_coords(sagan, setting; traveling_wave=true)
            identical &= samebits(v, both)
            x_exp, px_exp = one_cell(entrance, exit)
            push!(matches, isapprox(v[2], px_exp; rtol=1e-9, atol=1e-15) && isapprox(v[1], x_exp; rtol=1e-9))
            @printf("SaganCavity fringe_at=%-11s: x observed %.4e expected %.4e [m]; px observed %+.4e expected %+.4e; bitwise equal to BothEnds = %s\n",
                    string(setting), v[1], x_exp, v[2], px_exp, samebits(v, both))
        end

        # Controls. Standing wave, one central kick, finite active length: also insensitive.
        standing = [exit_coords(SaganCavity(n_cells=0, L_active=0.3), s; traveling_wave=false) for (s, _, _) in settings]
        standing_same = all(v -> samebits(v, first(standing)), standing)
        @printf("CONTROL SaganCavity standing wave n_cells=0 L_active=0.3 m: all four bitwise equal = %s, px %+.4e\n",
                standing_same, first(standing)[2])
        # Zero active length: the documented model applies no edge kicks, so px stays 0 for every setting.
        zero_active = [exit_coords(SaganCavity(n_cells=0, L_active=0.0), s; traveling_wave=false)[2] for (s, _, _) in settings]
        @printf("CONTROL SaganCavity L_active=0: px for the four settings = %s\n",
                join((@sprintf("%+.4e", p) for p in zero_active), ", "))
        # DriftKick reads fringe_at for the magnetic edges of a cavity with a quadrupole component.
        dk = [exit_coords(DriftKick(order=2), s; Kn1=4.0, n_steps=8)[2] for (s, _, _) in settings]
        distinct = length(unique(dk)) == 4
        @printf("CONTROL DriftKick with Kn1=4 m^-2: px for BothEnds/NoEnd/EntranceEnd/ExitEnd = %s, all distinct = %s\n",
                join((@sprintf("%+.10e", p) for p in dk), ", "), distinct)

        control = matches[1] && distinct && all(iszero, zero_active)
        reproduced = identical && standing_same && matches[2:4] == [false, false, false]
        println(control && reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

