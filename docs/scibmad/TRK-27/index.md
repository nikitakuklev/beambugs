---
title: "TRK-27: SaganCavity ignores fringe_at and per-end fringe models (fringe_in, fringe_out)"
hide:
  - toc
---

# TRK-27 — `SaganCavity` ignores `fringe_at` and per-end fringe models (`fringe_in`, `fringe_out`)

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Issue | [[gh:https://github.com/bmad-sim/BeamTracking.jl/issues/388]] |
| Pull request | [[gh:https://github.com/bmad-sim/BeamTracking.jl/pull/394]], fix |
| Source | [ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:9–10](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L9-L10)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:265–281](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L265-L281)<br>[src/kernels/sagan_cavity.jl:89–90](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L89-L90)<br>[:143–144](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L143-L144)<br>[src/kernels/sagan_cavity.jl:304–307](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/src/kernels/sagan_cavity.jl#L304-L307)<br>[ext/BeamTrackingBeamlinesExt/unpack_bl.jl:220–226](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/unpack_bl.jl#L220-L226)<br>[ext/BeamTrackingBeamlinesExt/fringe_bl.jl:7–30](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/fringe_bl.jl#L7-L30)<br>[src/universal.jl:3–8](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/universal.jl#L3-L8)<br>[:75–77](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/universal.jl#L75-L77)<br>[:178–180](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/universal.jl#L178-L180)<br>[docs/src/tracking-methods.md:257–259](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/tracking-methods.md#L257-L259)<br>[docs/src/sagancavity-physics.md:55–84](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-physics.md#L55-L84)<br>[docs/src/sagancavity-tracking.md:1–58](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-tracking.md#L1-L58) |

Setting `fringe_at` or per-end fringe models (`fringe_in`, `fringe_out`) on a `SaganCavity` element has no effect: `NoEnd`, `EntranceEnd`, `ExitEnd`, `nothing` end models and a plain `LatElement` all give bitwise the same coordinates as `BothEnds`, applying both RF edge kicks. Conversely, `SaganCavity` applies no magnetic edges for superimposed static fields (`Kn1`, `Kn0`, `Ksol`) even under `BothEnds` with `HardEdge`. An excluded or `nothing`-model end must have no fringe field; for a 40.00 MeV/c positron 3.000 mm off axis in a 0.5000 m, 8.000 MV, 500.0 MHz on-crest cavity, exit normalized horizontal momentum pₓ is −5.455 × 10⁻⁵ in every case instead of 0 for no edges, −6.000 × 10⁻⁴ for entrance only and +6.000 × 10⁻⁴ for exit only. Zero-active-length cavities have no RF edge kicks.

Run `julia TRK-27.jl`.

??? example "Reproducer: TRK-27.jl"

    [Download TRK-27.jl](TRK-27.jl)

    ```julia
    # TRK-27: `SaganCavity` ignores `fringe_at` and per-end fringe models (`fringe_in`, `fringe_out`)
    #
    # Setting `fringe_at` or per-end fringe models (`fringe_in`, `fringe_out`) on a `SaganCavity` element
    # has no effect: `NoEnd`, `EntranceEnd`, `ExitEnd`, `nothing` end models and a plain `LatElement` all
    # give bitwise the same coordinates as `BothEnds`, applying both RF edge kicks. Conversely,
    # `SaganCavity` applies no magnetic edges for superimposed static fields (`Kn1`, `Kn0`, `Ksol`) even
    # under `BothEnds` with `HardEdge`. An excluded or `nothing`-model end must have no fringe field; for a
    # 40.00 MeV/c positron 3.000 mm off axis in a 0.5000 m, 8.000 MV, 500.0 MHz on-crest cavity, exit
    # normalized horizontal momentum pₓ is −5.455 × 10⁻⁵ in every case instead of 0 for no edges,
    # −6.000 × 10⁻⁴ for entrance only and +6.000 × 10⁻⁴ for exit only. Zero-active-length cavities have no
    # RF edge kicks.
    #
    # The script tracks a positron 3.000 mm off axis through a one-cell traveling-wave cavity with
    # L = L_active = 0.5000 m under `SaganCavity` across all four `fringe_at` settings, per-end
    # `fringe_in`/`fringe_out = nothing` models and a plain `LatElement`, comparing the exit coordinates
    # bit for bit with `BothEnds` and against an independent one-cell calculation. It also compares
    # `BothEnds` against `NoEnd` for superimposed static magnetic fields (`Kn1`, `Kn0`, `Ksol`) under
    # `SaganCavity` and `SolenoidKick`, alongside controls for a standing-wave single-kick cavity, zero
    # active length and `DriftKick` with a quadrupole component.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    const sp = Species("positron")
    const p0c = 40e6             # reference momentum times c [eV]
    const mc2 = massof(sp)       # [eV]
    const volt = 8e6             # [V]; the positron charge is +1
    const f = 500e6              # [Hz]
    const L = 0.5                # [m]
    const v_in = [0.003, 0.0, 0.0, 0.0, 0.0, 0.0]

    const rf_cases = (
        ("fringe_at=BothEnds",            true,  true,  (; fringe_at = Fringe.BothEnds)),
        ("fringe_at=NoEnd",               false, false, (; fringe_at = Fringe.NoEnd)),
        ("fringe_at=EntranceEnd",         true,  false, (; fringe_at = Fringe.EntranceEnd)),
        ("fringe_at=ExitEnd",             false, true,  (; fringe_at = Fringe.ExitEnd)),
        ("fringe_in=nothing,out=nothing", false, false, (; fringe_in = nothing, fringe_out = nothing)),
        ("fringe_in=HardEdge,out=nothing", true, false, (; fringe_in = HardEdge(), fringe_out = nothing)),
        ("fringe_in=nothing,out=HardEdge", false, true, (; fringe_in = nothing, fringe_out = HardEdge())),
    )

    # On crest, with a fixed reference momentum (dE_ref = 0). The Branch's first line carries the
    # reference; the cavity line inherits it.
    function exit_coords(tm; ctor = RFCavity, kwargs...)
        cav = ctor(; L, voltage = volt, rf_frequency = f, zero_phase = PhaseRef.Accelerating, phi0 = 0.0,
                   dE_ref = 0.0, tracking_method = tm, kwargs...)
        bl = Branch([Marker(species_ref = sp, pc_ref = p0c), cav]).beamlines[2]
        b = Bunch(reshape(copy(v_in), 1, 6); species = sp, p_over_q_ref = bl.p_over_q_ref)
        track!(b, bl)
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
        phase = 2pi * f * slip / C_LIGHT
        return x_out, px_in + (exit ? g * cos(phase) * x_out : 0.0)
    end

    function mag_edge_diff(tm, field_kw)
        function run_one(fa)
            cav = RFCavity(; L, voltage = 1e-3, rf_frequency = f, zero_phase = PhaseRef.Accelerating,
                           phi0 = 0.0, dE_ref = 0.0, fringe_at = fa, tracking_method = tm, field_kw...)
            bl = Branch([Marker(species_ref = sp, pc_ref = p0c), cav]).beamlines[2]
            b = Bunch([0.003 0.001 -0.002 0.0015 0.0 0.0], [1.0 0.0 0.0 0.0];
                      species = sp, p_over_q_ref = bl.p_over_q_ref)
            track!(b, bl)
            @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
            return vec(copy(b.coords.v)), vec(copy(b.coords.q))
        end
        vb, qb = run_one(Fringe.BothEnds)
        vn, qn = run_one(Fringe.NoEnd)
        return maximum(abs, vb .- vn), maximum(abs, qb .- qn)
    end

    samebits(a, b) = reinterpret(UInt64, a) == reinterpret(UInt64, b)

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)
        sagan = SaganCavity(n_cells = 1, L_active = L)
        both = exit_coords(sagan; traveling_wave = true, fringe_at = Fringe.BothEnds)

        identical = true
        matches = Bool[]
        for (label, entrance, exit, kw) in rf_cases
            v = exit_coords(sagan; traveling_wave = true, kw...)
            same = samebits(v, both)
            identical &= same
            x_exp, px_exp = one_cell(entrance, exit)
            push!(matches, isapprox(v[2], px_exp; rtol = 1e-9, atol = 1e-15) &&
                           isapprox(v[1], x_exp; rtol = 1e-9))
            @printf("SaganCavity %-30s: x obs %.4e exp %.4e [m]; px obs %+.4e exp %+.4e; samebits=%s\n",
                    label, v[1], x_exp, v[2], px_exp, same)
        end

        # Plain LatElement cavity: default fringe_in and fringe_out are nothing.
        v_lat = exit_coords(sagan; ctor = LatElement, traveling_wave = true)
        lat_same = samebits(v_lat, both)
        x_none, px_none = one_cell(false, false)
        identical &= lat_same
        @printf("SaganCavity %-30s: x obs %.4e exp %.4e [m]; px obs %+.4e exp %+.4e; samebits=%s\n",
                "LatElement (default nothing)", v_lat[1], x_none, v_lat[2], px_none, lat_same)

        # Superimposed static magnetic fields: BothEnds vs NoEnd (V = 1 mV).
        mag_missing = true
        mag_ctrl = true
        for (name, field_kw) in (("Kn1=4", (; Kn1 = 4.0)), ("Kn0=0.3", (; Kn0 = 0.3)), ("Ksol=0.5", (; Ksol = 0.5)))
            so, sq = mag_edge_diff(SolenoidKick(order = 4), field_kw)
            go, gq = mag_edge_diff(sagan, field_kw)
            mag_missing &= (go == 0.0 && gq == 0.0)
            mag_ctrl &= (max(so, sq) > 1e-6)
            @printf("Static mag %-8s BothEnds-NoEnd | SolenoidKick orbit=%.3e spin=%.3e | SaganCavity orbit=%.3e spin=%.3e\n",
                    name, so, sq, go, gq)
        end

        # Controls: standing-wave single-kick cavity is equally insensitive; L_active=0 gives px=0.
        standing = [exit_coords(SaganCavity(n_cells = 0, L_active = 0.3); traveling_wave = false, kw...)
                    for (_, _, _, kw) in rf_cases[1:4]]
        standing_same = all(v -> samebits(v, first(standing)), standing)
        @printf("CONTROL SaganCavity standing wave n_cells=0 L_active=0.3 m: all four samebits=%s, px=%+.4e\n",
                standing_same, first(standing)[2])

        zero_active = [exit_coords(SaganCavity(n_cells = 0, L_active = 0.0); traveling_wave = false, kw...)[2]
                       for (_, _, _, kw) in rf_cases[1:4]]
        @printf("CONTROL SaganCavity L_active=0: px = %s\n",
                join((@sprintf("%+.4e", p) for p in zero_active), ", "))

        # DriftKick with Kn1=4 honours both fringe_at and per-end fringe_in/fringe_out = nothing.
        dk = [exit_coords(DriftKick(order = 2); Kn1 = 4.0, n_steps = 8, kw...)[2] for (_, _, _, kw) in rf_cases]
        dk_distinct = length(unique(dk[1:4])) == 4 && dk[5] == dk[2] && dk[6] == dk[3] && dk[7] == dk[4]
        @printf("CONTROL DriftKick Kn1=4: 4 distinct fringe_at & per-end models match = %s (BothEnds=%+.10e, NoEnd=%+.10e)\n",
                dk_distinct, dk[1], dk[2])

        control = matches[1] && dk_distinct && mag_ctrl && all(iszero, zero_active)
        reproduced = identical && standing_same && mag_missing && all(!, matches[2:end])
        println(control && reproduced ? "DEFECT REPRODUCED" : "NOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d00`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |

