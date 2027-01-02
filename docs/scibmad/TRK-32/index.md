---
title: "TRK-32: SaganCavity at index 1 raises or tracks from rest without dE_ref, and rejects Bunch-only references"
hide:
  - toc
---

# TRK-32 — `SaganCavity` at index 1 raises or tracks from rest without `dE_ref`, and rejects `Bunch`-only references

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:70](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L70)<br>[:73](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L73)<br>[:76](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L76)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:219–221](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L219-L221)<br>[ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl:217](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L217)<br>[:223](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/sagancavity_bl.jl#L223)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:34–68](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L34-L68)<br>[ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl:3](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/solenoidkick_bl.jl#L3)<br>[src/virtual.jl:690–692](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L690-L692)<br>[src/virtual.jl:741–748](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L741-L748)<br>[src/virtual.jl:661–675](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L661-L675)<br>[:754–756](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L754-L756)<br>[:787](https://github.com/bmad-sim/Beamlines.jl/blob/0606c7135cfd4a58848a628d937a4c79eb645deb/src/virtual.jl#L787)<br>[docs/src/sagancavity-tracking.md:50–51](https://github.com/bmad-sim/SciBmad.jl/blob/10ee7ebb700e970bcab0971dcc884f95d131e383/docs/src/sagancavity-tracking.md#L50-L51)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:26–33](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L26-L33) |

Tracking an `RFCavity` using `SaganCavity` with no `dE_ref` set fails whenever the cavity is at index 1 of a `Beamline` carrying an absolute reference (`E_ref`, `pc_ref`, or `p_over_q_ref`), and also fails at any position when the reference is set only on the `Bunch`. Because the `SaganCavity` adapter reads the element's `beamlineparams.dE_ref` and the `Beamline`'s own `p_over_q_ref` instead of the resolved entrance reference, a stand-alone `Beamline` (or ring) starting with `SaganCavity` raises an error stating `dE_ref` requires a `Branch`. Inside the first `Beamline` of a `Branch`—which `Beamlines` initializes from rest—the cavity silently receives `dE_ref = E_ref − mc²`, causing a `DomainError` for `pc_ref`/`p_over_q_ref` or corrupt tracking for `E_ref`: for a 10.00 MeV electron in a 1.000 m, 0.1000 MV cavity (`n_cells = 2`), a particle at x = 1.000 mm, z = 0 exits alive with relative momentum deviation δ = −0.9760 and longitudinal offset z = −0.7914 m instead of δ = +1.003 × 10⁻², while z = 1.000 mm is lost. When the reference is set only on the `Bunch`, tracking raises that `p_over_q_ref` is not set even behind a `Marker`; placing a `Marker` or zero-length `Drift` first on an absolute-reference line, or using `SolenoidKick`, tracks normally.

Run `julia TRK-32.jl`.

??? example "Reproducer: TRK-32.jl"

    [Download TRK-32.jl](TRK-32.jl)

    ```julia
    # TRK-32: `SaganCavity` at index 1 raises or tracks from rest without `dE_ref`, and rejects `Bunch`-only references
    #
    # Tracking an `RFCavity` using `SaganCavity` with no `dE_ref` set fails whenever the cavity is at
    # index 1 of a `Beamline` carrying an absolute reference (`E_ref`, `pc_ref`, or `p_over_q_ref`), and
    # also fails at any position when the reference is set only on the `Bunch`. Because the `SaganCavity`
    # adapter reads the element's `beamlineparams.dE_ref` and the `Beamline`'s own `p_over_q_ref`
    # instead of the resolved entrance reference, a stand-alone `Beamline` (or ring) starting with
    # `SaganCavity` raises an error stating `dE_ref` requires a `Branch`. Inside the first `Beamline` of
    # a `Branch`—which `Beamlines` initializes from rest—the cavity silently receives
    # `dE_ref = E_ref − mc²`, causing a `DomainError` for `pc_ref`/`p_over_q_ref` or corrupt tracking
    # for `E_ref`: for a 10.00 MeV electron in a 1.000 m, 0.1000 MV cavity (`n_cells = 2`), a particle
    # at x = 1.000 mm, z = 0 exits alive with relative momentum deviation δ = −0.9760 and longitudinal
    # offset z = −0.7914 m instead of δ = +1.003 × 10⁻², while z = 1.000 mm is lost. When the reference
    # is set only on the `Bunch`, tracking raises that `p_over_q_ref` is not set even behind a `Marker`;
    # placing a `Marker` or zero-length `Drift` first on an absolute-reference line, or using
    # `SolenoidKick`, tracks normally.
    #
    # The script tests all failure modes without loading SciBmad: (1) stand-alone Beamline (E_ref,
    # pc_ref, p_over_q_ref, element E_ref) and a 20-cell FODO ring starting with SaganCavity; (2) first
    # Beamline of a Branch with E_ref (alive finite garbage at z = 0 and n_cells = 0 on-axis, lost
    # particles at z = 1 mm and off-axis n_cells = 0), pc_ref and p_over_q_ref (DomainError), and
    # Branch([RFCavity(E_ref=...), Drift]); (3) reference set only on the Bunch at index 1 and behind a
    # Marker; and controls with a leading Marker, leading Drift(L=0), and SolenoidKick.
    using BeamTracking, Beamlines, AtomicAndPhysicalConstants, Printf

    function try_track_bl(bl, species, p_over_q_ref, v0)
        b = Bunch(copy(v0); species=species, p_over_q_ref=p_over_q_ref)
        try
            track!(b, bl)
            return (:ok, vec(copy(b.coords.v)), only(b.coords.state), b.t_ref)
        catch e
            return (:err, e, nothing, nothing)
        end
    end

    function try_track_branch(br, species, p_over_q_ref, v0)
        b = Bunch(copy(v0); species=species, p_over_q_ref=p_over_q_ref)
        try
            for bl in br.beamlines
                track!(b, bl)
            end
            return (:ok, vec(copy(b.coords.v)), only(b.coords.state), b.t_ref)
        catch e
            return (:err, e, nothing, nothing)
        end
    end

    function full_err(e)
        return replace(strip(sprint(showerror, e)), r"\s+" => " ")
    end

    function short_err(e)
        s = full_err(e)
        return length(s) > 190 ? s[1:190] * "..." : s
    end

    function make_cavity(tm; kwargs...)
        return RFCavity(L=1.0, voltage=1.0e5, rf_frequency=1.0e9,
                        zero_phase=PhaseRef.Accelerating, phi0=0.0,
                        tracking_method=tm; kwargs...)
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking), ", Beamlines ", pkgversion(Beamlines),
                ", Julia ", VERSION)

        electron = Species("electron")
        E_ref = 10.0e6
        mc2 = Float64(massof(electron))
        pc_ref = sqrt(E_ref^2 - mc2^2)
        R_ref = pc_ref / (Float64(chargeof(electron)) * C_LIGHT) # negative for electron

        v_off = [1.0e-3 0.0 0.0 0.0 0.0 0.0]
        v_z1  = [1.0e-3 0.0 0.0 0.0 1.0e-3 0.0]
        v_on  = [0.0 0.0 0.0 0.0 0.0 0.0]

        # Reference baseline: Marker + SaganCavity(n_cells=2) in a stand-alone Beamline.
        bl_ctrl = Beamline([Marker(), make_cavity(SaganCavity(n_cells=2))];
                           species_ref=electron, E_ref=E_ref)
        st_ctrl, v_ctrl, p_ctrl, t_ctrl = try_track_bl(bl_ctrl, electron, R_ref, v_off)
        @assert st_ctrl == :ok && p_ctrl == BeamTracking.STATE_ALIVE
        @printf("CONTROL Marker + SaganCavity (stand-alone): state=%d delta=%+.4e z=%+.4e t_ref=%.4e s\n",
                p_ctrl, v_ctrl[6], v_ctrl[5], t_ctrl)

        # Control: Drift(L=0) + SaganCavity(n_cells=2).
        bl_d0 = Beamline([Drift(L=0.0), make_cavity(SaganCavity(n_cells=2))];
                         species_ref=electron, E_ref=E_ref)
        st_d0, v_d0, p_d0, _ = try_track_bl(bl_d0, electron, R_ref, v_off)
        @printf("CONTROL Drift(L=0) + SaganCavity          : state=%d delta=%+.4e (diff=%.2e)\n",
                p_d0, v_d0[6], maximum(abs.(v_d0 .- v_ctrl)))

        # Control: SolenoidKick at index 1 of stand-alone Beamline.
        bl_sk = Beamline([make_cavity(SolenoidKick())]; species_ref=electron, E_ref=E_ref)
        st_sk, v_sk, p_sk, _ = try_track_bl(bl_sk, electron, R_ref, v_off)
        @printf("CONTROL SolenoidKick at index 1           : state=%d delta=%+.4e\n", p_sk, v_sk[6])

        # 1. Stand-alone Beamline with absolute reference (E_ref, pc_ref, p_over_q_ref, element E_ref) & SaganCavity at index 1.
        println("\n--- Mode 1: Stand-alone Beamline with SaganCavity at index 1 (no dE_ref) ---")
        mode1_ok = true
        for (lbl, bl) in (
            ("Beamline E_ref",        Beamline([make_cavity(SaganCavity(n_cells=2))]; species_ref=electron, E_ref=E_ref)),
            ("Beamline pc_ref",       Beamline([make_cavity(SaganCavity(n_cells=2))]; species_ref=electron, pc_ref=pc_ref)),
            ("Beamline p_over_q_ref", Beamline([make_cavity(SaganCavity(n_cells=2))]; species_ref=electron, p_over_q_ref=R_ref)),
            ("Element E_ref",         Beamline([make_cavity(SaganCavity(n_cells=2); E_ref=E_ref)]; species_ref=electron)),
        )
            st, res, _, _ = try_track_bl(bl, electron, R_ref, v_off)
            fmsg = st == :err ? full_err(res) : "TRACKED"
            @printf("%-24s: %s\n", lbl, st == :err ? short_err(res) : "TRACKED")
            mode1_ok &= (st == :err) && occursin("Unable to get property dE_ref", fmsg) && occursin("not in a Branch", fmsg)
        end

        # 20-cell FODO ring at 5 GeV starting with SaganCavity vs SolenoidKick.
        E_ring = 5.0e9
        R_ring = sqrt(E_ring^2 - mc2^2) / (Float64(chargeof(electron)) * C_LIGHT)
        fodo_cells(tm) = begin
            eles = LatElement[RFCavity(L=0.5, voltage=1.0e6, rf_frequency=5.0e8,
                                       zero_phase=PhaseRef.AboveTransition, tracking_method=tm)]
            for _ in 1:20
                push!(eles, Quadrupole(L=0.2, Kn1=0.5))
                push!(eles, Drift(L=1.0))
                push!(eles, Quadrupole(L=0.2, Kn1=-0.5))
                push!(eles, Drift(L=1.0))
            end
            return Beamline(eles; species_ref=electron, E_ref=E_ring)
        end
        st_ring_sg, err_ring_sg, _, _ = try_track_bl(fodo_cells(SaganCavity()), electron, R_ring, v_off)
        st_ring_sk, v_ring_sk, p_ring_sk, _ = try_track_bl(fodo_cells(SolenoidKick()), electron, R_ring, v_off)
        fmsg_ring = st_ring_sg == :err ? full_err(err_ring_sg) : "TRACKED"
        @printf("%-24s: %s\n", "20-cell FODO SaganCavity", st_ring_sg == :err ? short_err(err_ring_sg) : "TRACKED")
        @printf("%-24s: state=%d delta=%+.4e (control)\n", "20-cell FODO SolenoidK", p_ring_sk, v_ring_sk[6])
        mode1_ok &= (st_ring_sg == :err) && occursin("Unable to get property dE_ref", fmsg_ring) &&
                    occursin("not in a Branch", fmsg_ring) &&
                    (st_ring_sk == :ok) && (p_ring_sk == BeamTracking.STATE_ALIVE)

        # 2. First Beamline of a Branch with absolute reference and SaganCavity at index 1.
        println("\n--- Mode 2: First Beamline of a Branch with SaganCavity at index 1 (no dE_ref) ---")
        cav_br = make_cavity(SaganCavity(n_cells=2))
        br_E = Branch([Beamline([cav_br]; species_ref=electron, E_ref=E_ref)])
        dE_reported = br_E.beamlines[1].line[1].dE_ref
        @printf("Reported dE_ref on index-1 cavity (never set): %.4e eV (E_ref - mc^2 = %.4e eV)\n",
                dE_reported, E_ref - mc2)

        # 2a. Finite alive garbage (x=1 mm, z=0)
        st_ba, v_ba, p_ba, t_ba = try_track_branch(br_E, electron, R_ref, v_off)
        @printf("Branch E_ref (x=1mm, z=0, n_cells=2) : state=%d x=%.4e px=%+.4e z=%+.4e delta=%+.4e t_ref=%.4e s\n",
                p_ba, v_ba[1], v_ba[2], v_ba[5], v_ba[6], t_ba)

        # 2b. Lost particle with garbage (x=1 mm, z=1 mm)
        st_bl, v_bl, p_bl, _ = try_track_branch(br_E, electron, R_ref, v_z1)
        @printf("Branch E_ref (x=1mm, z=1mm, n_cells=2): state=%d px=%+.4e delta=%+.4e\n",
                p_bl, v_bl[2], v_bl[6])

        # 2c. n_cells=0 on-axis (alive garbage) and off-axis (lost + huge t_ref)
        br_E0 = Branch([Beamline([make_cavity(SaganCavity(n_cells=0))]; species_ref=electron, E_ref=E_ref)])
        st_b0on, v_b0on, p_b0on, _ = try_track_branch(br_E0, electron, R_ref, v_on)
        st_b0off, v_b0off, p_b0off, t_b0off = try_track_branch(br_E0, electron, R_ref, v_off)
        @printf("Branch E_ref (on-axis, n_cells=0)    : state=%d z=%+.4e delta=%+.4e\n",
                p_b0on, v_b0on[5], v_b0on[6])
        @printf("Branch E_ref (x=1mm, n_cells=0)      : state=%d px=%+.4e t_ref=%.4e s\n",
                p_b0off, v_b0off[2], t_b0off)

        # 2d. pc_ref and p_over_q_ref in first Beamline of a Branch -> DomainError
        br_pc = Branch([Beamline([make_cavity(SaganCavity(n_cells=2))]; species_ref=electron, pc_ref=pc_ref)])
        br_R  = Branch([Beamline([make_cavity(SaganCavity(n_cells=2))]; species_ref=electron, p_over_q_ref=R_ref)])
        st_bpc, err_bpc, _, _ = try_track_branch(br_pc, electron, R_ref, v_off)
        st_bR,  err_bR,  _, _ = try_track_branch(br_R,  electron, R_ref, v_off)
        @printf("Branch pc_ref                        : %s\n", st_bpc == :err ? short_err(err_bpc) : "TRACKED")
        @printf("Branch p_over_q_ref                  : %s\n", st_bR  == :err ? short_err(err_bR)  : "TRACKED")

        # 2e. Natural user Branch([RFCavity(E_ref=...), Drift]) vs Branch([Marker(E_ref=...), RFCavity, Drift])
        br_nat = Branch([make_cavity(SaganCavity(n_cells=2); E_ref=E_ref, species_ref=electron), Drift(L=0.5)])
        st_nat, v_nat, p_nat, _ = try_track_branch(br_nat, electron, R_ref, v_off)
        @printf("Branch([cav(E_ref), Drift])          : state=%d z=%+.4e delta=%+.4e\n",
                p_nat, v_nat[5], v_nat[6])

        br_ctrl_mk = Branch([Marker(E_ref=E_ref, species_ref=electron), make_cavity(SaganCavity(n_cells=2)), Drift(L=0.5)])
        st_cmk, v_cmk, p_cmk, _ = try_track_branch(br_ctrl_mk, electron, R_ref, v_off)
        @printf("CONTROL Branch([Marker(E_ref), cav]) : state=%d delta=%+.4e\n", p_cmk, v_cmk[6])

        br_ctrl_sk = Branch([Beamline([make_cavity(SolenoidKick())]; species_ref=electron, E_ref=E_ref)])
        st_csk, v_csk, p_csk, _ = try_track_branch(br_ctrl_sk, electron, R_ref, v_off)
        @printf("CONTROL Branch SolenoidKick index 1  : state=%d delta=%+.4e\n", p_csk, v_csk[6])

        mode2_ok = isapprox(dE_reported, E_ref - mc2; rtol=1e-12) &&
                   (st_ba == :ok && p_ba == BeamTracking.STATE_ALIVE && isfinite(v_ba[6]) && abs(v_ba[6] - v_ctrl[6]) > 0.5) &&
                   (st_bl == :ok && p_bl != BeamTracking.STATE_ALIVE) &&
                   (st_b0on == :ok && p_b0on == BeamTracking.STATE_ALIVE && abs(v_b0on[6] - v_ctrl[6]) > 0.5) &&
                   (st_bpc == :err && err_bpc isa DomainError) &&
                   (st_bR == :err && err_bR isa DomainError) &&
                   (st_cmk == :ok && p_cmk == BeamTracking.STATE_ALIVE && isapprox(v_cmk[6], v_ctrl[6]; rtol=1e-12)) &&
                   (st_csk == :ok && p_csk == BeamTracking.STATE_ALIVE && isapprox(v_csk[6], v_sk[6]; rtol=1e-12))

        # 3. Reference set only on the Bunch (no reference on Beamline): index 1 and behind a Marker.
        println("\n--- Mode 3: Reference set only on the Bunch (no Beamline reference) ---")
        bl_b1 = Beamline([make_cavity(SaganCavity(n_cells=2))])
        bl_b2 = Beamline([Marker(), make_cavity(SaganCavity(n_cells=2))])
        bl_bsk1 = Beamline([make_cavity(SolenoidKick())])
        bl_bsk2 = Beamline([Marker(), make_cavity(SolenoidKick())])

        st_b1, err_b1, _, _ = try_track_bl(bl_b1, electron, R_ref, v_off)
        st_b2, err_b2, _, _ = try_track_bl(bl_b2, electron, R_ref, v_off)
        st_bsk1, v_bsk1, p_bsk1, _ = try_track_bl(bl_bsk1, electron, R_ref, v_off)
        st_bsk2, v_bsk2, p_bsk2, _ = try_track_bl(bl_bsk2, electron, R_ref, v_off)
        msg_b1 = st_b1 == :err ? short_err(err_b1) : "TRACKED"
        msg_b2 = st_b2 == :err ? short_err(err_b2) : "TRACKED"
        @printf("Bunch-only SaganCavity index 1       : %s\n", msg_b1)
        @printf("Bunch-only Marker + SaganCavity      : %s\n", msg_b2)
        @printf("CONTROL Bunch-only SolenoidKick idx 1: state=%d delta=%+.4e\n", p_bsk1, v_bsk1[6])
        @printf("CONTROL Bunch-only Marker + SolKick  : state=%d delta=%+.4e\n", p_bsk2, v_bsk2[6])

        mode3_ok = (st_b1 == :err) && occursin("p_over_q_ref", msg_b1) &&
                   (st_b2 == :err) && occursin("p_over_q_ref", msg_b2) &&
                   (st_bsk1 == :ok && p_bsk1 == BeamTracking.STATE_ALIVE && isapprox(v_bsk1[6], v_sk[6]; rtol=1e-12)) &&
                   (st_bsk2 == :ok && p_bsk2 == BeamTracking.STATE_ALIVE && isapprox(v_bsk2[6], v_sk[6]; rtol=1e-12))

        controls_ok = (st_d0 == :ok && maximum(abs.(v_d0 .- v_ctrl)) < 1e-15) &&
                      (st_sk == :ok && p_sk == BeamTracking.STATE_ALIVE)

        println(controls_ok && mode1_ok && mode2_ok && mode3_ok ? "\nDEFECT REPRODUCED" : "\nNOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">stand-alone Beamline raise at index 1</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> |  | <span class="bb-nowrap">2026-12-05</span> | BeamTracking 0.10.4 (`6a11a33f1d0050f9ba210a437b80462d80e4486a`), SciBmad v0.9.1 / BeamTracking v0.10.4 / Beamlines v0.14.1, Julia 1.13.4, CPU, Float64 |
| Found<br><small class="bb-scope">FODO ring, Branch at-rest failure modes, and Bunch-only reference raise</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`), BeamTracking 0.11.1 / Beamlines 0.15.2, Julia 1.13.4, CPU, Float64 |

