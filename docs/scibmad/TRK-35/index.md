---
title: "TRK-35: Differentiation at zero dipole field strength returns NaN in ForwardDiff and raises in GTPSA"
hide:
  - toc
---

# TRK-35 — Differentiation at zero dipole field strength returns NaN in ForwardDiff and raises in GTPSA

| | |
|---|---|
| Code | [SciBmad](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on BeamTracking release [v0.11.1](https://github.com/bmad-sim/BeamTracking.jl/tree/v0.11.1) (`efc4cda`) |
| Source | [ext/BeamTrackingBeamlinesExt/exact_bl.jl:119–123](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L119-L123)<br>[ext/BeamTrackingBeamlinesExt/exact_bl.jl:136–144](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/exact_bl.jl#L136-L144)<br>[ext/BeamTrackingBeamlinesExt/bendkick_bl.jl:59–61](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L59-L61)<br>[ext/BeamTrackingBeamlinesExt/bendkick_bl.jl:48–51](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L48-L51)<br>[ext/BeamTrackingBeamlinesExt/bendkick_bl.jl:52–58](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/bendkick_bl.jl#L52-L58)<br>[ext/BeamTrackingBeamlinesExt/utils_bl.jl:90](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/ext/BeamTrackingBeamlinesExt/utils_bl.jl#L90)<br>[agents/performance.md:359–362](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/agents/performance.md#L359-L362)<br>[:384–386](https://github.com/bmad-sim/BeamTracking.jl/blob/efc4cda72170ac5bcea30f93be737d078177fe9a/agents/performance.md#L384-L386) |

Differentiating tracking through a straight dipole with respect to a nominally zero dipole field strength evaluates `sqrt(kn^2 + ks^2)` and `atan(ks, kn)` at zero in the `Exact` straight magnetic dipole builder (`Kn0`, `Ks0`, `Kn0L`, `Bn0`), the `Exact` electric dipole builder (`En0`, `Es0`), and the `BendKick` skew straight dipole builder (`Ks0`). `ForwardDiff` silently returns `NaN` in five of the six exit coordinates (`x`, `px`, `y`, `py`, `z`) with no error, and `GTPSA` raises `GTPSAError` (`invalid domain sqrt(+0.0000E+00)`). For a 5.000 GeV/c electron in a 0.2000 m straight dipole at zero strength, four-point central differences give nonzero sensitivities of exit normalized transverse momenta (∂pₓ/∂Kn0 = −0.2000, ∂pᵧ/∂Ks0 = +0.2000, ∂pₓ/∂Kn0L = −1.000, ∂pₓ/∂Bn0 = +1.199 × 10⁻² T⁻¹), and for a 5.000 MeV/c electron in a 0.2000 m electric dipole ∂pₓ/∂En0 = −4.019 × 10⁻⁸ m/V and ∂pᵧ/∂Es0 = +4.019 × 10⁻⁸ m/V. Nonzero nominal strengths (1.000 × 10⁻³ or 1.000 × 10³ V/m), `BendKick` normal dipoles (`Kn0`), and `DriftKick` normal and skew dipoles agree with central differences in both backends.

Run `julia TRK-35.jl`.

??? example "Reproducer: TRK-35.jl"

    [Download TRK-35.jl](TRK-35.jl)

    ```julia
    # TRK-35: Differentiation at zero dipole field strength returns NaN in ForwardDiff and raises in GTPSA
    #
    # Differentiating tracking through a straight dipole with respect to a nominally zero dipole field
    # strength evaluates `sqrt(kn^2 + ks^2)` and `atan(ks, kn)` at zero in the `Exact` straight
    # magnetic dipole builder (`Kn0`, `Ks0`, `Kn0L`, `Bn0`), the `Exact` electric dipole builder
    # (`En0`, `Es0`), and the `BendKick` skew straight dipole builder (`Ks0`). `ForwardDiff` silently
    # returns `NaN` in five of the six exit coordinates (`x`, `px`, `y`, `py`, `z`) with no error, and
    # `GTPSA` raises `GTPSAError` (`invalid domain sqrt(+0.0000E+00)`). For a 5.000 GeV/c electron in
    # a 0.2000 m straight dipole at zero strength, four-point central differences give nonzero
    # sensitivities of exit normalized transverse momenta (∂pₓ/∂Kn0 = −0.2000, ∂pᵧ/∂Ks0 = +0.2000,
    # ∂pₓ/∂Kn0L = −1.000, ∂pₓ/∂Bn0 = +1.199 × 10⁻² T⁻¹), and for a 5.000 MeV/c electron in a 0.2000 m
    # electric dipole ∂pₓ/∂En0 = −4.019 × 10⁻⁸ m/V and ∂pᵧ/∂Es0 = +4.019 × 10⁻⁸ m/V. Nonzero nominal
    # strengths (1.000 × 10⁻³ or 1.000 × 10³ V/m), `BendKick` normal dipoles (`Kn0`), and `DriftKick`
    # normal and skew dipoles agree with central differences in both backends.
    #
    # Tests ForwardDiff and GTPSA differentiation w.r.t. a zero dipole field strength across
    # Exact (Kn0, Ks0, Kn0L, Bn0, En0, Es0) and BendKick (Ks0) against a 4-point central-difference
    # oracle, plus controls at nonzero field and under BendKick (Kn0) and DriftKick (Kn0, Ks0).
    using BeamTracking, Beamlines, GTPSA, ForwardDiff, AtomicAndPhysicalConstants, Printf

    const V0 = [0.013, 0.021, -0.009, -0.017, 0.025, 0.08]

    function make_ele(method, knob_name, val, L)
        if knob_name === :Kn0
            return LatElement(L=L, Kn0=val, tracking_method=method)
        elseif knob_name === :Ks0
            return LatElement(L=L, Ks0=val, tracking_method=method)
        elseif knob_name === :Kn0L
            return LatElement(L=L, Kn0L=val, tracking_method=method)
        elseif knob_name === :Bn0
            return LatElement(L=L, Bn0=val, tracking_method=method)
        elseif knob_name === :En0
            return LatElement(L=L, En0=val, tracking_method=method)
        elseif knob_name === :Es0
            return LatElement(L=L, Es0=val, tracking_method=method)
        else
            error("Unknown knob $knob_name")
        end
    end

    function track_float(method, knob_name, val, species, pc_ref, L)
        bl = Beamline([make_ele(method, knob_name, val, L)]; species_ref=species, pc_ref=pc_ref)
        b = Bunch(reshape(copy(V0), 1, 6); species=species, p_over_q_ref=bl.p_over_q_ref)
        track!(b, bl)
        @assert only(b.coords.state) == BeamTracking.STATE_ALIVE
        return vec(copy(b.coords.v))
    end

    # 4-point central difference O(h^4) oracle.
    function fd_deriv(method, knob_name, a0, h, species, pc_ref, L)
        fm2 = track_float(method, knob_name, a0 - 2h, species, pc_ref, L)
        fm1 = track_float(method, knob_name, a0 - h,  species, pc_ref, L)
        fp1 = track_float(method, knob_name, a0 + h,  species, pc_ref, L)
        fp2 = track_float(method, knob_name, a0 + 2h, species, pc_ref, L)
        return ((fm2 .- fp2) .+ 8.0 .* (fp1 .- fm1)) ./ (12.0 * h)
    end

    function fdiff_deriv(method, knob_name, a0, species, pc_ref, L)
        f(a) = begin
            bl = Beamline([make_ele(method, knob_name, a, L)]; species_ref=species, pc_ref=pc_ref)
            v = Matrix{typeof(a)}(undef, 1, 6)
            for j in 1:6
                v[1, j] = convert(typeof(a), V0[j])
            end
            b = Bunch(v; species=species, p_over_q_ref=bl.p_over_q_ref)
            track!(b, bl)
            return vec(b.coords.v)
        end
        return ForwardDiff.derivative(f, a0)
    end

    function gtpsa_deriv(method, knob_name, a0, species, pc_ref, L)
        d = Descriptor(1, 1)
        k = vars(d)[1]
        ak = a0 + k
        try
            bl = Beamline([make_ele(method, knob_name, ak, L)]; species_ref=species, pc_ref=pc_ref)
            v = Matrix{typeof(ak)}(undef, 1, 6)
            for j in 1:6
                v[1, j] = V0[j] + zero(ak)
            end
            b = Bunch(v; species=species, p_over_q_ref=bl.p_over_q_ref)
            track!(b, bl)
            dv = [b.coords.v[1, j][1] for j in 1:6]
            return (:ok, dv)
        catch e
            msg = replace(strip(sprint(showerror, e)), r"\s+" => " ")
            return (:err, msg)
        end
    end

    function fmt_vec(v)
        return @sprintf("(%+.4e, %+.4e, %+.4e, %+.4e, %+.4e, %+.4e)", v...)
    end

    function main()
        println("BeamTracking ", pkgversion(BeamTracking),
                ", Beamlines ", pkgversion(Beamlines),
                ", GTPSA ", pkgversion(GTPSA),
                ", ForwardDiff ", pkgversion(ForwardDiff),
                ", Julia ", VERSION)

        electron = Species("electron")
        L = 0.2
        pc_mag = 5.0e9
        pc_el  = 5.0e6

        defect_cases = [
            ("Exact, Kn0",    Exact(),    :Kn0,  pc_mag, 1.0e-6, 1.0e-3),
            ("Exact, Ks0",    Exact(),    :Ks0,  pc_mag, 1.0e-6, 1.0e-3),
            ("Exact, Kn0L",   Exact(),    :Kn0L, pc_mag, 1.0e-6, 1.0e-3),
            ("Exact, Bn0",    Exact(),    :Bn0,  pc_mag, 1.0e-5, 1.0e-3),
            ("Exact, En0",    Exact(),    :En0,  pc_el,  1.0,    1.0e3),
            ("Exact, Es0",    Exact(),    :Es0,  pc_el,  1.0,    1.0e3),
            ("BendKick, Ks0", BendKick(), :Ks0,  pc_mag, 1.0e-6, 1.0e-3),
        ]

        control_cases = [
            ("BendKick, Kn0",  BendKick(),  :Kn0, pc_mag, 1.0e-6),
            ("DriftKick, Kn0", DriftKick(), :Kn0, pc_mag, 1.0e-6),
            ("DriftKick, Ks0", DriftKick(), :Ks0, pc_mag, 1.0e-6),
        ]

        println("\n--- Affected paths at zero field strength (a0 = 0.0, L = 0.2 m) ---")
        all_defect_ok = true
        for (lbl, tm, knob, pc, h, a_nz) in defect_cases
            dfd = fd_deriv(tm, knob, 0.0, h, electron, pc, L)
            dfw = fdiff_deriv(tm, knob, 0.0, electron, pc, L)
            gst, gres = gtpsa_deriv(tm, knob, 0.0, electron, pc, L)
            n_nan = count(isnan, dfw)
            nan_coords = join(["x","px","y","py","z","delta"][findall(isnan, dfw)], ",")
            @printf("%-14s | FD: %s\n", lbl, fmt_vec(dfd))
            @printf("               | ForwardDiff: %d/6 NaN (%s) | delta=%+.4e\n", n_nan, nan_coords, dfw[6])
            @printf("               | GTPSA: %s\n", gst == :err ? gres : "OK " * fmt_vec(gres))

            # Nonzero control for the exact same method & knob
            dfd_nz = fd_deriv(tm, knob, a_nz, h, electron, pc, L)
            dfw_nz = fdiff_deriv(tm, knob, a_nz, electron, pc, L)
            gst_nz, gres_nz = gtpsa_deriv(tm, knob, a_nz, electron, pc, L)
            scale_nz = max(maximum(abs, dfd_nz), 1.0e-30)
            err_fw_nz = maximum(abs.(dfw_nz .- dfd_nz)) / scale_nz
            err_gt_nz = gst_nz == :ok ? maximum(abs.(gres_nz .- dfd_nz)) / scale_nz : Inf
            @printf("               | Nonzero ctrl (a0=%.1e): rel err FD vs FDiff=%.2e, GTPSA=%.2e\n",
                    a_nz, err_fw_nz, err_gt_nz)

            case_ok = (maximum(abs, dfd) > 0) &&
                      (n_nan == 5) &&
                      (gst == :err) && occursin("sqrt", gres) &&
                      (err_fw_nz < 1e-8) && (err_gt_nz < 1e-8)
            all_defect_ok &= case_ok
        end

        println("\n--- Controls at zero field strength (a0 = 0.0, L = 0.2 m) ---")
        all_ctrl_ok = true
        for (lbl, tm, knob, pc, h) in control_cases
            dfd = fd_deriv(tm, knob, 0.0, h, electron, pc, L)
            dfw = fdiff_deriv(tm, knob, 0.0, electron, pc, L)
            gst, gres = gtpsa_deriv(tm, knob, 0.0, electron, pc, L)
            scale = max(maximum(abs, dfd), 1.0e-30)
            err_fw = maximum(abs.(dfw .- dfd)) / scale
            err_gt = gst == :ok ? maximum(abs.(gres .- dfd)) / scale : Inf
            @printf("%-14s | FD: %s\n", lbl, fmt_vec(dfd))
            @printf("               | rel err FD vs FDiff=%.2e, GTPSA=%.2e\n", err_fw, err_gt)
            all_ctrl_ok &= (err_fw < 1e-8) && (err_gt < 1e-8)
        end

        println(all_defect_ok && all_ctrl_ok ? "\nDEFECT REPRODUCED" : "\nNOT REPRODUCED")
    end

    main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> |  | <span class="bb-nowrap">2027-01-02</span> | BeamTracking 0.11.1 (`efc4cda72170ac5bcea30f93be737d078177fe9a`) |

