---
title: "LAT-28: Bmad SciBmad writer emits an undefined tracking method and element constructors"
hide:
  - toc
---

# LAT-28 — Bmad SciBmad writer emits an undefined tracking method and element constructors

| | |
|---|---|
| Code | [SciBmad](../index.md) · Lattice and API |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on bmad-ecosystem commit [`cd5c056`](https://github.com/bmad-sim/bmad-ecosystem/commit/cd5c056855fb), committed 2026-11-13 |
| Source | [`bmad/output/write_lattice_scibmad_format.f90:98-160`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/output/write_lattice_scibmad_format.f90#L98-L160)<br>[`:162-164`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/output/write_lattice_scibmad_format.f90#L162-L164)<br>[`:707-743`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/output/write_lattice_scibmad_format.f90#L707-L743)<br>[`:240`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/output/write_lattice_scibmad_format.f90#L240)<br>[`bmad/parsing/bmad_parser.f90:1178-1187`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/parsing/bmad_parser.f90#L1178-L1187)<br>[`bmad/code/new_control.f90:32-33`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/code/new_control.f90#L32-L33)<br>[`bmad/parsing/bmad_parser_mod.f90:4461`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/parsing/bmad_parser_mod.f90#L4461)<br>[`:244-245`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/output/write_lattice_scibmad_format.f90#L244-L245)<br>[`:11-13`](https://github.com/bmad-sim/bmad-ecosystem/blob/dcefbd50e0da846087ea8719f2a7e27413fe004a/bmad/output/write_lattice_scibmad_format.f90#L11-L13)<br>[`Beamlines.jl/src/Beamlines.jl:2-73`](https://github.com/bmad-sim/Beamlines.jl/blob/9ccd9a382f5b6d9995c0e8b6ec732589b212542f/src/Beamlines.jl#L2-L73)<br>[`src/tracking_methods.jl:1-94`](https://github.com/bmad-sim/Beamlines.jl/blob/9ccd9a382f5b6d9995c0e8b6ec732589b212542f/src/tracking_methods.jl#L1-L94)<br>[`BeamTracking.jl/src/tracking_methods.jl:1-52`](https://github.com/bmad-sim/BeamTracking.jl/blob/0bf3585fdc9c5b41859b23b92854376b933a4fe6/src/tracking_methods.jl#L1-L52)<br>[`Beamlines.jl/src/element.jl:226-246`](https://github.com/bmad-sim/Beamlines.jl/blob/35fe0162c72d0899a02a67eb929e8a900a165bc1/src/element.jl#L226-L246) |

Bmad's `bmad_to_scibmad` writes SciBmad lattice files that name a tracking method and element constructors SciBmad does not define, and reports a complete translation. Periodic planar wigglers and undulators are emitted as `LineElement` with `tracking_method = Yoshida(...)`, and electron-gun, electromagnetic-field (`em_field`), floor-shift, fiducial, converter, thick-multipole and fixer elements as `EGun`, `EMField`, `FloorShift`, `Fiducial`, `Converter`, `ThickMultipole` and `Fixer`. Loading such a file stops with `UndefVarError`, although the writer must flag what it cannot translate. A 2.000 m, ten-period, 1.000 T wiggler for 3.000 GeV/c electrons loads once `Yoshida` is replaced by SciBmad's `Implicit` integrator, with its step count moved to the element's `n_steps`, and `LineElement` by `LatElement`. Null elements and rampers are skipped and load.

Run `julia LAT-28.jl`.

??? example "Reproducer: LAT-28.jl"

    [Download LAT-28.jl](LAT-28.jl)

    ```julia
    # LAT-28: Bmad SciBmad writer emits an undefined tracking method and element constructors
    #
    # Bmad's `bmad_to_scibmad` writes SciBmad lattice files that name a tracking method and element
    # constructors SciBmad does not define, and reports a complete translation. Periodic planar wigglers
    # and undulators are emitted as `LineElement` with `tracking_method = Yoshida(...)`, and
    # electron-gun, electromagnetic-field (`em_field`), floor-shift, fiducial, converter,
    # thick-multipole and fixer elements as `EGun`, `EMField`, `FloorShift`, `Fiducial`, `Converter`,
    # `ThickMultipole` and `Fixer`. Loading such a file stops with `UndefVarError`, although the writer
    # must flag what it cannot translate. A 2.000 m, ten-period, 1.000 T wiggler for 3.000 GeV/c
    # electrons loads once `Yoshida` is replaced by SciBmad's `Implicit` integrator, with its step count
    # moved to the element's `n_steps`, and `LineElement` by `LatElement`. Null elements and rampers are
    # skipped and load.
    #
    # Setup: `BMAD_SOURCE` set to the root of a bmad-ecosystem build (the directory containing
    # `production/bin`); the script runs its `bmad_to_scibmad` program.
    #
    # The script writes a one-element Bmad lattice for the wiggler, the undulator, the seven
    # constructor kinds and a beam-beam element (`BeamBeam`, which older SciBmad releases do not
    # define), and for drift, quadrupole, null-element and ramper controls. It exports each without
    # `-force`, so Bmad's own tracking pre-check must accept the lattice, records whether the
    # translator reported an incomplete translation, and loads the emitted file. Each
    # failure must name the undefined identifier, which is checked to be absent from SciBmad,
    # Beamlines and BeamTracking; the wiggler and undulator files load once `Yoshida` is replaced by
    # `Implicit` with the element's `n_steps` and `LineElement` by `LatElement` (on SciBmad releases
    # that still define `Symplectic` and `LineElement`, by replacing `Yoshida` with `Symplectic`).
    using SciBmad
    haskey(ENV, "BMAD_SOURCE") || error("set BMAD_SOURCE to the root of a bmad-ecosystem build (the directory that contains production/bin)")
    const BIN = joinpath(ENV["BMAD_SOURCE"], "production", "bin", "bmad_to_scibmad")
    isfile(BIN) || error("bmad_to_scibmad not found at $BIN")

    const HEADER = """
    parameter[geometry] = open
    parameter[particle] = electron
    beginning[p0c] = 3e9
    beginning[beta_a] = 10
    beginning[beta_b] = 10
    """
    # The converter carries an outgoing-particle distribution. Without one, Bmad's parser leaves the
    # element's distribution array unallocated and then copies the element and writes its digested
    # file using that array's undefined size, so the export stops in some runs with a failed
    # multi-gigabyte allocation or a segmentation fault. The writer ignores the distribution and
    # emits `Converter()` either way, so a placeholder that Bmad's parser accepts suffices: one
    # thickness, one incoming momentum, a two-row probability table and constant direction fits.
    # `spin_z_out` is optional to the parser but is included because Bmad's digested-file writer
    # writes it unconditionally. The placeholder is not a tracking model; the script tracks nothing.
    const FIT = "{fit_1d_r = {pc_out = 2e6, poly = [0, 0]}, fit_2d_pc = {k = 0, poly = [1]}, fit_2d_r = {k = 0, poly = [0]}}"
    const FIT_C = "{fit_1d_r = {pc_out = 2e6, poly = [0, 0]}, C = 0, fit_2d_pc = {k = 0, poly = [1]}, fit_2d_r = {k = 0, poly = [0]}}"
    const CONVERTER_DISTRIBUTION = "distribution = {material = tungsten, species_out = positron, thickness = 0.001, " *
        "sub_distribution = {pc_in = 3e9, " *
        "prob_pc_r = {r_values = [0, 1e-3], row = {pc_out = 2e6, prob = [0, 1]}, row = {pc_out = 4e6, prob = [0, 1]}}, " *
        "spin_z_out = {r_values = [1e-3], row = {pc_out = 2e6, spin_z = [0]}, row = {pc_out = 4e6, spin_z = [0]}}, " *
        "direction_out = {c_x = $FIT, alpha_x = $FIT, alpha_y = $FIT, beta = $FIT, dxds_min = $FIT_C, dxds_max = $FIT, dyds_max = $FIT}}}"
    # (case, Bmad definitions, line contents, identifier expected to be undefined or nothing)
    const CASES = [
        ("wiggler", "e: wiggler, l = 2, l_period = 0.2, b_max = 1, integrator_order = 4, num_steps = 40", "e", :Yoshida),
        ("undulator", "e: undulator, l = 2, l_period = 0.2, b_max = 1, integrator_order = 6, num_steps = 80", "e", :Yoshida),
        ("beambeam", "e: beambeam, sig_x = 1e-4, sig_y = 1e-5, n_particle = 1e10", "e", :BeamBeam),
        ("e_gun", "e: e_gun, l = 0.1, voltage = 1e5", "e", :EGun),
        ("em_field", "e: em_field, l = 0.2, field_calc = fieldmap, cartesian_map = {term = {0.01, 4, 5, 3, 0.2, 0.1, 2, x}}", "e", :EMField),
        ("floor_shift", "e: floor_shift", "e", :FloorShift),
        ("fiducial", "e: fiducial", "e", :Fiducial),
        ("converter", "e: converter, p0c = 3e6, species_out = positron, $CONVERTER_DISTRIBUTION", "e", :Converter),
        ("thick_multipole", "e: thick_multipole, l = 0.2, b2 = 1", "e", :ThickMultipole),
        ("fixer", "e: fixer", "e", :Fixer),
        ("drift_control", "e: drift, l = 2", "e", nothing),
        ("quadrupole_control", "e: quadrupole, l = 0.4, k1 = 0.5", "e", nothing),
        ("null_ele_control", "e: null_ele", "e", nothing),
        ("ramper_control", "q: quadrupole, l = 0.4, k1 = 0.5\ne: ramper = {q[k1]: 0.5 + time}, var = {time}", "q", nothing),
    ]

    defined_anywhere(name) = any(m -> isdefined(m, name), (SciBmad, SciBmad.Beamlines, SciBmad.BeamTracking))

    # The emitted files start with `using Beamlines; using BeamTracking`; SciBmad re-exports both,
    # so the file body is evaluated in a fresh module that loads SciBmad.
    function load(src)
        mod = Module()
        Core.eval(mod, :(using SciBmad))
        try
            Base.include_string(mod, replace(src, r"^using .*$"m => ""))
            return nothing
        catch e
            return e isa LoadError ? e.error : e
        end
    end
    describe(err) = err === nothing ? "loaded" : "ERROR: " * first(split(sprint(showerror, err), '\n'))

    function export_case(dir, name, definition, line)
        deck = joinpath(dir, "$name.bmad")
        out = joinpath(dir, "$name.jl")
        write(deck, HEADER * definition * "\nln: line = ($line)\nuse, ln\n")
        # Without `-force`, bmad_to_scibmad writes nothing when its tracking pre-check fails.
        log = read(pipeline(Cmd(`$BIN $deck $out`; dir=dir, ignorestatus=true,
                                env=merge(ENV, Dict("OMP_NUM_THREADS" => "1"))), stderr=stdout), String)
        isfile(out) || error("$name: bmad_to_scibmad wrote no file\n$log")
        return out, occursin("NOT COMPLETE", log)
    end

    dir = mktempdir()
    reproduced = 0
    for (name, definition, line, undefined) in CASES
        file, incomplete = export_case(dir, name, definition, line)
        src = read(file, String)
        err = load(src)
        print("$name: translator_incomplete_warning=$incomplete load=", describe(err))
        if undefined === nothing
            err === nothing || error("control $name does not load: $(describe(err))")
            println(" expected=loaded")
            continue
        end
        println(" expected=loaded or translator warning; `$undefined` defined in SciBmad/Beamlines/BeamTracking: ",
                defined_anywhere(undefined))
        if incomplete || err === nothing
            continue
        end
        (err isa UndefVarError && err.var == undefined) || error("$name: unexpected load failure: $(describe(err))")
        global reproduced += 1
        if undefined == :Yoshida && defined_anywhere(:Symplectic)
            fixed = load(replace(src, "tracking_method = Yoshida(" => "tracking_method = Symplectic("))
            fixed === nothing || error("$name: replacing Yoshida by Symplectic does not load: $(describe(fixed))")
            println("  $name with Yoshida replaced by Symplectic: loaded")
        elseif undefined == :Yoshida
            # Beamlines 0.12 owns the integrators (`Implicit` for field potentials), takes the step
            # count as the element's `n_steps` and renames `LineElement` to `LatElement`.
            yoshida = r"tracking_method = Yoshida\(order = (\d+), n_steps = (\d+)\)"
            method_only = replace(src, yoshida => s"tracking_method = Implicit(order = \1), n_steps = \2")
            println("  $name with Yoshida replaced by Implicit: ", describe(load(method_only)))
            fixed = load(replace(method_only, "LineElement(" => "LatElement("))
            fixed === nothing || error("$name: replacing Yoshida by Implicit and LineElement by LatElement does not load: $(describe(fixed))")
            println("  $name with Yoshida replaced by Implicit and LineElement by LatElement: loaded")
        end
    end
    println("cases emitting an undefined name without a translator warning: $reproduced of 10")
    println(reproduced > 0 ? "DEFECT REPRODUCED" : "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-10-22</span> | bmad-ecosystem 20261020-0 (`19b8afb46a40`), source reading of the writer and the SciBmad 0.6.0 release packages; nothing executed |
| Confirmed<br><small class="bb-scope">planar wigglers, undulators and eight constructors; not NullEle, Ramper or RFBend</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | bmad-ecosystem 20261105-0 (`dcefbd50e0da`), production bmad_to_scibmad; SciBmad ae9423d703b4, BeamTracking 0bf3585fdc9c, Beamlines 35fe0162c72d; Julia 1.13.2, CPU, one thread |

