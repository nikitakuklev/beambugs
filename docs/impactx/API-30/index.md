---
title: "API-30: Inputs files ignore the documented element key unit, so SI strengths are read as rigidity-normalized"
hide:
  - toc
---

# API-30 — Inputs files ignore the documented element key `unit`, so SI strengths are read as rigidity-normalized

| | |
|---|---|
| Code | [ImpactX](../index.md) · Python API |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`InitElement.cpp`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/InitElement.cpp#L364)<br>[`<solenoid_softedge_name>.unit`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L2193-L2197)<br>[`<quad_chromatic_name>.k`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L1516-L1522)<br>[kicker key](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L1016-L1020)<br>[`<quadrupole_softedge_chromatic_name>.units`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L1777-L1781)<br>[`gscale` description](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L1730-L1737)<br>[`py::arg("unit")`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L917)<br>[`elements.cpp#L3260`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L3260)<br>[`Kicker.H#L116`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/Kicker.H#L116)<br>[`ChrQuad.H#L115`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrQuad.H#L115)<br>[`SoftSol.H#L412-L415`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L412-L415)<br>[`ChrSoftQuad.H#L201`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L201)<br>[`Warnings.cpp#L95`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/initialization/Warnings.cpp#L95)<br>[`amrex.abort_on_unused_inputs`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/docs/source/usage/parameters.rst#L3256-L3261)<br>[`examples/CMakeLists.txt#L114`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/examples/CMakeLists.txt#L114) |

The inputs-file reference documents the parameter key `<name>.unit` for nine elements (`cfbend_exact`, `kicker`, `multipole_exact`, `plasma_lens_chromatic`, `quad_chromatic`, `quad_exact`, `quadedge`, `solenoid_softedge` and the tapered plasma lens) and refers to `unit = 0` or `1` in the `gscale` text of `quadrupole_softedge_chromatic`, while the reader queries only `<name>.units`. With `<name>.unit = 1` (`T-m` for the kicker) all ten elements keep their default unit, so SI strengths are read as rigidity-normalized and act Bρ times as strongly as intended (Bρ is the magnetic rigidity in T·m). For a 2 GeV kinetic-energy proton (Bρ = 9.288 T·m), a 0.02 T·m kick gives pₓ = 0.02 instead of 2.153×10⁻³. Only AMReX's unused-parameter notice appears; `<name>.units` and Python `unit` work.

Run `python API-30.py`.

??? example "Reproducer: API-30.py"

    [Download API-30.py](API-30.py)

    ```python
    """API-30: Inputs files ignore the documented element key `unit`, so SI strengths are read as rigidity-normalized

    The inputs-file reference documents the parameter key `<name>.unit` for nine elements
    (`cfbend_exact`, `kicker`, `multipole_exact`, `plasma_lens_chromatic`, `quad_chromatic`,
    `quad_exact`, `quadedge`, `solenoid_softedge` and the tapered plasma lens) and refers to
    `unit = 0` or `1` in the `gscale` text of `quadrupole_softedge_chromatic`, while the reader
    queries only `<name>.units`. With `<name>.unit = 1` (`T-m` for the kicker) all ten elements keep
    their default unit, so SI strengths are read as rigidity-normalized and act Bρ times as strongly
    as intended (Bρ is the magnetic rigidity in T·m). For a 2 GeV kinetic-energy proton
    (Bρ = 9.288 T·m), a 0.02 T·m kick gives pₓ = 0.02 instead of 2.153×10⁻³. Only AMReX's
    unused-parameter notice appears; `<name>.units` and Python `unit` work.

    The script runs one simulation per child process: each child reads a one-element lattice from an
    inputs file, tracks one off-axis proton through it and prints the element's unit setting and the
    final coordinates. For a kicker, a chromatic quadrupole, a soft-edge solenoid and a chromatic
    soft-edge quadrupole it writes the SI strength with `<name>.unit`, the same strength with
    `<name>.units`, and the strength divided by the rigidity Bρ, computed here, without a unit key.
    The last is the expected element, since the documentation defines the SI value as Bρ times the
    normalized one; closed-form maps of the kicker and the quadrupole check both readings.
    """

    import os

    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[name] = "1"

    import json
    import math
    import subprocess
    import sys
    import tempfile

    import impactx

    # Reference particle: proton of kinetic energy T = 2000 MeV. Magnetic rigidity
    # B rho = p / e = sqrt(T^2 + 2 T m c^2) / (c e), in T m with energies in eV (CODATA 2022).
    KIN_MEV = 2000.0
    PROTON_MEV = 938.27208943
    C_LIGHT = 299792458.0
    BRHO = math.sqrt(KIN_MEV**2 + 2.0 * KIN_MEV * PROTON_MEV) * 1.0e6 / C_LIGHT
    X0, Y0 = 5.0e-3, 3.0e-3  # initial particle: x, y in m; px = py = t = pt = 0

    # inputs type: SI strengths, the SI value of the unit key, other keys. The documentation
    # (parameters.rst) gives each strength as "(SI value) / (magnetic rigidity in T-m) if unit = 0,
    # OR the SI value if unit = 1" (kicker: unit = dimensionless or T-m), and each element applies
    # S / rigidity when its unit is SI (Kicker.H L116, ChrQuad.H L115, SoftSol.H L412-L415,
    # ChrSoftQuad.H L201).
    ELEMENTS = {
        "kicker": ({"xkick": 0.02, "ykick": 0.0}, "T-m", {}),
        "quad_chromatic": ({"k": 10.0}, "1", {"ds": 0.5}),
        # default on-axis profile of the inputs file
        "solenoid_softedge": ({"bscale": 4.0}, "1", {"ds": 0.5}),
        # default on-axis profile; parameters.rst documents .units, while its gscale text says unit = 0/1
        "quadrupole_softedge_chromatic": ({"gscale": 10.0}, "1", {"ds": 0.5}),
    }
    VARIANTS = (
        ("documented", "SI strength, key <name>.unit as documented"),
        ("units", "SI strength, key <name>.units"),
        ("normalized", "strength / B rho, no unit key"),
    )


    def inputs_file(element, variant):
        strengths, si, other = ELEMENTS[element]
        if variant == "normalized":
            strengths = {k: v / BRHO for k, v in strengths.items()}
        lines = ["lattice.elements = el", f"el.type = {element}"]
        lines += [f"el.{k} = {v!r}" for k, v in {**strengths, **other}.items()]
        if variant == "documented":
            lines.append(f"el.unit = {si}")
        elif variant == "units":
            lines.append(f"el.units = {si}")
        return "\n".join(lines) + "\n"


    def child(path):
        """One simulation: the element of the inputs file at path, one proton tracked."""
        import numpy as np
        from impactx import ImpactX

        sim = ImpactX()
        try:
            sim.particle_shape = 2
            sim.space_charge = False
            sim.slice_step_diagnostics = False
            sim.diagnostics = False
            # load_inputs_file() needs an initialized AMReX, which init_grids() provides
            sim.init_grids()
            sim.load_inputs_file(path)
            ref = sim.beam.ref
            ref.set_species("proton").set_kin_energy_MeV(KIN_MEV)
            one = np.ones(1)
            qm_eev = ref.charge_qe / (ref.mass_MeV * 1.0e6)
            sim.beam.add_n_particles(X0 * one, Y0 * one, 0 * one, 0 * one, 0 * one, 0 * one, qm_eev, w=one)
            sim.init_lattice_elements_from_inputs()
            unit = sim.lattice[0].to_dict()["unit"]
            sim.track_particles()
            row = sim.beam.to_df().iloc[0]
            out = {k: float(row[c]) for k, c in (("x", "position_x"), ("y", "position_y"), ("px", "momentum_x"), ("py", "momentum_y"))}
            print("RESULT " + json.dumps({"unit": unit, "brho": ref.rigidity_Tm, **out}), flush=True)
        finally:
            sim.finalize()


    def run(tmp, element, variant):
        path = os.path.join(tmp, f"{element}-{variant}.in")
        with open(path, "w") as f:
            f.write(inputs_file(element, variant))
        proc = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--child", path],
            cwd=tmp,
            check=False,
            capture_output=True,
            text=True,
            timeout=120,
        )
        lines = proc.stdout.splitlines()
        result = [ln for ln in lines if ln.startswith("RESULT ")]
        if proc.returncode != 0 or len(result) != 1:
            raise RuntimeError(f"{element} {variant}: exit {proc.returncode}\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}")
        # AMReX lists inputs keys that nothing read, under "Unused ParmParse Variables:"
        notice = sorted({ln.split("(")[0].strip() for ln in lines if ln.strip().startswith("[TOP]::")})
        return json.loads(result[0][len("RESULT ") :]), notice


    def closed_form(element, scale):
        """(x, y, px, py) after the element for the strengths times scale (1/B rho or 1)."""
        strengths, _, other = ELEMENTS[element]
        if element == "kicker":
            # thin kick: px += xkick * scale, py += ykick * scale
            return X0, Y0, strengths["xkick"] * scale, strengths["ykick"] * scale
        if element == "quad_chromatic":
            # on-momentum thick quadrupole of normalized gradient g, w = sqrt(g), length L
            g, L = strengths["k"] * scale, other["ds"]
            w = math.sqrt(g)
            return X0 * math.cos(w * L), Y0 * math.cosh(w * L), -w * X0 * math.sin(w * L), w * Y0 * math.sinh(w * L)
        return None


    def change(r):
        return [r["x"] - X0, r["y"] - Y0, r["px"], r["py"]]


    def rel(a, b):
        """Largest difference of the coordinate changes, relative to the largest change of b."""
        return max(abs(p - q) for p, q in zip(a, b)) / max(abs(q) for q in b)


    def fmt(r):
        return " ".join(f"{k}={r[k]:.10e}" for k in ("x", "y", "px", "py"))


    if __name__ == "__main__" and sys.argv[1:2] == ["--child"]:
        child(sys.argv[2])
        sys.exit(0)

    print(f"impactx {impactx.__version__}")
    print(f"proton, kinetic energy {KIN_MEV:g} MeV: B rho = sqrt(T^2 + 2 T m c^2)/(c e) = {BRHO:.10g} T m")
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for element, (strengths, si, other) in ELEMENTS.items():
            print(f"=== {element}: " + ", ".join(f"{k} = {v:g}" for k, v in {**strengths, **other}.items()) + f", SI unit value {si}")
            res = {}
            for variant, text in VARIANTS:
                r, notice = run(tmp, element, variant)
                res[variant] = r
                print(f"  {variant} ({text}): unit read back {r['unit']!r}; {fmt(r)}; unused-key notice: {notice or 'none'}")
            # the run's own rigidity agrees with the one computed here
            assert abs(res["normalized"]["brho"] / BRHO - 1) < 1e-9
            expected = change(res["normalized"])
            for variant in ("units", "documented"):
                d = rel(change(res[variant]), expected)
                print(f"  {variant}: coordinate change differs from the normalized-strength run by {d:.1e} (relative)")
            cf = closed_form(element, 1.0 / BRHO)
            if cf is not None:
                si_map = [cf[0] - X0, cf[1] - Y0, cf[2], cf[3]]
                raw = closed_form(element, 1.0)
                raw_map = [raw[0] - X0, raw[1] - Y0, raw[2], raw[3]]
                print(
                    f"  closed form: normalized-strength run vs map with S / B rho {rel(expected, si_map):.1e}; "
                    f"documented-key run vs map with S read as normalized {rel(change(res['documented']), raw_map):.1e}"
                )
            bad = rel(change(res["documented"]), expected) > 1e-6
            assert rel(change(res["units"]), expected) < 1e-6
            failures += bad
            print(
                f"{element} with <name>.unit: observed={fmt(res['documented'])}, unit {res['documented']['unit']!r}; "
                f"expected={fmt(res['normalized'])} (SI strength / B rho, the documented meaning of the SI unit)"
            )
    print(f"elements whose documented unit key is ignored: {failures} of {len(ELEMENTS)}; expected 0")
    print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">soft-edge solenoid</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | high | <span class="bb-nowrap">2026-11-28</span> | 26.11 (`f2d3bf8f8a6f`), impactx-noacc 26.11 wheel, CPU, double, serial |

