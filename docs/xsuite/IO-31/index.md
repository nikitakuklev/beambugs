---
title: "IO-31: Optics-assigned collimators serialize mutually exclusive jaw and gap fields"
hide:
  - toc
---

# IO-31 — Optics-assigned collimators serialize mutually exclusive jaw and gap fields

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xcoll release [v0.13.4](https://github.com/xsuite/xcoll/tree/v0.13.4) (`06d0ce0`) |
| Source | [BaseCollimator serialization and constructor](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L270-L314)<br>[Gap getters](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L991-L1016)<br>[BaseCrystal](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L1225-L1275)<br>[HybridClass.to_dict and _static_from_dict](https://github.com/xsuite/xobjects/blob/fa6d954aa2ad9ae7034cb1b53c667d3929c0ffe3/xobjects/hybrid_class.py#L293-L343)<br>[save/load contract](https://github.com/xsuite/xsuite/blob/54569d7408238c560265728a45b2ce87ee900223/docs/environment.rst#L1055-L1084) |

Saving a finite-jaw collimator after assigning reference optics writes both physical jaw positions (`jaw`) and beam-size gaps (`gap`). Reloading the saved dictionary or JSON raises `ValueError` because the constructor rejects payloads containing both fields, whereas the save/load interface is documented to reconstruct saved elements, lines, and environments. For a 0.6000 m absorber with jaws at ±2.000 mm in a 7.000 TeV/c proton beam with 3.500 µm normalized emittance at horizontal β function 100.0 m, the saved gap is 9.234 beam sizes and neither the element nor its line reloads. `BlackAbsorber`, `BlackCrystal`, `EverestCollimator`, and `EverestCrystal` dictionaries all exhibit the conflict. Unassigned zero-tilt jaw-only absorbers and assigned fully open jaws reload without error.

Run `python IO-31.py`.

??? example "Reproducer: IO-31.py"

    [Download IO-31.py](IO-31.py)

    ```python
    """IO-31: Optics-assigned collimators serialize mutually exclusive jaw and gap fields

    Saving a finite-jaw collimator after assigning reference optics writes both physical jaw positions (`jaw`) and beam-size gaps (`gap`). Reloading the saved dictionary or JSON raises `ValueError` because the constructor rejects payloads containing both fields, whereas the save/load interface is documented to reconstruct saved elements, lines, and environments. For a 0.6000 m absorber with jaws at ±2.000 mm in a 7.000 TeV/c proton beam with 3.500 µm normalized emittance at horizontal β function 100.0 m, the saved gap is 9.234 beam sizes and neither the element nor its line reloads. `BlackAbsorber`, `BlackCrystal`, `EverestCollimator`, and `EverestCrystal` dictionaries all exhibit the conflict. Unassigned zero-tilt jaw-only absorbers and assigned fully open jaws reload without error.

    The script assigns analytic drift optics to an absorber and checks element dictionaries and line JSON reloads against physical-geometry preservation. Controls cover unassigned zero-tilt jaws, pending gaps, open jaws, copying, and removal of the derived gap. Additional cases exercise a gap-origin setting, one-sided jaws, inactive elements, and transverse rotation.
    """

    import contextlib
    import importlib
    import io
    import json
    import math
    import os
    import platform

    for variable in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[variable] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import xcoll as xc
    import xobjects as xo
    import xtrack as xt

    LENGTH = 0.6
    JAW = 0.002
    NEMITT = 3.5e-6
    BETX = 100.0
    BETY = 120.0
    P0C = 7e12
    BETA_GAMMA = P0C / xt.PROTON_MASS_EV
    CONFLICT = "Cannot use both `jaw` and `gap`!"


    def assign(element):
        # At a waist, drift transport gives beta(s)=beta*+s²/beta*,
        # alpha(s)=-s/beta*. The orbit is zero and gamma_Twiss=1/beta*.
        s = np.array([0.0, LENGTH])
        table = xt.Table(dict(
            name=np.array(["coll", "end"]), s=s,
            betx=BETX + s*s/BETX, bety=BETY + s*s/BETY,
            alfx=-s/BETX, alfy=-s/BETY, x=np.zeros(2), y=np.zeros(2),
        ))
        element.assign_optics(
            name="coll", twiss=table, nemitt_x=NEMITT, nemitt_y=NEMITT,
            beta_gamma_rel=BETA_GAMMA,
        )
        assert element.optics_ready()
        return element


    def payload(element, *, mediated=True):
        data = element.to_dict()
        return json.loads(json.dumps(data, cls=xo.JEncoder)) if mediated else data


    def geometry(element):
        # Compare the saved physical configuration, not the deliberately omitted
        # optics rows or a derived gap that cannot be recalculated without them.
        return {key: getattr(element, key) for key in (
            "length", "jaw", "angle", "tilt", "side", "align", "active",
        )}


    def roundtrip(label, element, *, mediated=True, remove_gap=False):
        data = payload(element, mediated=mediated)
        if remove_gap:
            data.pop("gap", None)
        try:
            restored = type(element).from_dict(data)
        except ValueError as exc:
            if str(exc) != CONFLICT:
                raise
            print(f"{label}: observed=ValueError({exc}) expected=reload_success "
                  "derivation=from_dict_must_accept_to_dict_geometry")
            return True
        assert geometry(restored) == geometry(element), label
        if not element.optics_ready():
            assert restored.gap == element.gap, label
        print(f"{label}: observed=reload_success,geometry_equal=True "
              "expected=reload_success,geometry_equal=True "
              "derivation=serialized_physical_configuration_is_preserved")
        return False


    def line_roundtrip(label, element):
        line = xt.Line(elements=[element], element_names=["coll"])
        stream = io.StringIO()
        line.to_json(stream)
        stream.seek(0)
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                restored = xt.Line.from_json(stream, classes=(type(element),), verbose=False)
        except ValueError as exc:
            if str(exc) != CONFLICT:
                raise
            print(f"{label}: observed=0/1_lines_reloaded,ValueError({exc}) "
                  "expected=1/1_lines_reloaded "
                  "derivation=Line.to_json/from_json_preserves_element_geometry")
            return True
        assert restored.element_names == ["coll"]
        assert geometry(restored.get("coll")) == geometry(element)
        print(f"{label}: observed=1/1_lines_reloaded,geometry_equal=True "
              "expected=1/1_lines_reloaded,geometry_equal=True "
              "derivation=Line.to_json/from_json_preserves_element_geometry")
        return False


    def main():
        print(f"RUNTIME: python={platform.python_version()} context=ContextCpu "
              "kernels=none seed=none_deterministic")
        for name in ("xsuite", "xtrack", "xcoll", "xobjects", "xdeps", "xpart", "xfields"):
            module = importlib.import_module(name)
            print(f"PACKAGE: {name}={module.__version__} path={module.__file__}")

        plain = xc.BlackAbsorber(length=LENGTH, jaw=JAW)
        assert not roundtrip("CONTROL_unassigned_jaw", plain)
        assert not line_roundtrip("CONTROL_unassigned_line", plain)
        pending = xc.BlackAbsorber(length=LENGTH, gap=6.0, emittance=NEMITT)
        assert not roundtrip("CONTROL_pending_gap", pending)
        opened = assign(xc.BlackAbsorber(length=LENGTH))
        assert not roundtrip("CONTROL_assigned_open_jaws", opened)

        assigned = assign(xc.BlackAbsorber(length=LENGTH, jaw=JAW))
        data = payload(assigned)
        # Normalized emittance epsilon_n=(beta_rel*gamma_rel)*epsilon_geom;
        # sigma_x=sqrt(beta_x*epsilon_geom), gap=(jaw-x_closed_orbit)/sigma_x.
        sigma = math.sqrt(BETX*NEMITT/BETA_GAMMA)
        expected_gap = round(JAW/sigma, 6)  # Public gap getter rounds to 6 decimals.
        assert data["gap"] == expected_gap
        assert np.allclose(data["jaw"], [JAW, -JAW], rtol=0, atol=1e-14)
        print(f"GEOMETRY: observed_jaw_mm=[{data['jaw'][0]*1e3:.3f},"
              f"{data['jaw'][1]*1e3:.3f}],gap_sigma={data['gap']:.4g} "
              f"expected_jaw_mm=[2.000,-2.000],gap_sigma={expected_gap:.4g},"
              f"sigma_mm={sigma*1e3:.4g} "
              f"inputs=length_m={LENGTH:.4f},p0c_TeV={P0C/1e12:.3f},beta_x_m={BETX:.1f},"
              f"nemitt_um={NEMITT*1e6:.3f} "
              "derivation=sigma=sqrt(beta_x*epsilon_n/(p0c/mass0));gap=jaw/sigma")
        defects = [roundtrip("ASSIGNED_element_JSON", assigned)]
        defects.append(roundtrip("ASSIGNED_element_direct_dict", assigned, mediated=False))
        defects.append(line_roundtrip("ASSIGNED_line_JSON", assigned))

        copied = assigned.copy()
        assert geometry(copied) == geometry(assigned) and copied.optics_ready()
        print("CONTROL_assigned_copy: observed=geometry_equal=True,optics_ready=True "
              "expected=geometry_equal=True,optics_ready=True "
              "derivation=copy_preserves_physical_configuration_and_reference_optics")
        assert not roundtrip("CONTROL_drop_derived_gap", assigned, remove_gap=True)

        variants = [
            ("ASSIGNED_gap_origin", xc.BlackAbsorber(length=LENGTH, gap=6.0)),
            ("ASSIGNED_left_only", xc.BlackAbsorber(length=LENGTH, jaw=JAW, side="left")),
            ("ASSIGNED_inactive", xc.BlackAbsorber(length=LENGTH, jaw=JAW, active=False)),
            ("ASSIGNED_rotated", xc.BlackAbsorber(length=LENGTH, jaw=JAW, angle=90)),
        ]
        for label, element in variants:
            defects.append(roundtrip(label, assign(element)))
        print(f"COUNTS: observed={sum(defects)}/{len(defects)}_assigned_reloads_rejected "
              "expected=0_rejected derivation=each_dictionary_is_produced_by_its_own_element")
        print("DEFECT REPRODUCED" if any(defects) else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

??? example "Reproducer: IO-31-classes.py"

    [Download IO-31-classes.py](IO-31-classes.py)

    ```python
    """IO-31: Independent covariance, public reloads and four collimator classes

    Setup: Pass `--api modern` for Xcoll >= 0.13.1 or `--api legacy` for Xcoll 0.12.5.

    The script propagates covariance matrices and orbit vectors analytically before assigning optics through the public line API. It checks element, line and environment reconstruction, four element classes on the modern API, and geometry-preserving controls.
    """

    import os

    for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                      "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC"):
        os.environ[_variable] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_FORCE_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import argparse
    import copy
    import importlib
    import io
    import json
    import math
    import platform

    import numpy as np
    import xcoll as xc
    import xobjects as xo
    import xtrack as xt

    EPS_N = np.array([2.5e-6, 3.0e-6])
    P0C = 450e9
    LENGTH = 0.8
    ANGLE = 27.0
    JAWS = [0.0027, -0.0018]
    CONFLICT = "Cannot use both `jaw` and `gap`!"


    def covariance(beta, alpha):
        # det(C)=1; multiplying by geometric emittance gives the beam covariance.
        return np.array([[beta, -alpha], [-alpha, (1 + alpha**2) / beta]])


    def fixture(element):
        line = xt.Line(
            elements={
                "approach": xt.Drift(length=1.3),
                "absorber": element,
                "exit": xt.Drift(length=0.7),
                "lens": xt.Multipole(knl=[0.0, 0.12]),
                "tail": xt.Drift(length=1.1),
            },
            particle_ref=xt.Particles(p0c=P0C),
        )
        table = line.get_table()
        covariances = [covariance(40.0, 0.4), covariance(30.0, -0.2)]
        orbits = [np.array([2e-4, 1e-5]), np.array([-1e-4, -7e-6])]
        rows = []
        for name in table.name:
            rows.append([
                covariances[0][0, 0], covariances[1][0, 0],
                -covariances[0][0, 1], -covariances[1][0, 1],
                orbits[0][0], orbits[1][0], orbits[0][1], orbits[1][1],
            ])
            if name == "_end_point":
                break
            if name == "lens":
                maps = [np.array([[1.0, 0.0], [-0.12, 1.0]]),
                        np.array([[1.0, 0.0], [0.12, 1.0]])]
            else:
                distance = float(line.get(name).length)
                maps = [np.array([[1.0, distance], [0.0, 1.0]])] * 2
            covariances = [m @ c @ m.T for m, c in zip(maps, covariances)]
            orbits = [m @ v for m, v in zip(maps, orbits)]
            for c in covariances:
                np.testing.assert_allclose(np.linalg.det(c), 1.0, rtol=0, atol=2e-14)
        fields = ["betx", "bety", "alfx", "alfy", "x", "y", "px", "py"]
        data = dict(name=table.name.copy(), s=table.s.copy())
        data.update(zip(fields, np.array(rows).T))
        return line, xt.Table(data)


    def assign(line, twiss, api):
        if api == "modern":
            line.xcoll.collimators.assign_optics(
                nemitt_x=EPS_N[0], nemitt_y=EPS_N[1], twiss=twiss)
        else:
            line.collimators.assign_optics(
                nemitt_x=EPS_N[0], nemitt_y=EPS_N[1], twiss=twiss)


    def geometry(element):
        return {
            "length": float(element.length), "jaw": element.jaw,
            "angle": element.angle, "side": element.side,
        }


    def same_geometry(element, expected):
        assert geometry(element) == expected


    def reject(label, action):
        try:
            action()
        except ValueError as exc:
            if str(exc) != CONFLICT:
                raise
            print(f"{label}: observed=ValueError({exc}) expected=successful_reload "
                  "derivation=save/load_preserves_physical_geometry")
            return 1
        print(f"{label}: observed=successful_reload expected=successful_reload "
                  "derivation=save/load_preserves_physical_geometry")
        return 0


    def main():
        parser = argparse.ArgumentParser()
        parser.add_argument("--api", choices=["modern", "legacy"], required=True)
        args = parser.parse_args()
        print(f"PYTHON={platform.python_version()} API={args.api}")
        for name in ["xsuite", "xtrack", "xcoll", "xobjects", "xdeps", "xpart", "xfields"]:
            module = importlib.import_module(name)
            print(f"PACKAGE {name} version={module.__version__} path={module.__file__}")

        raw = xc.BlackAbsorber(length=LENGTH, jaw=JAWS, angle=ANGLE)
        line, twiss = fixture(raw)
        original = geometry(raw)
        # Jaw setters translate from the +/-3 m open positions. Replay those two
        # binary64 additions to pin the actual geometry without a loose tolerance.
        assert original["jaw"] == [3.0 + (JAWS[0] - 3.0), -3.0 + (JAWS[1] + 3.0)]
        unassigned = line.to_dict()
        same_geometry(xt.Line.from_dict(copy.deepcopy(unassigned)).get("absorber"), original)
        print("CONTROL_unassigned_line: observed=reload_and_geometry_equal expected=same")
        assign(line, twiss, args.api)
        assert raw.optics_ready()
        same_geometry(raw, original)

        # Project the independently propagated covariance onto the rotated jaw normal.
        # beta*gamma=p/(mc), so no beta0/gamma0 getter supplies the expected beam size.
        beta_gamma = P0C / float(line.particle_ref.mass0)
        beta = np.array([twiss["betx", "absorber"], twiss["bety", "absorber"]])
        angle = math.radians(ANGLE)
        normal = np.array([math.cos(angle), math.sin(angle)])
        sigma = math.sqrt(float(np.sum(normal**2 * beta * EPS_N / beta_gamma)))
        orbit = float(normal @ np.array([twiss["x", "absorber"], twiss["y", "absorber"]]))
        gaps = [round((jaw - orbit) / sigma, 6) for jaw in JAWS]
        np.testing.assert_allclose(raw.gap, gaps, rtol=0, atol=0)
        print(f"INDEPENDENT_COVARIANCE: sigma_mm={sigma*1e3:.4g} "
              f"orbit_mm={orbit*1e3:.4g} gap={gaps} "
              f"jaw_mm={[v*1e3 for v in JAWS]} expected=matrix_covariance_projection")

        saved = raw.to_dict()
        print("WIRE: " + json.dumps(saved, cls=xo.JEncoder, sort_keys=True))
        assert saved["jaw"] == original["jaw"]
        np.testing.assert_allclose(saved["gap"], gaps, rtol=0, atol=0)
        no_cpu_copy = raw.to_dict(copy_to_cpu=False)
        assert no_cpu_copy["jaw"] == saved["jaw"] and no_cpu_copy["gap"] == saved["gap"]
        failures = reject("ELEMENT_dict", lambda: type(raw).from_dict(copy.deepcopy(saved)))
        failures += reject("ELEMENT_no_cpu_copy", lambda: type(raw).from_dict(no_cpu_copy))
        failures += reject("LINE_dict", lambda: xt.Line.from_dict(line.to_dict()))
        buffer = io.StringIO()
        line.to_json(buffer)
        serialized = buffer.getvalue()
        failures += reject("LINE_json", lambda: xt.Line.from_json(io.StringIO(serialized)))
        failures += reject("CANONICAL_xt_load", lambda: xt.load(io.StringIO(serialized), format="json"))
        environment_buffer = io.StringIO()
        line.env.to_json(environment_buffer)
        failures += reject("ENVIRONMENT_json", lambda: xt.load(
            string=environment_buffer.getvalue(), format="json"))

        # Removing just the derived representation must restore all original geometry.
        without_gap = copy.deepcopy(saved)
        del without_gap["gap"]
        same_geometry(type(raw).from_dict(without_gap), original)
        edited_line = line.to_dict()
        del edited_line["elements"]["absorber"]["gap"]
        same_geometry(xt.Line.from_dict(edited_line).get("absorber"), original)
        print("CONTROL_remove_gap: observed=element_and_line_geometry_equal expected=same")

        # A gap-only wire record is accepted; reassigning its optics recovers the jaws
        # to the getter's six-decimal gap precision.
        gap_only = copy.deepcopy(saved)
        del gap_only["jaw"]
        restored = type(raw).from_dict(gap_only)
        restored_line, restored_twiss = fixture(restored)
        assign(restored_line, restored_twiss, args.api)
        jaw_error = float(np.max(np.abs(np.array(restored.jaw) - JAWS)))
        assert jaw_error <= sigma * 0.5001e-6
        print(f"CONTROL_remove_jaw_reassign: max_jaw_error_m={jaw_error:.4g} "
              f"expected_le={sigma*0.5001e-6:.4g} derivation=half_gap_rounding_unit_times_sigma")

        same_geometry(raw.copy(), original)
        print("CONTROL_copy: observed=geometry_equal expected=same")
        try:
            xc.BlackAbsorber(length=LENGTH, jaw=JAWS, gap=gaps)
        except ValueError as exc:
            if str(exc) != CONFLICT:
                raise
        else:
            raise AssertionError("Direct conflicting input must be rejected")
        print("CONTROL_direct_conflicting_input: observed=ValueError expected=ValueError")
        for label, element, with_optics in [
            ("pending_gap", xc.BlackAbsorber(length=LENGTH, gap=5.5, emittance=EPS_N), False),
            ("open_assigned", xc.BlackAbsorber(length=LENGTH), True),
        ]:
            control_line, control_twiss = fixture(element)
            if with_optics:
                assign(control_line, control_twiss, args.api)
            dct = element.to_dict()
            assert (dct.get("jaw") is None) or (dct.get("gap") is None)
            assert type(element).from_dict(copy.deepcopy(dct)).to_dict() == dct
            print(f"CONTROL_{label}: observed=reload_and_dict_equal expected=same")

        # Resolve the configuration's origin independently: a prescribed gap creates
        # physical jaws after optics assignment and reaches the same rejection.
        gap_element = xc.BlackAbsorber(length=LENGTH, gap=5.5)
        gap_line, gap_twiss = fixture(gap_element)
        assign(gap_line, gap_twiss, args.api)
        failures += reject("GAP_ORIGIN", lambda: type(gap_element).from_dict(gap_element.to_dict()))

        extensions = 0
        if args.api == "modern":
            # Crystal bending-field deserialization is supported on the head runtime.
            for cls, length, kwargs in [
                (xc.EverestCollimator, LENGTH, {"material": xc.materials.CarbonFibreComposite}),
                (xc.BlackCrystal, 0.004, {"bending_angle": 40e-6}),
                (xc.EverestCrystal, 0.004, {"material": xc.materials.Silicon, "bending_angle": 40e-6}),
            ]:
                element = cls(length=length, jaw=0.0027, **kwargs)
                extension_line, extension_twiss = fixture(element)
                assign(extension_line, extension_twiss, args.api)
                extensions += reject(cls.__name__, lambda e=element: type(e).from_dict(e.to_dict()))

        print(f"COUNTS: primary_rejections={failures}/7 extension_rejections={extensions} "
              "expected_rejections=0 controls=7/7")
        if failures == 7 and extensions == (3 if args.api == "modern" else 0):
            print("DEFECT REPRODUCED")
        else:
            print("NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xcoll 0.13.1 main, Xsuite 0.69.0 head set (`cbf03dc74ca7d602c1a3541b1cf66064b64c8d3a`), Python 3.13.12, CPU, binary64, one numerical thread, no kernels |
| Confirmed<br><small class="bb-scope">optics-assigned BlackAbsorber element/line/environment reloads; BlackCrystal, EverestCollimator and EverestCrystal dictionaries on head</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xcoll 0.13.1 main, Xsuite 0.69.0 head set (`cbf03dc74ca7d602c1a3541b1cf66064b64c8d3a`), Python 3.13.12, CPU, binary64, one numerical thread, no tracking kernels |

