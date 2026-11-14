"""IO-31: Independent covariance, public reloads and four collimator classes

Setup: Pass --api modern for Xcoll 0.13.1 or --api legacy for Xcoll 0.12.5.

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
    # to the getter's six-decimal gap precision, rather than exact physical jaws.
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
