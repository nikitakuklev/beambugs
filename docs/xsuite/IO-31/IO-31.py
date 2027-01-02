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
