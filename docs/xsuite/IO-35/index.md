---
title: "IO-35: Tilted collimators serialize mutually exclusive jaw corners and tilt"
hide:
  - toc
---

# IO-35 — Tilted collimators serialize mutually exclusive jaw corners and tilt

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xcoll release [v0.13.4](https://github.com/xsuite/xcoll/tree/v0.13.4) (`06d0ce0`) |
| Source | [`BaseCollimator`'s serialized fields, base.py:270–275](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L270-L275)<br>[`jaw` getter, base.py:443–452](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L443-L452)<br>[`HybridClass.to_dict`, hybrid_class.py:293–333](https://github.com/xsuite/xobjects/blob/fa6d954aa2ad9ae7034cb1b53c667d3929c0ffe3/xobjects/hybrid_class.py#L293-L333)<br>[`BaseCollimator.__init__`, base.py:307–315](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L307-L315)<br>[`_serialize_element` and `_deserialize_element`, line.py:7965–7981](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/line.py#L7965-L7981)<br>[collimation documentation, collimation.rst:47–76](https://github.com/xsuite/xsuite/blob/54569d7408238c560265728a45b2ce87ee900223/docs/collimation.rst#L47-L76)<br>[absorber tests, test_black_absorber.py:49–75](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/tests/test_black_absorber.py#L49-L75)<br>[save/load documentation, environment.rst:1055–1084](https://github.com/xsuite/xsuite/blob/54569d7408238c560265728a45b2ce87ee900223/docs/environment.rst#L1055-L1084) |

Saving a finite-jaw `BlackAbsorber` or `EverestCollimator` with tilted jaws and no assigned reference optics writes both the four jaw-corner positions and the tilt. Reloading the emitted dictionary—or a saved `Line` or `Environment` containing that element—raises `ValueError` because the constructor rejects payloads carrying both jaw corners and tilt, whereas the save/load interface is documented to reconstruct saved elements, lines, and environments. For a 0.8000 m absorber with jaws at +2.500/−1.750 mm tilted by +0.1500/−0.08000 mrad (shifting the jaw ends by 60.00 µm and 32.00 µm), the saved element and its line fail to reload. Without optics, untilted jaws, fully open jaws, `BlackCrystal`, and `EverestCrystal` reload without error.

Run `python IO-35.py`.

??? example "Reproducer: IO-35.py"

    [Download IO-35.py](IO-35.py)

    ```python
    """IO-35: Tilted collimators serialize mutually exclusive jaw corners and tilt

    Saving a finite-jaw `BlackAbsorber` or `EverestCollimator` with tilted jaws and no assigned reference optics writes both the four jaw-corner positions and the tilt. Reloading the emitted dictionary—or a saved `Line` or `Environment` containing that element—raises `ValueError` because the constructor rejects payloads carrying both jaw corners and tilt, whereas the save/load interface is documented to reconstruct saved elements, lines, and environments. For a 0.8000 m absorber with jaws at +2.500/−1.750 mm tilted by +0.1500/−0.08000 mrad (shifting the jaw ends by 60.00 µm and 32.00 µm), the saved element and its line fail to reload. Without optics, untilted jaws, fully open jaws, `BlackCrystal`, and `EverestCrystal` reload without error.

    The script builds tilted collimators without reference optics, checks their corners against rigid jaw rotations about each midpoint, and reloads emitted element dictionaries, a line, and an environment. Controls check both non-conflicting payload forms (omitting tilt or replacing corners with centers), in-memory copy, untilted and fully open jaws, crystals, and direct conflicting constructor input.
    """

    import copy
    import importlib
    import io
    import json
    import math
    import os
    import platform
    from typing import Any

    for _name in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[_name] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import xcoll as xc
    import xtrack as xt

    CONFLICTS = {
        "Cannot specify jaw corners and `tilt`!",
        "Cannot specify jaw corners and `tilt_rad`!",
    }
    LENGTH = 0.8
    CENTERS = [0.0025, -0.00175]
    FIELDS = ["length", "angle_deg", "side", "jaw", "tilt_rad"]
    defects = []


    def rotated_corners(centers, tilts):
        # Each endpoint is P = (center, L/2) + R(theta) (0, -/+ L/2) in (transverse u,
        # longitudinal s); the rotation keeps the jaw length L and its midpoint.
        result = []
        for center, theta in zip(centers, tilts):
            rot = np.array([[math.cos(theta), math.sin(theta)], [-math.sin(theta), math.cos(theta)]])
            pts = (rot @ np.array([[0., 0.], [-LENGTH / 2, LENGTH / 2]])).T + [center, LENGTH / 2]
            assert abs(np.linalg.norm(pts[1] - pts[0]) - LENGTH) <= 2e-16
            result.append(pts)
        return np.array(result)


    def same_geometry(original, restored):
        fields = FIELDS + [p + j + e for p in ("jaw_", "jaw_s_") for j in "LR" for e in "UD"]
        return all(getattr(original, f) == getattr(restored, f) for f in fields)


    def reload(label, function):
        try:
            restored = function()
        except ValueError as exc:
            if str(exc) not in CONFLICTS:
                raise
            defects.append(label)
            print(f"RELOAD {label}: observed=ValueError({exc}) expected=reload_with_saved_geometry "
                  "derivation=from_dict/xt.load must accept the writer's own payload")
            return None
        print(f"RELOAD {label}: observed=reloaded expected=reloaded")
        return restored


    def control(label, original, restored):
        assert same_geometry(original, restored), label
        print(f"CONTROL {label}: observed=corners_and_longitudinal_endpoints_equal expected=equal")


    def check_case(label, cls=xc.BlackAbsorber, *, side="both", corner_input=False,
                   tilts=(150e-6, -80e-6), angle=23.0, active=True):
        expected = rotated_corners(CENTERS, tilts)
        kwargs = dict(length=LENGTH, angle_deg=angle, side=side, active=active)
        if cls is xc.EverestCollimator:
            kwargs["material"] = xc.materials.CarbonFibreComposite
        if corner_input:
            kwargs["jaw"] = expected[:, :, 0].tolist()
        elif side == "both":
            kwargs.update(jaw=CENTERS, tilt_rad=list(tilts))
        else:
            i = 0 if side == "left" else 1
            kwargs.update(jaw=CENTERS[i], tilt_rad=tilts[i])
        element = cls(**kwargs)
        assert not element.optics_ready()
        errors = []
        for i, jaw in enumerate("LR"):
            if (side, jaw) in (("left", "R"), ("right", "L")):
                continue
            observed = np.array([[getattr(element, f"jaw_{jaw}{e}"), getattr(element, f"jaw_s_{jaw}{e}")]
                                 for e in "UD"])
            errors.append(float(np.max(np.abs(observed - expected[i]))))
        # Center setters translate from the +/-3 m open-jaw sentinel: two ulps there.
        assert max(errors) <= 2 * math.ulp(3.0), (label, errors)
        for copy_to_cpu in (True, False):
            saved = element.to_dict(copy_to_cpu=copy_to_cpu)
            assert "gap" not in saved and isinstance(saved["jaw"][0], list)
            tilt_key = "tilt_rad" if "tilt_rad" in saved else "tilt"
            print(f"PAYLOAD {label} copy_to_cpu={copy_to_cpu}: "
                  + json.dumps({k: saved.get(k) for k in ("jaw", tilt_key)})
                  + f" rigid_rotation_max_error_m={max(errors):.4g}")
            reload(f"{label}/dict/copy_to_cpu={copy_to_cpu}",
                   lambda saved=saved: cls.from_dict(copy.deepcopy(saved)))
        corners_only = copy.deepcopy(saved)
        del corners_only[tilt_key]
        control(f"{label}/remove_tilt_only", element, cls.from_dict(corners_only))
        if not corner_input:
            centers = dict(copy.deepcopy(saved), jaw=[element.jaw_L, element.jaw_R])
            control(f"{label}/centers_plus_tilt", element, cls.from_dict(centers))
        control(f"{label}/copy", element, element.copy())
        return element


    def main():
        print(f"RUNTIME python={platform.python_version()} CPU binary64 serialization; "
              "no tracking kernels; deterministic")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")

        tilts = (150e-6, -80e-6)
        shifts = [abs(c[1, 0] - c[0, 0]) / 2 for c in rotated_corners(CENTERS, tilts)]
        print(f"CASE asymmetric_rotated: length={LENGTH:.4f}_m "
              f"jaw_centers=({CENTERS[0] * 1e3:+.3f},{CENTERS[1] * 1e3:+.3f})_mm "
              f"tilts=({tilts[0] * 1e3:+.4f},{tilts[1] * 1e3:+.5f})_mrad "
              f"end_shifts=({shifts[0] * 1e6:.2f},{shifts[1] * 1e6:.2f})_um derivation=(L/2)*sin(tilt)")
        absorber = check_case("asymmetric_rotated", tilts=tilts)
        check_case("equal_tilts", tilts=(1e-4, 1e-4), angle=0.0)
        check_case("left_only", side="left")
        check_case("right_only", side="right")
        check_case("inactive", active=False)
        check_case("corner_input", corner_input=True)
        check_case("everest", cls=xc.EverestCollimator)

        line = xt.Line(elements={"coll": absorber}, particle_ref=xt.Particles(p0c=7e12))
        line_dict = line.to_dict()
        reload("line/dict", lambda: xt.Line.from_dict(copy.deepcopy(line_dict)))
        stream = io.StringIO()
        line.to_json(stream)
        line_json = stream.getvalue()
        restored = reload("line/json/xt.load", lambda: xt.load(string=line_json, format="json"))
        print(f"COUNT line/json: observed_lines_reloaded={0 if restored is None else 1}/1 expected=1/1")
        stream = io.StringIO()
        line.env.to_json(stream)
        env_json = stream.getvalue()
        reload("environment/json/xt.load", lambda: xt.load(string=env_json, format="json"))
        for value in line_dict["elements"].values():
            if value.get("__class__") == "BlackAbsorber":
                value.pop("tilt_rad", None)
                value.pop("tilt", None)
        control("line/remove_tilt_only", absorber, xt.Line.from_dict(line_dict).get("coll"))

        zero = xc.BlackAbsorber(length=LENGTH, jaw=CENTERS, tilt_rad=0.0)
        control("untilted_jaws", zero, xc.BlackAbsorber.from_dict(zero.to_dict()))
        opened = xc.BlackAbsorber(length=LENGTH, tilt_rad=1e-4)
        assert opened.to_dict().get("jaw") is None
        control("fully_open_tilted", opened, xc.BlackAbsorber.from_dict(opened.to_dict()))
        for cls in (xc.BlackCrystal, xc.EverestCrystal):
            kwargs: dict[str, Any] = dict(length=0.004, jaw=0.002, tilt_rad=1e-4, bending_angle=40e-6,
                                          width=0.002, height=0.04)
            if cls is xc.EverestCrystal:
                kwargs["material"] = xc.materials.Silicon
            crystal = cls(**kwargs)
            restored = cls.from_dict(crystal.to_dict())
            assert all(getattr(restored, f) == getattr(crystal, f)
                       for f in FIELDS + ["jaw_U", "jaw_D", "bending_radius", "bending_angle"])
            print(f"CONTROL {cls.__name__}_tilted: observed=scalar jaw and tilt reload exactly "
                  "expected=reload")
        try:
            xc.BlackAbsorber(length=LENGTH, jaw=[[0.0024, 0.0026], [-0.0018, -0.0017]], tilt_rad=1e-4)
        except ValueError as exc:
            assert str(exc) in CONFLICTS
            print(f"CONTROL direct_corners_plus_tilt: observed=ValueError({exc}) expected=ValueError")
        else:
            raise AssertionError("conflicting direct input accepted")
        print(f"COUNTS observed_rejected_reloads={len(defects)} expected=0")
        print("DEFECT REPRODUCED" if defects else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xcoll 0.13.1 (`cbf03dc74ca7d602c1a3541b1cf66064b64c8d3a`), Xsuite 0.69.0 head set; Python 3.13.12, CPU, binary64, one numerical thread, no tracking kernels |
| Confirmed<br><small class="bb-scope">unassigned tilted BlackAbsorber/EverestCollimator dictionaries and BlackAbsorber line/environment reloads</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xcoll 0.13.1 (`cbf03dc74ca7d602c1a3541b1cf66064b64c8d3a`), Xsuite 0.69.0 head set and installed Xcoll 0.12.5; Python 3.13.12, CPU, binary64, one numerical thread, no tracking kernels |

