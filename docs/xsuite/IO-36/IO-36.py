"""IO-36: Saved inactive collimators reload as active

Saving an Xcoll collimator, crystal or `EverestBlock` that was built or installed with `active=False` drops the flag, and reloading its dictionary, or a saved Line or Environment through `xt.load`, returns an active element. Its jaws then absorb or scatter particles that the saved element let through. Reloading must restore the saved state, an exact drift of the element's length; inserting only `active: 0` into the saved payload does so. In a 0.6000 m BlackAbsorber with jaws at ±2.000 mm, all seven test protons between −3.000 and +3.000 mm pass the saved element, and the four at |x| ≥ 2.500 mm are lost in the reloaded one. In-memory copies stay inactive.

Setup: Run on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

The script builds untilted inactive elements of the seven Xcoll classes that construct without an external engine, without reference optics, and reloads each through its element dictionary, a Line dictionary, and Line and Environment JSON through `xt.load`, together with an inactive collimator installed from a collimator database. It then tracks seven protons through a BlackAbsorber, a BlackCrystal and an EverestCollimator before and after reload, expecting the saved element's exact drift, and compares the reloaded element with an active control. Controls copy the element and the line, reload an active element, and insert only `active: 0` into the saved dictionary.
"""

import io

from _prebuilt import CTX, identity, kernels, np, xc, xt

P0C = 7e12  # eV, proton reference momentum
LENGTH = 0.6  # m, collimator and block length
JAW = 2e-3  # m, symmetric jaw opening; crystals use one jaw at +2 mm
X0 = np.array([0.0, 1.0e-3, -1.0e-3, 2.5e-3, -2.5e-3, 3.0e-3, -3.0e-3])
SEEDS = np.arange(1, len(X0) + 1, dtype=np.uint32)  # Everest scattering RNG
CRYSTAL = dict(length=0.004, jaw=JAW, bending_radius=61.54, width=2e-3, height=50e-3)
FIXTURES = {
    "BlackAbsorber": lambda a: xc.BlackAbsorber(length=LENGTH, jaw=JAW, active=a),
    "EverestCollimator": lambda a: xc.EverestCollimator(
        length=LENGTH, jaw=JAW, material=xc.materials.CarbonFibreComposite, active=a),
    "TransparentCollimator": lambda a: xc.TransparentCollimator(length=LENGTH, jaw=JAW, active=a),
    "BlackCrystal": lambda a: xc.BlackCrystal(**CRYSTAL, active=a),
    "EverestCrystal": lambda a: xc.EverestCrystal(
        **CRYSTAL, material=xc.materials.Silicon, active=a),
    "TransparentCrystal": lambda a: xc.TransparentCrystal(**CRYSTAL, active=a),
    "EverestBlock": lambda a: xc.EverestBlock(
        length=LENGTH, material=xc.materials.CarbonFibreComposite, active=a),
}
lost_flags = []


def line_of(element):
    return xt.Line(elements={"coll": element}, particle_ref=xt.Particles(p0c=P0C))


def json_reload(saver):
    stream = io.StringIO()
    saver.to_json(stream)
    return xt.load(string=stream.getvalue(), format="json")


def check(label, element, expected):
    observed = int(element.active)
    print(f"{label}: observed_active={observed} expected={expected}")
    return observed == expected


def route(label, element):
    if not check(f"ROUTE {label}", element, 0):
        lost_flags.append(label)


def control(label, element, expected):
    assert check(f"CONTROL {label}", element, expected), label


def reload_routes(name, make):
    cls = getattr(xc, name)
    element = make(False)
    # No reference optics: the IO-31 jaw/gap conflict cannot arise (EverestBlock has no jaws).
    assert int(element.active) == 0
    assert not (hasattr(element, "optics_ready") and element.optics_ready())
    saved = element.to_dict()
    print(f"DICT {name}: original_active=0 'active'_in_saved_dict={'active' in saved}")
    route(f"{name}/element_dict", cls.from_dict(saved))
    line = line_of(element.copy())
    route(f"{name}/line_dict", xt.Line.from_dict(line.to_dict())["coll"])
    route(f"{name}/line_json/xt.load", json_reload(line)["coll"])
    route(f"{name}/environment_json/xt.load", json_reload(line.env).elements["coll"])
    control(f"{name}/copy", element.copy(), 0)
    control(f"{name}/line_copy", line.copy()["coll"], 0)
    control(f"{name}/saved_dict_plus_active_0", cls.from_dict(dict(saved, active=0)), 0)
    control(f"{name}/active_element_dict", cls.from_dict(make(True).to_dict()), 1)


def database_route():
    # The database passes its `active` column to the constructor; before optics are
    # assigned the installed element holds a gap in beam sizes and no jaw.
    colldb = xc.CollimatorDatabase.from_dict({
        "families": {"tcsg7": {"gap": 6.5, "stage": "secondary", "material": "CFC", "length": 1.0}},
        "collimators": {
            "tcsg.on": {"family": "tcsg7", "angle": 0, "s_center": 5.0},
            "tcsg.off": {"family": "tcsg7", "angle": 0, "s_center": 15.0, "active": False},
        }}, nemitt_x=3.5e-6, nemitt_y=3.5e-6)
    line = xt.Line(elements={"d": xt.Drift(length=20.0)}, particle_ref=xt.Particles(p0c=P0C))
    colldb.install_everest_collimators(line, need_apertures=False)
    assert int(line["tcsg.off"].active) == 0 and int(line["tcsg.on"].active) == 1
    restored = json_reload(line)
    route("database_install/tcsg.off/line_json/xt.load", restored["tcsg.off"])
    control("database_install/tcsg.on/line_json/xt.load", restored["tcsg.on"], 1)


def track(element, seeded):
    line = line_of(element)
    line.build_tracker(_context=CTX)
    zeros = np.zeros_like(X0)
    p = xt.Particles(_context=CTX, p0c=P0C, x=X0, px=zeros, y=zeros, py=zeros,
                     zeta=zeros, delta=zeros)
    if seeded:
        p._init_random_number_generator(seeds=SEEDS)
    line.track(p)
    order = np.argsort(p.particle_id)
    return {k: np.asarray(getattr(p, k))[order] for k in ("state", "x", "px", "y", "py", "zeta")}


def tracking(name, make, seeded):
    reloaded = json_reload(line_of(make(False)))["coll"]
    results = {}
    for label, element in (("saved_inactive", make(False)), ("reloaded", reloaded),
                           ("active_control", make(True))):
        out = results[label] = track(element, seeded)
        survivors = int(np.sum(out["state"] > 0))
        moved = max(float(np.max(np.abs(out[k] - v))) for k, v in
                    (("x", X0), ("px", 0), ("y", 0), ("py", 0), ("zeta", 0)))
        print(f"TRACK {name} {label}: active={int(element.active)} survivors={survivors}/{len(X0)} "
              f"states={out['state'].tolist()} max|coordinate change|={moved:.4e} "
              f"expected={len(X0)}/{len(X0)} survive unchanged "
              "derivation=inactive kernel branch is a drift of the element length; px=py=delta=0")
    original, reloaded_out, active = (results[k] for k in ("saved_inactive", "reloaded", "active_control"))
    assert np.all(original["state"] == 1) and np.array_equal(original["x"], X0)

    def same(a, b):
        return all(np.array_equal(a[k], b[k]) for k in a)

    print(f"COMPARE {name}: reloaded_equals_saved_inactive={same(reloaded_out, original)} expected=True "
          f"reloaded_equals_active_control={same(reloaded_out, active)}")
    return len(X0) - int(np.sum(reloaded_out["state"] > 0))


def main():
    identity(random_seed=SEEDS.tolist())
    for name, make in FIXTURES.items():
        reload_routes(name, make)
    database_route()
    lost = sum(tracking(name, FIXTURES[name], seeded) for name, seeded in
               (("BlackAbsorber", False), ("BlackCrystal", False), ("EverestCollimator", True)))
    kernels()
    print(f"COUNTS observed_reloads_restoring_active={len(lost_flags)} expected=0 "
          f"protons_lost_in_reloaded_inactive_elements={lost} expected=0")
    print("DEFECT REPRODUCED" if lost_flags and lost else "NOT REPRODUCED")


if __name__ == "__main__":
    main()
