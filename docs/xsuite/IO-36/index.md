---
title: "IO-36: Saved inactive collimators reload as active"
hide:
  - toc
---

# IO-36 — Saved inactive collimators reload as active

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-03 on xcoll commit [`e1b41d3`](https://github.com/xsuite/xcoll/commit/e1b41d333142), committed 2026-11-18 |
| Source | [`BaseBlock._xofields`, base.py:60–67](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L60-L67)<br>[`BaseBlock.__init__`, base.py:99–105](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L99-L105)<br>[`BaseCrystal.__init__`, base.py:1306–1308](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L1306-L1308)<br>[`BaseBlock.to_dict`, base.py:136–145](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/base.py#L136-L145)<br>[`HybridClass.to_dict`, hybrid_class.py:293–333](https://github.com/xsuite/xobjects/blob/fa6d954aa2ad9ae7034cb1b53c667d3929c0ffe3/xobjects/hybrid_class.py#L293-L333)<br>[`edge_entry_active`, magnet.py:179](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/magnet.py#L179)<br>[`_serialize_element` and `_deserialize_element`, line.py:8059–8075](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/line.py#L8059-L8075)<br>[`BlackAbsorber_track_local_particle`, black_absorber.h:92–108](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/beam_elements/elements_src/black_absorber.h#L92-L108)<br>[`_initialise_None`, colldb.py:20–23](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/colldb.py#L20-L23)<br>[`_create_collimator`, colldb.py:462–470](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/xcoll/colldb.py#L462-L470)<br>[database format, lhc_run3.yaml:8–12](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/examples/colldbs/lhc_run3.yaml#L8-L12)<br>[three beam-1 TCSGs, lhc_run3.yaml:100–108](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/examples/colldbs/lhc_run3.yaml#L100-L108)<br>[three beam-2 TCSGs and a TCSPM prototype, lhc_run3.yaml:140–149](https://github.com/xsuite/xcoll/blob/e1b41d333142b4dcd34910d69cda6804fccda592/examples/colldbs/lhc_run3.yaml#L140-L149)<br>[save/load documentation, environment.rst:1055–1084](https://github.com/xsuite/xsuite/blob/54569d7408238c560265728a45b2ce87ee900223/docs/environment.rst#L1055-L1084) |

Saving an Xcoll collimator, crystal or `EverestBlock` that was built or installed with `active=False` drops the flag, and reloading its dictionary, or a saved Line or Environment through `xt.load`, returns an active element. Its jaws then absorb or scatter particles that the saved element let through. Reloading must restore the saved state, an exact drift of the element's length; inserting only `active: 0` into the saved payload does so. In a 0.6000 m BlackAbsorber with jaws at ±2.000 mm, all seven test protons between −3.000 and +3.000 mm pass the saved element, and the four at |x| ≥ 2.500 mm are lost in the reloaded one. In-memory copies stay inactive.

Run `python IO-36.py` with [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: IO-36.py"

    [Download IO-36.py](IO-36.py)

    ```python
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

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">inactive tilted BlackAbsorber dictionary</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xcoll 0.13.1 (`cbf03dc74ca7`), source, CPU, double, serial, no tracking kernel |
| Confirmed<br><small class="bb-scope">untilted element, line, environment and database reloads of seven classes and Geant4Collimator; tracking consequence</small> | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | xcoll main (`e1b41d333142`), source, CPU, double, serial, prebuilt kernels |

