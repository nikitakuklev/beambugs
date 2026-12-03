---
title: "TRK-31: Standalone MagnetEdge without kn or ks leaves its face rotation uncompensated"
hide:
  - toc
---

# TRK-31 — Standalone MagnetEdge without kn or ks leaves its face rotation uncompensated

| | |
|---|---|
| Code | [Xsuite](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on xtrack release [v0.119.0](https://github.com/xsuite/xtrack/tree/v0.119.0) (`81c4ad1`) |
| Source | [`track_magnet_edge_particles`, track_magnet_edge.h:121–123](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet_edge.h#L121-L123)<br>[`MAGNET_WEDGE` and `MAGNET_QUAD_WEDGE`, track_magnet_edge.h:147–151](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet_edge.h#L147-L151)<br>[entrance and exit orderings, track_magnet_edge.h:153–174](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet_edge.h#L153-L174)<br>[`Wedge_single_particle`, track_wedge.h:20–29](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_wedge.h#L20-L29)<br>[`MagnetEdge_track_local_particle`, magnet_edge.h:12–61](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/magnet_edge.h#L12-L61)<br>[`MagnetEdge.__init__`, magnet_edge.py:105–108](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/magnet_edge.py#L105-L108)<br>[`_prepare_multipolar_params`, _common.py:577–596](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/_common.py#L577-L596)<br>[track_magnet.h:432](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet.h#L422-L432)<br>[track_magnet.h:575](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/elements_src/track_magnet.h#L567-L575)<br>[`MagnetEdge` docstring, magnet_edge.py:21–49](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/beam_elements/magnet_edge.py#L21-L49)<br>[`test_magnet_edge_zero_strengths_to_dict`, test_magnet.py:10–31](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/tests/test_magnet.py#L10-L31) |

A standalone `MagnetEdge` built without the distributed strength arrays `kn` and `ks`, for example with its strength given only in `knl` or with no strengths at all, stores `k_order` = −1. Its `full` and `dipole-only` models then rotate particles into the pole-face frame but skip the wedge that rotates them back, so the edge applies a bare frame rotation by the face angle e. Straight-line geometry requires a zero-length edge without field to be the identity, and a particle on axis with zero transverse momentum to keep pₓ = 0 at any field; at e = 0.1200 rad it leaves either face with pₓ = sin e = 0.1197. Supplying `kn=[0]` or using the `linear` model gives the correct map, and `Bend` and `Magnet` faces are unaffected.

Run `python TRK-31.py` with [_prebuilt.py](../helpers/_prebuilt.py) and [_common.py](../helpers/_common.py) in the same directory.

??? example "Reproducer: TRK-31.py"

    [Download TRK-31.py](TRK-31.py)

    ```python
    """TRK-31: Standalone MagnetEdge without kn or ks leaves its face rotation uncompensated

    A standalone `MagnetEdge` built without the distributed strength arrays `kn` and `ks`, for example with its strength given only in `knl` or with no strengths at all, stores `k_order` = −1. Its `full` and `dipole-only` models then rotate particles into the pole-face frame but skip the wedge that rotates them back, so the edge applies a bare frame rotation by the face angle e. Straight-line geometry requires a zero-length edge without field to be the identity, and a particle on axis with zero transverse momentum to keep pₓ = 0 at any field; at e = 0.1200 rad it leaves either face with pₓ = sin e = 0.1197. Supplying `kn=[0]` or using the `linear` model gives the correct map, and `Bend` and `Magnet` faces are unaffected.

    Setup: Run on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

    The script tracks a proton on axis with zero momenta and an off-axis proton through standalone MagnetEdge elements with a 0.1200 rad face, in the full and dipole-only models at both faces, with no strengths, with knl=[0] and with knl=[0.0015] and no kn. A field-free edge must return both protons unchanged and the on-axis proton must keep pₓ = 0 at any field; each residual is compared with an exact frame rotation by −e, computed here by intersecting the straight ray with the rotated plane. Controls supply kn=[0], ks=[0] or k_order=0, use the linear model, and compare Bend and Magnet faces at e with zero-angle faces.
    """

    import math

    from _prebuilt import CTX, identity, kernels, np, particles, xt

    FACE = 0.12  # rad
    LENGTH = 0.8  # m, converts the integrated strengths into fields
    KNL0 = 1.5e-3  # integrated dipole strength; knl/L = 1.875e-3 m^-1
    P0C = 1e9  # eV, the reference momentum of _prebuilt.particles()
    BETA0 = P0C / math.hypot(P0C, xt.PROTON_MASS_EV)
    KEYS = ("x", "px", "y", "py", "zeta", "delta")
    # Proton 0 is on axis with zero momenta; proton 1 is a generic off-axis ray.
    COORDS = dict(x=[0.0, 2.5e-3], px=[0.0, -1.7e-3], y=[0.0, -1.2e-3],
                  py=[0.0, 0.9e-3], zeta=[0.0, 4.0e-4], delta=[0.0, 1.3e-3])
    INITIAL = np.array([COORDS[k] for k in KEYS])
    TOL = 1e-15

    # Strength inputs that leave k_order = -1, and controls that set k_order >= 0.
    CASES = {
        "no_strengths": ({}, True),
        "knl=[0]": (dict(knl=[0.0], length=LENGTH), True),
        f"knl=[{KNL0}]": (dict(knl=[KNL0], length=LENGTH), False),
    }
    CONTROLS = {
        "kn=[0]": (dict(kn=[0.0]), True),
        "ks=[0]": (dict(ks=[0.0]), True),
        "k_order=0": (dict(k_order=0), True),
        f"kn=[0],knl=[{KNL0}]": (dict(kn=[0.0], knl=[KNL0], length=LENGTH), False),
        f"kn=[{KNL0 / LENGTH:g}]": (dict(kn=[KNL0 / LENGTH]), False),
    }


    def track(element):
        p = particles(**COORDS)
        element.track(p)
        assert np.all(p.state == 1)
        return np.array([np.asarray(getattr(p, k), dtype=float) for k in KEYS])


    def frame_rotation(state, phi):
        # Rotate the reference frame by phi about the y axis through the origin. The
        # ray r(t) = (x + px t, y + py t, pz t), pz = sqrt((1 + delta)^2 - px^2 - py^2),
        # meets the rotated plane r . (sin phi, 0, cos phi) = 0 at
        # t = -x sin phi / (px sin phi + pz cos phi). The new x is r . (cos phi, 0, -sin phi),
        # px the momentum projection on that axis, and zeta = s - beta0 c t loses
        # beta0 * path / beta for the path t (1 + delta) at the particle speed beta.
        x, px, y, py, zeta, delta = state
        pz = np.sqrt((1 + delta) ** 2 - px**2 - py**2)
        t = -x * math.sin(phi) / (px * math.sin(phi) + pz * math.cos(phi))
        beta = (1 + delta) * P0C / np.hypot((1 + delta) * P0C, xt.PROTON_MASS_EV)
        return np.array([
            (x + px * t) * math.cos(phi) - pz * t * math.sin(phi),
            px * math.cos(phi) - pz * math.sin(phi),
            y + py * t,
            py,
            zeta - BETA0 * t * (1 + delta) / beta,
            delta,
        ])


    def edge_case(role, model, is_exit, name, kwargs, field_free):
        edge = xt.MagnetEdge(_context=CTX, model=model, is_exit=is_exit, face_angle=FACE, **kwargs)
        out = track(edge)
        k_order = int(edge.k_order)  # ty: ignore[unresolved-attribute]
        label = f"{role} {model} {'exit' if is_exit else 'entry'} {name}: k_order={k_order:+d}"
        # At x = 0 the face rotation moves no position and the wedge rotates the momentum
        # back for any dipole field, since its field term is proportional to x.
        px = out[1, 0]
        print(f"{label} observed_on_axis_px={px:.12e} expected=0 "
              "derivation=face rotation and wedge cancel on axis")
        defect = abs(px) > TOL
        rotation = None
        if field_free:
            residual = float(np.max(np.abs(out - INITIAL)))
            rotation = float(np.max(np.abs(out - frame_rotation(INITIAL, -FACE))))
            print(f"{label} observed_max|out-in|={residual:.4e} expected=0 "
                  "derivation=zero-length field-free edge is the identity; "
                  f"max|out-exact_rotation(-e)|={rotation:.4e}")
            defect = defect or residual > TOL
        return k_order, px, defect, rotation


    def magnet_control(cls, model, knl):
        def build(angle):
            kwargs = dict(length=LENGTH, k0=0.0, knl=knl, edge_entry_angle=angle,
                          edge_exit_angle=angle, edge_entry_model=model, edge_exit_model=model)
            if cls is xt.Bend:
                kwargs["angle"] = 0.0
            return cls(_context=CTX, **kwargs)

        tilted, square = track(build(FACE)), track(build(0.0))
        diff = float(np.max(np.abs(tilted - square)))
        shift = abs(tilted[1, 0] - square[1, 0])
        print(f"CONTROL {cls.__name__} {model} knl={knl}: observed_on_axis_px(face e)={tilted[1, 0]:.12e} "
              f"px(face 0)={square[1, 0]:.12e} max|face e - face 0|={diff:.4e} "
              f"expected={'0' if knl == [0.0] else 'no sin(e) term'}")
        if knl == [0.0]:
            assert diff <= TOL
        assert shift <= 1e-6 * math.sin(FACE)


    def main():
        identity()
        sin_e = math.sin(FACE)
        print(f"PARAMETERS face_angle={FACE} rad sin(face_angle)={sin_e:.12e} length={LENGTH} m "
              f"p0c={P0C:.4g} eV protons={INITIAL.T.tolist()}")
        failing = []
        for model in ("full", "dipole-only"):
            for is_exit in (False, True):
                for name, (kwargs, field_free) in CASES.items():
                    k_order, px, defect, rotation = edge_case(
                        "CASE", model, is_exit, name, kwargs, field_free)
                    assert k_order == -1
                    matches = abs(px - sin_e) <= TOL and (rotation is None or rotation <= TOL)
                    if defect and matches:
                        failing.append((model, is_exit, name))
                for name, (kwargs, field_free) in CONTROLS.items():
                    k_order, _, defect, _ = edge_case(
                        "CONTROL", model, is_exit, name, kwargs, field_free)
                    assert k_order >= 0 and not defect
        for is_exit in (False, True):
            for name, (kwargs, field_free) in CASES.items():
                _, _, defect, _ = edge_case("CONTROL", "linear", is_exit, name, kwargs, field_free)
                assert not defect
        for cls in (xt.Bend, xt.Magnet):
            for model in ("full", "dipole-only"):
                for knl in ([0.0], [KNL0]):
                    magnet_control(cls, model, knl)
        kernels()
        expected = 2 * 2 * len(CASES)
        print(f"COUNTS observed_uncompensated_rotations={len(failing)}/{expected} expected=0/{expected}")
        print("DEFECT REPRODUCED" if len(failing) == expected else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396d`), source, CPU, double, serial, prebuilt kernels |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | xtrack 0.119.3 (`c311462c6cf2`), source, CPU, double, serial, prebuilt kernels |

