---
title: "ELE-02: Yaw, pitch and bend rotation error transforms change the particle energy"
hide:
  - toc
---

# ELE-02 — Yaw, pitch and bend rotation error transforms change the particle energy

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Elements and apertures |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on PyORBIT commit [`1f7fce3`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/1f7fce37f08f), committed 2026-11-19 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`errorbase.cc#L141-L325`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/Errors/errorbase.cc#L141-L325)<br>[`errorbase.cc#L163-L169`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/Errors/errorbase.cc#L163-L169)<br>[`teapotbase.cc#L120-L140`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/28df66018aebe4e2b780b9747f4a2d7b8430a5c0/src/teapot/teapotbase.cc#L120-L140)<br>[`ErrorNode.py#L898-L931`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/py/orbit/errors/ErrorNode.py#L898-L931)<br>[`ErrorNodesAndControllersLib.py#L188-L257`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/py/orbit/py_linac/errors/ErrorNodesAndControllersLib.py#L188-L257)<br>[`errorbase.cc#L557-L773`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/Errors/errorbase.cc#L557-L773)<br>[`errorbase.cc#L621-L641`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/Errors/errorbase.cc#L621-L641)<br>[`errorbase.cc#L739-L759`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/src/orbit/Errors/errorbase.cc#L739-L759)<br>[`ErrorNode.py#L1106-L1169`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/1f7fce37f08f302f819af113fc92d25696620f6a/py/orbit/errors/ErrorNode.py#L1106-L1169) |

The yaw and pitch error transforms of the TEAPOT errors package (`XSRot`, `YSRot` for straight elements, also used by the linac rotation-error nodes, and `XS`, `YS` for bends) and its bend roll `XY` rotate 1 + δ, δ = dE/(p₀β₀), as the longitudinal momentum and write the rotated value back into dE. A frame rotation preserves the energy; the exit undoes the entrance change only if the element left the transverse momentum unchanged. At 1 mrad, a yawed 1 m quadrupole with k = 2 m⁻² changes the energy of a 1 GeV proton entering at x = 5 mm by 10.15 keV, and a 1.5 m, 0.5 rad sector bend that of an offset proton by +1.550 keV yawed and −1.285 keV rolled. Straight-element rolls and displacements conserve dE.

Run `python ELE-02.py`.

??? example "Reproducer: ELE-02.py"

    [Download ELE-02.py](ELE-02.py)

    ```python
    """ELE-02: Yaw, pitch and bend rotation error transforms change the particle energy

    The yaw and pitch error transforms of the TEAPOT errors package (`XSRot`, `YSRot` for straight elements, also used by the linac rotation-error nodes, and `XS`, `YS` for bends) and its bend roll `XY` rotate 1 + δ, δ = dE/(p₀β₀), as the longitudinal momentum and write the rotated value back into dE. A frame rotation preserves the energy; the exit undoes the entrance change only if the element left the transverse momentum unchanged. At 1 mrad, a yawed 1 m quadrupole with k = 2 m⁻² changes the energy of a 1 GeV proton entering at x = 5 mm by 10.15 keV, and a 1.5 m, 0.5 rad sector bend that of an offset proton by +1.550 keV yawed and −1.285 keV rolled. Straight-element rolls and displacements conserve dE.

    The script adds 1 mrad yaw and pitch errors with the public `AddErrorNode` (StraightError, subtypes XSRot and YSRot) to
    a TEAPOT quadrupole and a drift, calls the entrance transform alone on particles with several p_x, and adds 1 mrad yaw,
    pitch and roll errors (RotationError, subtypes XS, YS and XY) to a 1.5 m, 0.5 rad sector bend, reading dE after its
    entrance transform and after the bend. The expected energy change is zero, because a frame rotation keeps |p| and a
    static magnetic field does no work; for the yawed drift the expected output is the unrotated drift, since free flight
    does not depend on the frame. Controls: a particle on the yawed magnetic axis leaves on it, XYRot and TransDisp errors
    keep dE, and so does the bend without errors."""

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    from orbit.core.bunch import Bunch  # ty: ignore[unresolved-import]
    from orbit.core.error_base import StraightRotationXSI  # ty: ignore[unresolved-import]
    from orbit.errors import AddErrorNode
    from orbit.lattice import AccActionsContainer
    from orbit.teapot import BendTEAPOT, DriftTEAPOT, QuadTEAPOT, TEAPOT_Lattice

    MASS, EK = 0.93827208816, 1.0  # proton, GeV
    A, L = 1.0e-3, 1.0  # error angle (rad), element length (m)


    def bunch(parts):
        b = Bunch()
        b.mass(MASS)
        b.charge(1.0)
        b.getSyncParticle().kinEnergy(EK)
        for p in parts:
            b.addParticle(*p)
        return b


    def lattice(kind, error):
        e = DriftTEAPOT("d") if kind == "drift" else QuadTEAPOT("q")
        e.setLength(L)
        if kind == "quad":
            e.addParam("kq", 2.0)
            e.setnParts(10)
        lat = TEAPOT_Lattice(kind)
        lat.addNode(e)
        lat.initialize()
        if error is not None:
            AddErrorNode(
                lat, 0.4 * L, 0.6 * L, {"errtype": "StraightError", "sample": "Fixed", **error}
            )
        return lat


    def track(kind, error, part):
        b = bunch([part])
        lattice(kind, error).trackBunch(b)
        return b.x(0), b.xp(0), b.y(0), b.yp(0), b.z(0), b.dE(0)


    sync = bunch([]).getSyncParticle()
    P0B0 = sync.momentum() * sync.beta()  # dE = delta * p0 * beta0
    G2I = 1.0 / sync.gamma() ** 2
    reproduced = True

    # Yawed and pitched quadrupole: a static magnetic field cannot change the energy, so dE_out must be 0.
    # The source map leaves dE = -/+ a * dp * p0 beta0, with dp the change of p_x (p_y) inside the body.
    for sub, start in (
        ("XSRot", (5e-3, 0.0, 0.0, 0.0, 0.0, 0.0)),
        ("YSRot", (0.0, 0.0, 5e-3, 0.0, 0.0, 0.0)),
    ):
        out = track("quad", {"subtype": sub, "angle": A}, start)
        dp, sign = (out[1], -1.0) if sub == "XSRot" else (out[3], 1.0)
        print(
            f"[quad k = 2 m^-2, L = 1 m, {sub} 1 mrad, start {'x' if sub == 'XSRot' else 'y'} = 5 mm] dE observed "
            f"{out[5]:.6e} GeV, expected 0; source model {sign:+.0f}*a*dp*p0*beta0 = {sign * A * dp * P0B0:.6e} GeV"
        )
        reproduced &= abs(out[5]) > 1e-6

    # Entrance transform alone: an exact rotation keeps |p| and dE; the source changes delta by sin(a) px + cos(a) - 1.
    for px in (0.0, 2e-3, -4e-3):
        b = bunch([(0.0, px, 0.0, 0.0, 0.0, 0.0)])
        StraightRotationXSI(b, A, L)
        model = (math.sin(A) * px + math.cos(A) - 1.0) * P0B0
        print(
            f"[XSI entrance, px = {px:+.0e}] dE observed {b.dE(0):+.6e} GeV, expected 0; source model {model:+.6e} GeV"
        )
        reproduced &= abs(b.dE(0)) > 1e-7

    # Yawed drift: free flight is frame independent, so z must equal the unrotated drift. The source leaves the
    # body with delta_body = sin(a) px + cos(a) - 1 and the TEAPOT drift adds L*delta_body/gamma0^2 to z.
    part = (0.0, 2e-3, 0.0, 0.0, 0.0, 0.0)
    yaw, plain = track("drift", {"subtype": "XSRot", "angle": A}, part), track("drift", None, part)
    offset = L * (math.sin(A) * part[1] + math.cos(A) - 1.0) * G2I
    print(
        f"[drift L = 1 m, XSRot 1 mrad, px = 2 mrad] z observed {yaw[4]:.6e} m, expected {plain[4]:.6e} m (unrotated drift); "
        f"difference {yaw[4] - plain[4]:.6e} m, source model L*delta_body/gamma0^2 = {offset:.6e} m"
    )
    reproduced &= abs(yaw[4] - plain[4]) > 1e-7


    # Rotated sector bend (L = 1.5 m, theta = 0.5 rad, default hard-edge fringes): a static magnetic field and a rigid
    # rotation both keep |p|, so dE must stay at its input value inside the bend and after it. The source rotates
    # (px, py, 1 + delta) at the entrance and exit faces and keeps the third component as 1 + delta.
    def bend(error, part):
        b = bunch([part])
        e = BendTEAPOT("b", length=1.5, theta=0.5, nparts=21)
        lat = TEAPOT_Lattice("bend")
        lat.addNode(e)
        lat.initialize()
        if error is not None:
            AddErrorNode(
                lat,
                0.5,
                1.0,
                {
                    "errtype": "RotationError",
                    "elementtype": "sbend",
                    "sample": "Fixed",
                    "subtype": error,
                    "angle": A,
                },
            )
        inside = []
        actions = AccActionsContainer()
        entrance = e.getChildNodes(e.ENTRANCE)[0] if error is not None else None
        actions.addAction(
            lambda p: inside.append(p["bunch"].dE(0)) if p["node"] is entrance else None,
            AccActionsContainer.EXIT,
        )
        lat.trackBunch(b, actionContainer=actions)
        return (inside[0] if inside else 0.0), b.dE(0)


    ray = (5e-3, 2e-3, 3e-3, -1.5e-3, 0.0, 0.0)
    for sub, name in (("XS", "yaw"), ("YS", "pitch"), ("XY", "roll")):
        de_in, de_out = bend(sub, ray)
        print(
            f"[sector bend L = 1.5 m, theta = 0.5 rad, {sub} ({name}) 1 mrad, ray (5 mm, 2 mrad, 3 mm, -1.5 mrad)] dE after the entrance transform "
            f"{de_in * 1e9:+.3f} eV, after the bend {de_out * 1e9:+.3f} eV; expected 0 at both"
        )
        reproduced &= abs(de_in) > 1e-7
    reproduced &= bend("XS", ray)[1] > 1e-6 and bend("XY", ray)[1] < -1e-6
    de_plain = bend(None, (5e-3, 2e-3, 3e-3, -1.5e-3, 0.0, 1e-4))[1]
    print(
        f"[control, sector bend without error, input dE 100 keV] dE after the bend {de_plain:.6e} GeV, expected 1.000000e-04 GeV (input dE)"
    )
    reproduced &= abs(de_plain - 1e-4) < 1e-15

    # Control: the error range is centred at L/2, so a particle on the yawed axis x(s) = (s - L/2) tan(a) leaves on it.
    ax = track(
        "quad",
        {"subtype": "XSRot", "angle": A},
        (-L / 2 * math.tan(A), math.sin(A), 0.0, 0.0, 0.0, 0.0),
    )
    print(
        f"[control, quad on its yawed axis] x observed {ax[0]:.6e} m, px {ax[1]:.6e}; expected {L / 2 * math.tan(A):.6e} m, "
        f"{math.sin(A):.6e} (straight line along the axis, to O(a^3))"
    )
    reproduced &= abs(ax[0] - L / 2 * math.tan(A)) < 1e-9 and abs(ax[1] - math.sin(A)) < 1e-9

    # Controls: a roll and a transverse displacement keep the input dE exactly.
    for sub, extra in (("XYRot", {"angle": 0.3}), ("TransDisp", {"dx": 2e-3, "dy": -1e-3})):
        out = track("quad", {"subtype": sub, **extra}, (5e-3, 1e-4, -2e-3, 0.0, 0.0, 1e-4))
        print(
            f"[control, quad {sub}] dE observed {out[5]:.6e} GeV, expected 1.000000e-04 GeV (input dE)"
        )
        reproduced &= abs(out[5] - 1e-4) < 1e-15
    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | main (`28df66018aeb`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-sonnet-5-5`</span> | high | <span class="bb-nowrap">2026-11-07</span> | main (`28df66018aeb`), source, serial, CPU, double |
| Confirmed<br><small class="bb-scope">bend XS, YS and XY rotation transforms</small> | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | main (`1f7fce37f08f`), source, serial, CPU, double |

