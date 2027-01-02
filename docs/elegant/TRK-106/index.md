---
title: "TRK-106: Backtracking a yawed GKICKMAP or UKICKMAP pivots the device about the opposite end"
hide:
  - toc
---

# TRK-106 — Backtracking a yawed GKICKMAP or UKICKMAP pivots the device about the opposite end

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [length negation, src/get_beamline.c:2174–2175](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2174-L2175)<br>[kick-map backtracking, src/get_beamline.c:2244–2249](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2244-L2249)<br>[`trackKickMap`, src/kickmap.c:55–58](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kickmap.c#L55-L58)<br>[sampling, src/kickmap.c:80–81](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/kickmap.c#L80-L81)<br>[`trackUndulatorKickMap`, src/ukickmap.c:78–81](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ukickmap.c#L78-L81)<br>[sampling, src/ukickmap.c:157–158](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ukickmap.c#L157-L158)<br>[`GKICKMAP`, doc/gkickmap.tex:32–35](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/gkickmap.tex#L32-L35)<br>[`UKICKMAP`, doc/ukickmap.tex:57–60](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ukickmap.tex#L57-L60)<br>[parameter tables, src/track_data.c:3455](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3455)<br>[src/track_data.c:3474](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3474)<br>[`back_tracking`, doc/elegant.tex:7565–7569](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7565-L7569)<br>[`entity_description`, src/track_data.c:4279](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4279)<br>[src/track_data.c:4308](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4308) |

When backtracking (`back_tracking=1`) through a yawed `GKICKMAP` or `UKICKMAP` with `YAW_END` set to −1 (entrance) or +1 (exit), Elegant negates the length L while keeping `YAW_END` unchanged, shifting the fixed pivot to the opposite physical end. A forward pass followed by backtracking therefore fails to restore the initial coordinates. For L = 0.8000 m, eight slices, yaw angle ψ = 0.01000 rad and linear horizontal kick Δx′ = −(0.1200 m⁻¹)x, an initially on-axis electron returns at x = ∓381.0 µm and slope x′ = ±945.0 µrad for `YAW_END = ∓1`, matching an independent drift–kick model shifted by L tan ψ. Center-pivoted devices (`YAW_END = 0`) invert to machine precision.

Run `python TRK-106.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-106.py"

    [Download TRK-106.py](TRK-106.py)

    ```python
    """TRK-106: Backtracking a yawed GKICKMAP or UKICKMAP pivots the device about the opposite end

    When backtracking (`back_tracking=1`) through a yawed `GKICKMAP` or `UKICKMAP` with `YAW_END` set
    to −1 (entrance) or +1 (exit), Elegant negates the length L while keeping `YAW_END` unchanged,
    shifting the fixed pivot to the opposite physical end. A forward pass followed by backtracking
    therefore fails to restore the initial coordinates. For L = 0.8000 m, eight slices, yaw angle
    ψ = 0.01000 rad and linear horizontal kick Δx′ = −(0.1200 m⁻¹)x, an initially on-axis electron
    returns at x = ∓381.0 µm and slope x′ = ±945.0 µrad for `YAW_END = ∓1`, matching an independent
    drift–kick model shifted by L tan ψ. Center-pivoted devices (`YAW_END = 0`) invert to machine
    precision.

    The script tracks electrons forward and then natively backward (`back_tracking=1`) through a
    0.8 m yawed `GKICKMAP` and an equivalent `UKICKMAP` (`YAW = 0.01 rad`, `N_KICKS = 8`) with a
    linear horizontal kick map. It tests `YAW_END = -1` and `+1` against exact round-trip inversion
    and an independent drift–kick model with the opposite-end pivot, using `YAW_END = 0` and a
    manually negated backward `YAW_END` as controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h values used by Elegant for UKICKMAP rigidity conversion.
    C_LIGHT = 299792458.0
    Q_E = 1.60217733e-19
    M_E = 9.1093897e-31

    P0 = 2000.0  # reference momentum (m_e c), 1.022 GeV electrons
    LENGTH = 0.8  # m
    N_KICKS = 8
    GRADIENT = 0.12  # integrated kick dx' = -GRADIENT * x (m^-1)
    YAW = 0.010  # rad
    GRID = (-0.04, -0.02, 0.0, 0.02, 0.04)
    ATOL = 1e-15

    # Six particles: three copies of an on-axis ray and three of an off-axis sloped ray,
    # so both workers in 3-rank Pelegant receive both rays.
    X_INIT = np.array([0.0, 0.0, 0.0, 1.5e-3, 1.5e-3, 1.5e-3])
    XP_INIT = np.array([0.0, 0.0, 0.0, 2.0e-4, 2.0e-4, 2.0e-4])
    Y_INIT = np.array([0.0, 0.0, 0.0, -1.0e-3, -1.0e-3, -1.0e-3])
    YP_INIT = np.array([0.0, 0.0, 0.0, 1.0e-4, 1.0e-4, 1.0e-4])
    P_INIT = np.full(6, P0)


    def kick_map_sdds(undulator: bool) -> str:
        """Linear kick map dx' = -GRADIENT * x for GKICKMAP (dimensionless) or UKICKMAP ((T*m)^2)."""
        scale = (P0 * M_E * C_LIGHT / Q_E) ** 2 if undulator else 1.0
        units = '"(T*m)$a2$n"' if undulator else '""'
        rows = [
            f"{x!r} {y!r} {-GRADIENT * x * scale!r} 0"
            for y in GRID
            for x in GRID
        ]
        return (
            "SDDS1\n"
            '&column name=x, type=double, units="m" &end\n'
            '&column name=y, type=double, units="m" &end\n'
            f"&column name=xpFactor, type=double, units={units} &end\n"
            f"&column name=ypFactor, type=double, units={units} &end\n"
            "&data mode=ascii &end\n"
            f"{len(rows)}\n" + "\n".join(rows) + "\n"
        )


    def model_pass(
        x: np.ndarray,
        xp: np.ndarray,
        *,
        signed_length: float,
        kick_sign: float,
        yaw_end: int,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Independent drift-kick recurrence matching trackKickMap / trackUndulatorKickMap."""
        h = signed_length / N_KICKS
        tan_yaw = math.tan(YAW)
        yaw_offset = signed_length / 2.0 * (yaw_end + 1.0) * tan_yaw
        xc = x.copy()
        xpc = xp.copy()
        dist = 0.0
        for _ in range(N_KICKS):
            xc += xpc * (h / 2.0)
            x_sample = xc - (dist + h / 2.0) * tan_yaw + yaw_offset
            xpc += (-GRADIENT * x_sample) / (kick_sign * N_KICKS)
            xc += xpc * (h / 2.0)
            dist += h
        return xc, xpc


    def run_pass(
        mode: str,
        element: str,
        yaw_end: int,
        beam: dict[str, np.ndarray],
        *,
        back_tracking: int,
    ) -> dict[str, np.ndarray]:
        lattice = (
            f'K: {element}, L={LENGTH!r}, N_KICKS={N_KICKS}, YAW={YAW!r}, YAW_END={yaw_end}, '
            'INPUT_FILE="map.sdds"\n'
            "BL: LINE=(K)\n"
        )
        commands = (
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            f"back_tracking={back_tracking}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        files = {
            "lattice.lte": lattice,
            "run.ele": commands,
            "map.sdds": kick_map_sdds(element == "UKICKMAP"),
        }
        out = particles(run(files, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != len(beam["p"]):
            sys.exit(f"{mode} {element} lost particles (kept {len(out['p'])}/{len(beam['p'])})")
        return out


    initial = {"x": X_INIT, "xp": XP_INIT, "y": Y_INIT, "yp": YP_INIT, "p": P_INIT}
    defect = False

    for mode in modes():
        for element in ("GKICKMAP", "UKICKMAP"):
            # Control 1: YAW_END=0 (center pivot) inverts cleanly and matches the drift-kick model.
            fwd0 = run_pass(mode, element, 0, initial, back_tracking=0)
            mx0, mxp0 = model_pass(X_INIT, XP_INIT, signed_length=LENGTH, kick_sign=1.0, yaw_end=0)
            if not (
                np.allclose(fwd0["x"], mx0, rtol=0, atol=ATOL)
                and np.allclose(fwd0["xp"], mxp0, rtol=0, atol=ATOL)
            ):
                sys.exit(f"{mode} {element} forward YAW_END=0 disagrees with drift-kick model.")
            rt0 = run_pass(mode, element, 0, fwd0, back_tracking=1)
            dx0 = rt0["x"] - X_INIT
            dxp0 = rt0["xp"] - XP_INIT
            print(
                f"{mode} {element} control YAW_END=0: "
                f"roundtrip (dx, dx')=[{dx0[0]:.3e}, {dxp0[0]:.3e}] expected=[0, 0]"
            )
            if not (
                np.allclose(dx0, 0.0, rtol=0, atol=ATOL)
                and np.allclose(dxp0, 0.0, rtol=0, atol=ATOL)
            ):
                sys.exit(f"{mode} {element} YAW_END=0 round-trip control failed.")

            # Control 2: manually negating YAW_END on the backward pass restores exact inversion.
            fwd_p1 = run_pass(mode, element, 1, initial, back_tracking=0)
            rt_neg = run_pass(mode, element, -1, fwd_p1, back_tracking=1)
            dx_neg = rt_neg["x"] - X_INIT
            dxp_neg = rt_neg["xp"] - XP_INIT
            print(
                f"{mode} {element} control fwd YAW_END=+1 / bwd YAW_END=-1: "
                f"roundtrip (dx, dx')=[{dx_neg[0]:.3e}, {dxp_neg[0]:.3e}] expected=[0, 0]"
            )
            if not (
                np.allclose(dx_neg, 0.0, rtol=0, atol=ATOL)
                and np.allclose(dxp_neg, 0.0, rtol=0, atol=ATOL)
            ):
                sys.exit(f"{mode} {element} negated-YAW_END control failed.")

            # Defect cases: YAW_END = -1 and +1 forward then back_tracking=1 with unchanged YAW_END.
            for yaw_end in (-1, 1):
                fwd = fwd_p1 if yaw_end == 1 else run_pass(mode, element, yaw_end, initial, back_tracking=0)
                mfx, mfxp = model_pass(
                    X_INIT, XP_INIT, signed_length=LENGTH, kick_sign=1.0, yaw_end=yaw_end
                )
                if not (
                    np.allclose(fwd["x"], mfx, rtol=0, atol=ATOL)
                    and np.allclose(fwd["xp"], mfxp, rtol=0, atol=ATOL)
                ):
                    sys.exit(f"{mode} {element} forward YAW_END={yaw_end:+d} disagrees with model.")

                rt = run_pass(mode, element, yaw_end, fwd, back_tracking=1)
                dx = rt["x"] - X_INIT
                dxp = rt["xp"] - XP_INIT
                # Opposite-end pivot prediction: backward pass uses signed_length=-L with unchanged yaw_end.
                bx, bxp = model_pass(
                    mfx, mfxp, signed_length=-LENGTH, kick_sign=-1.0, yaw_end=yaw_end
                )
                pred_dx = bx - X_INIT
                pred_dxp = bxp - XP_INIT
                print(
                    f"{mode} {element} YAW_END={yaw_end:+d}: "
                    f"roundtrip (dx, dx')=[{dx[0]:.6e}, {dxp[0]:.6e}] expected=[0, 0] "
                    f"(opposite-end model=[{pred_dx[0]:.6e}, {pred_dxp[0]:.6e}])"
                )
                bad = not (
                    np.allclose(dx, 0.0, rtol=0, atol=ATOL)
                    and np.allclose(dxp, 0.0, rtol=0, atol=ATOL)
                )
                if bad:
                    if not (
                        np.allclose(dx, pred_dx, rtol=0, atol=ATOL)
                        and np.allclose(dxp, pred_dxp, rtol=0, atol=ATOL)
                    ):
                        sys.exit(
                            f"{mode} {element} YAW_END={yaw_end:+d} error does not match opposite-end pivot."
                        )
                    defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

