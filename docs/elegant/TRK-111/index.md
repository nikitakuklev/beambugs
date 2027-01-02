---
title: "TRK-111: BOFFAXE ignores the BX and BY dipole field parameters"
hide:
  - toc
---

# TRK-111 — BOFFAXE ignores the BX and BY dipole field parameters

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">experimental</span> [?](../../methodology.md#tags) |
| Source | [parameter table, src/track_data.c:3878–3879](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3878-L3879)<br>[`BOFFAXE` struct, src/track.h:3640](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track.h#L3640)<br>[`computeMagneticFieldFromOffAxisExpansion`, src/magneticFieldOffAxisExpansion.c:463–555](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/magneticFieldOffAxisExpansion.c#L463-L555)<br>[strength scaling, src/magneticFieldOffAxisExpansion.c:553–555](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/magneticFieldOffAxisExpansion.c#L553-L555)<br>[`outputBOFFAXEDataOnGrid`, src/magneticFieldOffAxisExpansion.c:557–610](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/magneticFieldOffAxisExpansion.c#L557-L610)<br>[`BOFFAXE` manual, doc/boffaxe.tex:1–3](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/boffaxe.tex#L1-L3) |

The experimental `BOFFAXE` element accepts dipole parameters `BX` and `BY`, documented as adding `BX*STRENGTH` and `BY*STRENGTH` to the horizontal and vertical fields, yet neither parameter is read by the field evaluator. Both particle tracking and `FIELD_OUTPUT_FILE` receive zero contribution from `BX` and `BY`. For a 0.1000 m `BOFFAXE` at reference momentum p₀ = 10000 mₑc (rigidity Bρ = 17.05 T·m), a uniform 0.2500 T field in `BY` or `BX` deflects an on-axis electron by ±1.467 mrad and displaces it by ±73.33 µm, while tracking on a zero-gradient table yields zero deflection and zero written field. On a 50.00 T/m table with `STRENGTH=1.5`, setting `BX=BY=0.25` T leaves exit slopes identical to `BX=BY=0` against expected ±2.200 mrad shifts.

Run `python TRK-111.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-111.py"

    [Download TRK-111.py](TRK-111.py)

    ```python
    """TRK-111: BOFFAXE ignores the BX and BY dipole field parameters

    The experimental `BOFFAXE` element accepts dipole parameters `BX` and `BY`, documented as adding
    `BX*STRENGTH` and `BY*STRENGTH` to the horizontal and vertical fields, yet neither parameter is
    read by the field evaluator. Both particle tracking and `FIELD_OUTPUT_FILE` receive zero
    contribution from `BX` and `BY`. For a 0.1000 m `BOFFAXE` at reference momentum p₀ = 10000 mₑc
    (rigidity Bρ = 17.05 T·m), a uniform 0.2500 T field in `BY` or `BX` deflects an on-axis electron by
    ±1.467 mrad and displaces it by ±73.33 µm, while tracking on a zero-gradient table yields zero
    deflection and zero written field. On a 50.00 T/m table with `STRENGTH=1.5`, setting
    `BX=BY=0.25` T leaves exit slopes identical to `BX=BY=0` against expected ±2.200 mrad shifts.

    The script tracks 5.110 GeV electrons (`p₀ = 10000 mₑc`) through a 0.10 m `BOFFAXE` element with
    a constant-gradient input table (`ORDER = 1`), testing `BY = 0.25 T` and `BX = 0.25 T` on a
    zero-gradient table and on a nonzero-gradient table with `STRENGTH = 1.5`, plus `FIELD_OUTPUT_FILE`
    in serial mode. It compares the deflections against the uniform-field Lorentz trajectory and checks
    the nonzero-gradient `BX = BY = 0` control against the analytic quadrupole map.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 10000.0  # reference momentum (m_e c), 5.110 GeV electrons
    LENGTH = 0.10  # m
    NZ = 101  # 1 mm grid spacing
    B_DIP = 0.25  # T
    GRAD_CTRL = 50.0  # T/m
    STRENGTH_CTRL = 1.5
    X_CTRL, Y_CTRL = 2.0e-3, -1.0e-3
    COPIES = 6

    # CODATA 2022 electron rest energy (eV) and speed of light (m/s).
    ME_EV = 0.51099895069e6
    C_LIGHT = 299792458.0
    BRHO = P0 * ME_EV / C_LIGHT  # magnetic rigidity (T*m)

    # Exact uniform-field deflection for an initially on-axis electron:
    # BOFFAXE preFactorDz = -dz * e / (p0*m*c) gives dx'/dz = +(e/p) * By, dy'/dz = -(e/p) * Bx.
    RHO_DIP = BRHO / B_DIP
    THETA_DIP = math.asin(LENGTH / RHO_DIP)
    EXP_XP_BY = math.tan(THETA_DIP)
    EXP_X_BY = RHO_DIP * (1.0 - math.cos(THETA_DIP))
    EXP_YP_BX = -EXP_XP_BY
    EXP_Y_BX = -EXP_X_BY

    # Analytic quadrupole control (G_eff = GRAD_CTRL * STRENGTH_CTRL; By = G*x defocuses x, focuses y).
    K1_CTRL = GRAD_CTRL * STRENGTH_CTRL / BRHO
    ROOT_K1 = math.sqrt(K1_CTRL)
    CTRL_X = X_CTRL * math.cosh(ROOT_K1 * LENGTH)
    CTRL_XP = X_CTRL * ROOT_K1 * math.sinh(ROOT_K1 * LENGTH)
    CTRL_Y = Y_CTRL * math.cos(ROOT_K1 * LENGTH)
    CTRL_YP = -Y_CTRL * ROOT_K1 * math.sin(ROOT_K1 * LENGTH)


    def grad_table(grad: float) -> str:
        zs = np.linspace(0.0, LENGTH, NZ)
        rows = [f"{z:.8f} {grad:.6f}" for z in zs]
        return (
            "SDDS1\n"
            '&column name=z, units="m", type=double &end\n'
            '&column name=Gradient, units="T/m", type=double &end\n'
            "&data mode=ascii &end\n"
            f"{len(rows)}\n" + "\n".join(rows) + "\n"
        )


    def track_boffaxe(
        extra_params: str,
        grad: float,
        beam: dict[str, np.ndarray],
        mode: str,
        *,
        field_out: bool = False,
    ) -> dict:
        fout = ',FIELD_OUTPUT_FILE="field.sdds",NX_OUTPUT=3,NY_OUTPUT=3,X_HALF_SPAN_OUTPUT=0.01,Y_HALF_SPAN_OUTPUT=0.01' if field_out else ""
        lattice = (
            f'E: BOFFAXE,L={LENGTH!r},FILENAME="boa.sdds",FIELD_COLUMN="Gradient",ORDER=1'
            f"{extra_params}{fout}\n"
            "BL: LINE=(E)\n"
        )
        commands = (
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            "output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        outputs = ("out.sdds", "field.sdds") if field_out else ("out.sdds",)
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "boa.sdds": grad_table(grad)},
            mode,
            beams={"beam.sdds": beam},
            outputs=outputs,
        )
        out = particles(res["out.sdds"])
        if len(out["p"]) != COPIES:
            sys.exit(f"{mode} BOFFAXE {extra_params}: lost particles")
        res["particles"] = out
        return res


    ON_AXIS = {"p": np.full(COPIES, P0)}
    OFF_AXIS = {
        "x": np.full(COPIES, X_CTRL),
        "y": np.full(COPIES, Y_CTRL),
        "p": np.full(COPIES, P0),
    }

    print(
        f"analytic (p0={P0:g} m_e c, B*rho={BRHO:.5f} T*m, L={LENGTH} m, B={B_DIP} T): "
        f"BY -> (x={EXP_X_BY:.6e}, x'={EXP_XP_BY:.6e}); "
        f"BX -> (y={EXP_Y_BX:.6e}, y'={EXP_YP_BX:.6e})"
    )

    defect = False
    for mode in modes():
        # Control: nonzero gradient with STRENGTH=1.5 matches the analytic quadrupole map.
        ctrl = track_boffaxe(f",STRENGTH={STRENGTH_CTRL}", GRAD_CTRL, OFF_AXIS, mode)["particles"]
        print(
            f"{mode} control G={GRAD_CTRL} T/m, STRENGTH={STRENGTH_CTRL}: "
            f"observed=[x={ctrl['x'][0]:.6e}, xp={ctrl['xp'][0]:.6e}, y={ctrl['y'][0]:.6e}, yp={ctrl['yp'][0]:.6e}] "
            f"expected=[{CTRL_X:.6e}, {CTRL_XP:.6e}, {CTRL_Y:.6e}, {CTRL_YP:.6e}]"
        )
        if not (
            np.allclose(ctrl["x"], CTRL_X, rtol=1e-3, atol=1e-9)
            and np.allclose(ctrl["xp"], CTRL_XP, rtol=1e-3, atol=1e-9)
            and np.allclose(ctrl["y"], CTRL_Y, rtol=1e-3, atol=1e-9)
            and np.allclose(ctrl["yp"], CTRL_YP, rtol=1e-3, atol=1e-9)
        ):
            sys.exit(f"{mode} BOFFAXE quadrupole control failed.")

        # Defect 1: zero-gradient table with BY=0.25 T produces zero deflection.
        out_by = track_boffaxe(f",BY={B_DIP}", 0.0, ON_AXIS, mode)["particles"]
        print(
            f"{mode} zero-grad BY={B_DIP} T: "
            f"observed=[x={out_by['x'][0]:.6e}, xp={out_by['xp'][0]:.6e}] "
            f"expected=[{EXP_X_BY:.6e}, {EXP_XP_BY:.6e}]"
        )
        if not (
            np.allclose(out_by["x"], EXP_X_BY, rtol=1e-3, atol=1e-9)
            and np.allclose(out_by["xp"], EXP_XP_BY, rtol=1e-3, atol=1e-9)
        ):
            if not (np.all(out_by["x"] == 0.0) and np.all(out_by["xp"] == 0.0)):
                sys.exit(f"{mode} BOFFAXE BY gave unexpected nonzero deflection.")
            defect = True

        # Defect 2: zero-gradient table with BX=0.25 T produces zero deflection.
        out_bx = track_boffaxe(f",BX={B_DIP}", 0.0, ON_AXIS, mode)["particles"]
        print(
            f"{mode} zero-grad BX={B_DIP} T: "
            f"observed=[y={out_bx['y'][0]:.6e}, yp={out_bx['yp'][0]:.6e}] "
            f"expected=[{EXP_Y_BX:.6e}, {EXP_YP_BX:.6e}]"
        )
        if not (
            np.allclose(out_bx["y"], EXP_Y_BX, rtol=1e-3, atol=1e-9)
            and np.allclose(out_bx["yp"], EXP_YP_BX, rtol=1e-3, atol=1e-9)
        ):
            if not (np.all(out_bx["y"] == 0.0) and np.all(out_bx["yp"] == 0.0)):
                sys.exit(f"{mode} BOFFAXE BX gave unexpected nonzero deflection.")
            defect = True

        # Defect 3: nonzero gradient + STRENGTH=1.5 with BX=BY=0.25 T is bit-identical to BX=BY=0.
        out_both = track_boffaxe(
            f",STRENGTH={STRENGTH_CTRL},BX={B_DIP},BY={B_DIP}", GRAD_CTRL, OFF_AXIS, mode
        )["particles"]
        diff_xp = float(out_both["xp"][0] - ctrl["xp"][0])
        diff_yp = float(out_both["yp"][0] - ctrl["yp"][0])
        exp_dslope = B_DIP * STRENGTH_CTRL * LENGTH / BRHO
        print(
            f"{mode} G={GRAD_CTRL}, STRENGTH={STRENGTH_CTRL}, BX=BY={B_DIP} T delta vs BX=BY=0: "
            f"observed=[dxp={diff_xp:.6e}, dyp={diff_yp:.6e}] "
            f"expected=[~+{exp_dslope:.6e}, ~-{exp_dslope:.6e}]"
        )
        if abs(diff_xp) < 0.5 * exp_dslope or abs(diff_yp) < 0.5 * exp_dslope:
            if not (np.array_equal(out_both["xp"], ctrl["xp"]) and np.array_equal(out_both["yp"], ctrl["yp"])):
                sys.exit(f"{mode} BOFFAXE combined BX/BY gave unexplained partial shift.")
            defect = True

        # Defect 4 (serial only; FIELD_OUTPUT_FILE is disabled in MPI): field output writes Bx=By=0.
        if mode == "serial":
            res_f = track_boffaxe(f",BX={B_DIP},BY={B_DIP}", 0.0, ON_AXIS, mode, field_out=True)
            fsdds = res_f["field.sdds"]
            max_bx = float(np.max(np.abs(np.asarray(fsdds[0, "Bx"], float))))
            max_by = float(np.max(np.abs(np.asarray(fsdds[0, "By"], float))))
            print(
                f"serial FIELD_OUTPUT_FILE zero-grad BX=BY={B_DIP} T: "
                f"observed=[max|Bx|={max_bx:.6e}, max|By|={max_by:.6e}] "
                f"expected=[{B_DIP:.6e}, {B_DIP:.6e}]"
            )
            if abs(max_bx - B_DIP) > 1e-6 or abs(max_by - B_DIP) > 1e-6:
                if max_bx != 0.0 or max_by != 0.0:
                    sys.exit(f"FIELD_OUTPUT_FILE gave unexpected nonzero fields ({max_bx}, {max_by}).")
                defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

