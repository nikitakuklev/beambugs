---
title: "COL-60: insert_sceffects given again before a second run_setup inserts no SCMULT unless clear=1 is set"
hide:
  - toc
---

# COL-60 — insert_sceffects given again before a second run_setup inserts no SCMULT unless clear=1 is set

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/elegant.c:1190](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L1190)<br>[src/get_beamline.c:2407–2410](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2407-L2410)<br>[src/elegant.c:2394–2399](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L2394-L2399)<br>[src/insertSCeffects.cc:135–171](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/insertSCeffects.cc#L135-L171)<br>[src/get_beamline.c:2387–2405](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2387-L2405)<br>[src/get_beamline.c:2412–2426](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2412-L2426)<br>[src/get_beamline.c:458–471](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L458-L471)<br>[2428–2466](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2428-L2466)<br>[doc/elegant.tex:189–190](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L189-L190) |

Repeating `insert_sceffects` before a second `run_setup` without `clear = 1` appends the new specification while leaving an internal finished flag set from the first `run_setup`. Because the beamline builder treats that flag as inactive, the second run silently inserts no `SCMULT` elements and applies zero space-charge kick, printing only the multiple-command warning. The manual states that a second `run_setup` runs without space charge unless `insert_sceffects` is given again. For a 0.8000 nC electron bunch at momentum βγ = 10.00 (β speed over c, γ Lorentz factor) in a 1.000 m matched ring, the central horizontal gradient drops from the analytic 0.1295 m⁻¹ to 0 without `clear = 1`, and returns to 0.1295 m⁻¹ with `clear = 1`.

Run `python COL-60.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-60.py"

    [Download COL-60.py](COL-60.py)

    ```python
    """COL-60: insert_sceffects given again before a second run_setup inserts no SCMULT unless clear=1 is set

    Repeating `insert_sceffects` before a second `run_setup` without `clear = 1` appends the new specification while leaving an internal finished flag set from the first `run_setup`. Because the beamline builder treats that flag as inactive, the second run silently inserts no `SCMULT` elements and applies zero space-charge kick, printing only the multiple-command warning. The manual states that a second `run_setup` runs without space charge unless `insert_sceffects` is given again. For a 0.8000 nC electron bunch at momentum βγ = 10.00 (β speed over c, γ Lorentz factor) in a 1.000 m matched ring, the central horizontal gradient drops from the analytic 0.1295 m⁻¹ to 0 without `clear = 1`, and returns to 0.1295 m⁻¹ with `clear = 1`.

    The script runs a 243-particle matched electron bunch through a 1 m quarter-turn ring in four command sequences: a single run_setup with insert_sceffects, two run_setup blocks with insert_sceffects before the first only, two run_setup blocks with insert_sceffects repeated before the second without clear = 1 (with skip = 1 and with default skip = 0), and the same repeated command with clear = 1. Each run checks the SCMULT count from twiss_output and compares every particle's slope change against the analytic linear space-charge kick.
    """

    from __future__ import annotations

    import itertools
    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h
    C = 299792458.0
    QE = 1.60217733e-19
    RE = 2.81794092e-15

    P0 = 10.0  # beta * gamma
    GAMMA = math.hypot(1.0, P0)
    BETA_C = C * P0 / GAMMA
    CHARGE = 0.8e-9  # C
    LENGTH = 1.0  # m
    SX, SY, SZ = 1.5e-3, 0.8e-3, 0.025  # m
    RTOL = 1e-10
    ATOL = 1e-15

    # 1 m symplectic quarter turn matched at beta = 1 m in both planes.
    LATTICE = (
        f"Q: CHARGE,TOTAL={CHARGE!r}\n"
        f"R: EMATRIX,L={LENGTH!r},ORDER=1,R12=1,R21=-1,R34=1,R43=-1,R55=1,R66=1\n"
        "RING: LINE=(Q,R)\n"
    )

    # 3^5 = 243 particles with exact unit variances, zero means, and zero covariances.
    _UNIT = np.array(list(itertools.product([-math.sqrt(1.5), 0.0, math.sqrt(1.5)], repeat=5)))
    N = len(_UNIT)
    BEAM = {
        "x": SX * _UNIT[:, 0],
        "xp": SX * _UNIT[:, 1],
        "y": SY * _UNIT[:, 2],
        "yp": SY * _UNIT[:, 3],
        "t": SZ * _UNIT[:, 4] / BETA_C,
        "p": np.full(N, P0),
        "particleID": np.arange(1, N + 1, dtype=np.int32),
    }
    # Coordinates after R without space charge: (x, xp, y, yp) -> (xp, -x, yp, -y).
    X_AFTER = BEAM["xp"]
    XP_NO_SC = -BEAM["x"]
    Y_AFTER = BEAM["yp"]
    YP_NO_SC = -BEAM["y"]


    def expected_kicks() -> tuple[np.ndarray, np.ndarray]:
        """Analytic linear space-charge slope kicks K * L * lambda(z) * x_i / [sigma_i*(sigma_x+sigma_y)]."""
        k = 2.0 * (CHARGE / QE) * RE / (P0 * P0 * GAMMA)
        z = SZ * _UNIT[:, 4]
        density = np.exp(-0.5 * (z / SZ) ** 2) / (math.sqrt(2.0 * math.pi) * SZ)
        dxp = k * LENGTH * density * X_AFTER / (SX * (SX + SY))
        dyp = k * LENGTH * density * Y_AFTER / (SY * (SX + SY))
        return dxp, dyp


    def run_block(tag: str) -> str:
        return (
            f"&run_setup lattice=lattice.lte,use_beamline=RING,p_central={P0!r},default_order=1,"
            f"output=out_{tag}.sdds,load_balancing_on=0 &end\n"
            f'&twiss_output matched=1,filename="twiss_{tag}.sdds" &end\n'
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )


    def sc_cmd(*, skip: int = 1, clear: int = 0) -> str:
        return (
            f'&insert_sceffects name="R",skip={skip},clear={clear},horizontal=1,vertical=1 &end\n'
        )


    def run_sequence(mode: str, commands: str, tags: tuple[str, ...]) -> tuple[dict[str, tuple[int, np.ndarray, np.ndarray]], str]:
        outputs = tuple(f"{kind}_{tag}.sdds" for tag in tags for kind in ("out", "twiss"))
        res = run(
            {"lattice.lte": LATTICE, "run.ele": "&global_settings echo_namelists=0 &end\n" + commands},
            mode,
            {"beam.sdds": BEAM},
            outputs=outputs,
        )
        parsed: dict[str, tuple[int, np.ndarray, np.ndarray]] = {}
        for tag in tags:
            twiss = res[f"twiss_{tag}.sdds"]
            n_sc = sum(str(t) == "SCMULT" for t in twiss[0, "ElementType"])
            out = particles(res[f"out_{tag}.sdds"])
            if len(out["xp"]) != N:
                sys.exit(f"{mode} {tag}: particles lost")
            parsed[tag] = (n_sc, out["xp"] - XP_NO_SC, out["yp"] - YP_NO_SC)
        return parsed, res["log"]


    EX_DXP, EX_DYP = expected_kicks()
    Z0_MASK = (_UNIT[:, 4] == 0.0) & (X_AFTER != 0.0)
    EX_GX_Z0 = float(np.mean(EX_DXP[Z0_MASK] / X_AFTER[Z0_MASK]))

    defect = False
    for mode in modes():
        # 1. Control: single run_setup with insert_sceffects
        r1, _ = run_sequence(mode, sc_cmd(skip=1) + run_block("1"), ("1",))
        n1, dx1, dy1 = r1["1"]
        gx1 = float(np.mean(dx1[Z0_MASK] / X_AFTER[Z0_MASK]))
        print(
            f"{mode} single run_setup (control): SCMULT={n1}, z=0 gx={gx1:.6e} 1/m "
            f"(analytic {EX_GX_Z0:.6e} 1/m)"
        )
        if n1 != 1 or not (
            np.allclose(dx1, EX_DXP, rtol=RTOL, atol=ATOL)
            and np.allclose(dy1, EX_DYP, rtol=RTOL, atol=ATOL)
        ):
            sys.exit(f"{mode} single-run control disagrees with analytic space-charge kick")

        # 2. Control: second run_setup without repeating insert_sceffects (documented no space charge)
        r2, _ = run_sequence(mode, sc_cmd(skip=1) + run_block("1") + run_block("2"), ("1", "2"))
        n2, dx2, dy2 = r2["2"]
        print(
            f"{mode} second run_setup without insert_sceffects (control): SCMULT={n2}, "
            f"max |kick|={max(np.max(np.abs(dx2)), np.max(np.abs(dy2))):.3e} (expected 0 SCMULT, 0 kick)"
        )
        if n2 != 0 or np.max(np.abs(dx2)) > ATOL or np.max(np.abs(dy2)) > ATOL:
            sys.exit(f"{mode} second run without insert_sceffects did not disable space charge")

        # 3. Defect: insert_sceffects given again before second run_setup without clear=1 (skip=1 and skip=0)
        for skip in (1, 0):
            cmd = sc_cmd(skip=skip) + run_block("1") + sc_cmd(skip=skip) + run_block("2")
            r3, log3 = run_sequence(mode, cmd, ("1", "2"))
            n3_1, dx3_1, dy3_1 = r3["1"]
            n3_2, dx3_2, dy3_2 = r3["2"]
            gx3_2 = float(np.mean(dx3_2[Z0_MASK] / X_AFTER[Z0_MASK]))
            warned = "Multiple insert_sceffects commands given" in log3
            print(
                f"{mode} repeated insert_sceffects without clear=1 (skip={skip}): "
                f"run1 SCMULT={n3_1}, run2 SCMULT={n3_2}, run2 z=0 gx={gx3_2:.6e} 1/m "
                f"(expected SCMULT=1, gx={EX_GX_Z0:.6e} 1/m; warning={warned})"
            )
            if n3_1 != 1 or not (
                np.allclose(dx3_1, EX_DXP, rtol=RTOL, atol=ATOL)
                and np.allclose(dy3_1, EX_DYP, rtol=RTOL, atol=ATOL)
            ):
                sys.exit(f"{mode} skip={skip}: first run_setup control failed")
            matches_expected = (
                n3_2 == 1
                and np.allclose(dx3_2, EX_DXP, rtol=RTOL, atol=ATOL)
                and np.allclose(dy3_2, EX_DYP, rtol=RTOL, atol=ATOL)
            )
            if not matches_expected:
                if n3_2 != 0 or np.max(np.abs(dx3_2)) > ATOL or np.max(np.abs(dy3_2)) > ATOL:
                    sys.exit(f"{mode} skip={skip}: unexpected partial second-run state")
                defect = True

        # 4. Workaround control: repeated insert_sceffects with clear=1
        cmd_clr = sc_cmd(skip=1) + run_block("1") + sc_cmd(skip=1, clear=1) + run_block("2")
        r4, _ = run_sequence(mode, cmd_clr, ("1", "2"))
        n4_2, dx4_2, dy4_2 = r4["2"]
        gx4_2 = float(np.mean(dx4_2[Z0_MASK] / X_AFTER[Z0_MASK]))
        print(
            f"{mode} repeated insert_sceffects with clear=1 (control): "
            f"run2 SCMULT={n4_2}, run2 z=0 gx={gx4_2:.6e} 1/m (expected SCMULT=1, gx={EX_GX_Z0:.6e} 1/m)"
        )
        if n4_2 != 1 or not (
            np.allclose(dx4_2, EX_DXP, rtol=RTOL, atol=ATOL)
            and np.allclose(dy4_2, EX_DYP, rtol=RTOL, atol=ATOL)
        ):
            sys.exit(f"{mode} clear=1 control disagrees with analytic space-charge kick")

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

