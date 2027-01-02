---
title: "DOC-17: LRWAKE manual says its sums include the self-wake while the code excludes each bunch's own record"
hide:
  - toc
---

# DOC-17 — LRWAKE manual says its sums include the self-wake while the code excludes each bunch's own record

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [doc/lrwake.tex:29–54](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lrwake.tex#L29-L54)<br>[src/lrwake.c:280–284](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lrwake.c#L280-L284)<br>[src/lrwake.c:292–327](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lrwake.c#L292-L327) |

The LRWAKE manual writes its longitudinal, dipole, and quadrupole wake sums from the probe bunch's own index (i = b) and states that they include the self-wake. Elegant instead stops the history loop strictly before each bunch's own current-turn record, never applying the zero-delay self-wake even when W(0) ≠ 0. For one 1.000 nC electron bunch at 2000 mₑc (centroid ⟨x⟩ = 1.000 mm, probe x = 2.000 mm) with constant Wz = 1.000×10¹³ V/C, Wx = 2.000×10¹⁴ V/C/m, and Qx = 4.000×10¹⁴ V/C/m, TURNS_TO_KEEP = 1 predicts 10.00 keV loss, 1.957×10⁻⁷ dipole kick, and 7.828×10⁻⁷ quadrupole kick per pass, while Elegant gives 0. With TURNS_TO_KEEP = 2, pass 0 gives 0 and later passes match the analytic prior-turn kicks.

Run `python DOC-17.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: DOC-17.py"

    [Download DOC-17.py](DOC-17.py)

    ```python
    """DOC-17: LRWAKE manual says its sums include the self-wake while the code excludes each bunch's own record

    The LRWAKE manual writes its longitudinal, dipole, and quadrupole wake sums from the probe bunch's own index (i = b) and states that they include the self-wake. Elegant instead stops the history loop strictly before each bunch's own current-turn record, never applying the zero-delay self-wake even when W(0) ≠ 0. For one 1.000 nC electron bunch at 2000 mₑc (centroid ⟨x⟩ = 1.000 mm, probe x = 2.000 mm) with constant Wz = 1.000×10¹³ V/C, Wx = 2.000×10¹⁴ V/C/m, and Qx = 4.000×10¹⁴ V/C/m, TURNS_TO_KEEP = 1 predicts 10.00 keV loss, 1.957×10⁻⁷ dipole kick, and 7.828×10⁻⁷ quadrupole kick per pass, while Elegant gives 0. With TURNS_TO_KEEP = 2, pass 0 gives 0 and later passes match the analytic prior-turn kicks.

    Setup: `ELEGANT_SOURCE` set to a clone of rtsoliday/elegant; the script reads `doc/lrwake.tex`
    from it.

    The script parses the summation lower limits and self-wake statement in `doc/lrwake.tex`, then
    tracks a single 1.0 nC electron bunch (6 particles, half on axis and half displaced to separate
    dipole and quadrupole kicks) for 3 passes through an identity ring containing an LRWAKE with
    constant nonzero longitudinal, dipole, and quadrupole wakes at t = 0. With TURNS_TO_KEEP = 1, the
    manual's self-wake sum predicts one wake kick on every pass while Elegant gives zero; with
    TURNS_TO_KEEP = 2 (control), pass 0 is zero and passes 1 and 2 match the analytic prior-turn kicks.
    """

    from __future__ import annotations

    import math
    import os
    import re
    import sys
    from pathlib import Path

    import numpy as np
    from _elegant import modes, particles, run, verdict

    ME_EV = 0.51099906e6  # SDDS constants.h: electron rest energy, eV
    P0 = 2000.0  # reference momentum, units of m_e c
    CHARGE = 1.0e-9  # C
    N = 6
    N_PASSES = 3
    # Constant nonzero wakes across t in [0, 100] ns (including t = 0)
    WZ = 1.0e13  # V/C
    WX = 2.0e14  # V/C/m (dipole)
    WY = 3.0e14  # V/C/m (dipole)
    QX = 4.0e14  # V/C/m (quadrupole)
    QY = 5.0e14  # V/C/m (quadrupole)
    # Three particles on axis (0, 0) and three at (+2 mm, -4 mm): centroid is (+1 mm, -2 mm).
    X_OFF = 2.0e-3  # m
    Y_OFF = -4.0e-3  # m
    X_MEAN = 0.5 * X_OFF
    Y_MEAN = 0.5 * Y_OFF
    RTOL = 1e-11
    ATOL_DE = 1e-6  # eV
    ATOL_SLOPE = 1e-16  # rad

    WAKE_SDDS = (
        "SDDS1\n"
        "&column name=t, units=s, type=double &end\n"
        "&column name=Wz, units=V/C, type=double &end\n"
        "&column name=Wx, units=V/C/m, type=double &end\n"
        "&column name=Wy, units=V/C/m, type=double &end\n"
        "&column name=Qx, units=V/C/m, type=double &end\n"
        "&column name=Qy, units=V/C/m, type=double &end\n"
        "&data mode=ascii, no_row_counts=1 &end\n"
        f"0.0 {WZ!r} {WX!r} {WY!r} {QX!r} {QY!r}\n"
        f"5e-8 {WZ!r} {WX!r} {WY!r} {QX!r} {QY!r}\n"
        f"1e-7 {WZ!r} {WX!r} {WY!r} {QX!r} {QY!r}\n"
    )

    BEAM = {
        "x": np.array([0.0, 0.0, 0.0, X_OFF, X_OFF, X_OFF]),
        "xp": np.zeros(N),
        "y": np.array([0.0, 0.0, 0.0, Y_OFF, Y_OFF, Y_OFF]),
        "yp": np.zeros(N),
        "t": np.zeros(N),
        "p": np.full(N, P0),
        "particleID": np.arange(1, N + 1, dtype=np.int32),
        "IDSlotsPerBunch": N,
    }


    def inspect_manual() -> tuple[int, bool]:
        """Read doc/lrwake.tex and return (count of i=b sums, prose states self-wake included)."""
        source = os.environ.get("ELEGANT_SOURCE")
        if not source:
            sys.exit("ELEGANT_SOURCE must name the Elegant source checkout.")
        tex_path = Path(source) / "doc" / "lrwake.tex"
        if not tex_path.is_file():
            sys.exit(f"missing manual file: {tex_path}")
        text = tex_path.read_text(errors="replace")
        n_ib = len(re.findall(r"\\sum\\limits_\{i=b\}\^\{N\*B\}", text))
        prose_inc = bool(re.search(r"above sums include the self-wake", text, re.IGNORECASE))
        return n_ib, prose_inc


    def energy_loss_ev(p: float) -> float:
        """Energy loss E(P0) - E(p) in eV without catastrophic cancellation."""
        return ME_EV * (P0 - p) * (P0 + p) / (math.hypot(P0, 1.0) + math.hypot(p, 1.0))


    def analytic_step(p_in: float, xp_in: float, yp_in: float, x_p: float, y_p: float, count: int) -> tuple[float, float, float]:
        """Exact state (p, xp, yp) after one LRWAKE pass summing `count` constant-wake records."""
        if count == 0:
            return p_in, xp_in, yp_in
        dgam = count * CHARGE * WZ / ME_EV
        g_in = math.hypot(1.0, p_in)
        g_out = g_in - dgam
        p_out = math.sqrt(g_out * g_out - 1.0)
        # Energy change conserves transverse canonical momentum (Px, Py), rescaling slopes by Pz/Pz1.
        pz_in = p_in / math.sqrt(1.0 + xp_in * xp_in + yp_in * yp_in)
        pz_after_e = math.sqrt(pz_in * pz_in + g_out * g_out - g_in * g_in)
        xp_mid = xp_in * (pz_in / pz_after_e)
        yp_mid = yp_in * (pz_in / pz_after_e)
        pz = p_out / math.sqrt(1.0 + xp_mid * xp_mid + yp_mid * yp_mid)
        dxp = count * CHARGE * (X_MEAN * WX + x_p * QX) / ME_EV / pz
        dyp = count * CHARGE * (Y_MEAN * WY + y_p * QY) / ME_EV / pz
        return p_out, xp_mid + dxp, yp_mid + dyp


    def track_lrwake(mode: str, turns_to_keep: int) -> list[dict[str, np.ndarray]]:
        """Track 3 passes and return WATCH coordinate pages after LRWAKE."""
        lattice = (
            f"Q: CHARGE,TOTAL={CHARGE!r}\n"
            'LR: LRWAKE,INPUTFILE="lrw.sdds",TCOLUMN="t",WZCOLUMN="Wz",'
            'WXCOLUMN="Wx",WYCOLUMN="Wy",QXCOLUMN="Qx",QYCOLUMN="Qy",'
            f"TURNS_TO_KEEP={turns_to_keep}\n"
            "D: EMATRIX,L=3.0,ORDER=1,R11=1,R22=1,R33=1,R44=1,R55=1,R66=1\n"
            'W: WATCH,FILENAME="w.sdds",MODE="coordinates"\n'
            "BL: LINE=(Q,LR,W,D)\n"
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},"
            "default_order=1,output=out.sdds &end\n"
            f"&run_control n_steps=1,n_passes={N_PASSES} &end\n"
            "&sdds_beam input=beam.sdds,use_bunched_mode=1,track_pages_separately=0 &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lattice, "run.ele": commands, "lrw.sdds": WAKE_SDDS},
            mode,
            {"beam.sdds": BEAM},
            outputs=("w.sdds",),
        )
        watch = res["w.sdds"]
        if watch.n_pages != N_PASSES:
            sys.exit(f"{mode}: expected {N_PASSES} watch pages, got {watch.n_pages}")
        return [particles(watch, pg) for pg in range(N_PASSES)]


    n_ib_sums, prose_includes = inspect_manual()
    manual_claims_self = n_ib_sums > 0 or prose_includes
    print(
        f"manual doc/lrwake.tex: equations with i=b lower limit={n_ib_sums}, "
        f"prose claims self-wake included={prose_includes}"
    )

    # Expected one-record analytic values from initial state (pass 0 if self-wake included, pass 1 if excluded):
    p_1rec, xp_dip_1, yp_dip_1 = analytic_step(P0, 0.0, 0.0, 0.0, 0.0, 1)
    _, xp_off_1, yp_off_1 = analytic_step(P0, 0.0, 0.0, X_OFF, Y_OFF, 1)
    de_1rec = energy_loss_ev(p_1rec)
    xp_quad_1 = xp_off_1 - xp_dip_1
    yp_quad_1 = yp_off_1 - yp_dip_1

    # Pass 2 state for TURNS_TO_KEEP=2 when self-wake is excluded (1 prior record on pass 1, then 1 on pass 2):
    p_2rec, xp_dip_2, yp_dip_2 = analytic_step(p_1rec, xp_dip_1, yp_dip_1, 0.0, 0.0, 1)
    _, xp_off_2, yp_off_2 = analytic_step(p_1rec, xp_off_1, yp_off_1, X_OFF, Y_OFF, 1)
    de_2rec = energy_loss_ev(p_2rec)

    defect = False
    for mode in modes():
        # 1. TURNS_TO_KEEP=1: code excludes self-wake -> zero on every pass; manual predicts 1 record/pass.
        pages1 = track_lrwake(mode, turns_to_keep=1)
        de1 = [energy_loss_ev(float(pg["p"][0])) for pg in pages1]
        dip_x1 = [float(pg["xp"][0]) for pg in pages1]
        quad_x1 = [float(pg["xp"][3] - pg["xp"][0]) for pg in pages1]
        dip_y1 = [float(pg["yp"][0]) for pg in pages1]
        quad_y1 = [float(pg["yp"][3] - pg["yp"][0]) for pg in pages1]

        code_excludes_self = (
            all(abs(v) <= ATOL_DE for v in de1)
            and all(abs(v) <= ATOL_SLOPE for v in dip_x1 + quad_x1 + dip_y1 + quad_y1)
        )
        code_includes_self = (
            math.isclose(de1[0], de_1rec, rel_tol=RTOL, abs_tol=ATOL_DE)
            and math.isclose(dip_x1[0], xp_dip_1, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
            and math.isclose(quad_x1[0], xp_quad_1, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
        )
        if code_excludes_self == code_includes_self:
            sys.exit(f"{mode} TURNS_TO_KEEP=1 matches neither self-wake-included nor self-wake-excluded model")
        print(
            f"{mode} TURNS_TO_KEEP=1 pass 0..2: observed dE={[round(v, 6) for v in de1]} eV, "
            f"dipole xp={dip_x1[0]:.6e}, quad xp={quad_x1[0]:.6e}, dipole yp={dip_y1[0]:.6e}, "
            f"quad yp={quad_y1[0]:.6e}; manual (self-wake included) pass 0 expects dE={de_1rec:.6g} eV, "
            f"dipole xp={xp_dip_1:.6e}, quad xp={xp_quad_1:.6e}, dipole yp={yp_dip_1:.6e}, "
            f"quad yp={yp_quad_1:.6e}"
        )

        # 2. TURNS_TO_KEEP=2 (control): verify prior-turn wake is active and matches analytic pair sums.
        pages2 = track_lrwake(mode, turns_to_keep=2)
        de2 = [energy_loss_ev(float(pg["p"][0])) for pg in pages2]
        dip_x2 = [float(pg["xp"][0]) for pg in pages2]
        quad_x2 = [float(pg["xp"][3] - pg["xp"][0]) for pg in pages2]
        dip_y2 = [float(pg["yp"][0]) for pg in pages2]
        quad_y2 = [float(pg["yp"][3] - pg["yp"][0]) for pg in pages2]
        if code_excludes_self:
            ok2 = (
                abs(de2[0]) <= ATOL_DE
                and math.isclose(de2[1], de_1rec, rel_tol=RTOL, abs_tol=ATOL_DE)
                and math.isclose(de2[2], de_2rec, rel_tol=RTOL, abs_tol=ATOL_DE)
                and math.isclose(dip_x2[1], xp_dip_1, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
                and math.isclose(quad_x2[1], xp_quad_1, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
                and math.isclose(dip_y2[1], yp_dip_1, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
                and math.isclose(quad_y2[1], yp_quad_1, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
                and math.isclose(dip_x2[2], xp_dip_2, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
                and math.isclose(float(pages2[2]["xp"][3]), xp_off_2, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
                and math.isclose(dip_y2[2], yp_dip_2, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
                and math.isclose(float(pages2[2]["yp"][3]), yp_off_2, rel_tol=RTOL, abs_tol=ATOL_SLOPE)
            )
            print(
                f"{mode} TURNS_TO_KEEP=2 (control) pass 0..2: observed dE={[round(v, 4) for v in de2]} eV, "
                f"pass 1 dipole xp={dip_x2[1]:.6e}, quad xp={quad_x2[1]:.6e}, "
                f"dipole yp={dip_y2[1]:.6e}, quad yp={quad_y2[1]:.6e}; "
                f"expected without self-wake dE=[0, {de_1rec:.6g}, {de_2rec:.6g}] eV"
            )
            if not ok2:
                sys.exit(f"{mode} TURNS_TO_KEEP=2 control disagrees with analytic prior-turn kicks")
        else:
            print(
                f"{mode} TURNS_TO_KEEP=2 (control) pass 0..2: observed dE={[round(v, 4) for v in de2]} eV "
                "(code includes self-wake)"
            )

        defect |= manual_claims_self != code_includes_self

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

