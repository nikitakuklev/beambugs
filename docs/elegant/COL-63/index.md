---
title: "COL-63: CWAKE is flagged for backtracking but its kicks are not reversed, so backtracking repeats the wake"
hide:
  - toc
---

# COL-63 — CWAKE is flagged for backtracking but its kicks are not reversed, so backtracking repeats the wake

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/track_data.c:4318](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4318)<br>[src/get_beamline.c:782–790](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L782-L790)<br>[src/get_beamline.c:2168–2266](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2168-L2266)<br>[2219–2224](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2219-L2224)<br>[src/cwake.c:445–448](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/cwake.c#L445-L448)<br>[src/cwake.c:83–85](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/cwake.c#L83-L85)<br>[doc/elegant.tex:7565–7569](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7565-L7569)<br>[doc/cwake.tex:65–68](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/cwake.tex#L65-L68)<br>[74–76](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/cwake.tex#L74-L76) |

`CWAKE` carries the `BACKTRACK` element flag, so `run_setup` with `back_tracking = 1` accepts it, but `modify_for_backtracking` has no `T_CWAKE` case to negate its scale `factor` as it does for `WAKE` and `TRWAKE`. Backtracking therefore applies every enabled `CWAKE` channel with its forward sign, doubling the wake on a forward-then-backward round trip. Because `CWAKE` requires an upstream `CHARGE` element and has no charge parameter, backtracking requires `CHARGE` at the line's downstream end. For a 1.000 nC, 200-electron bunch at βγ = 200.0 (β speed over c, γ Lorentz factor) with exponential wakes, round-trip mean residuals equal twice the forward kicks (−2.004×10⁻² mₑc², +2.015×10⁻⁶ rad dipole, +8.062×10⁻⁴ rad quadrupole, +2.015×10⁻⁶ rad constant), while `WAKE` and `TRWAKE` cancel to 4.0×10⁻¹² relative.

Run `python COL-63.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-63.py"

    [Download COL-63.py](COL-63.py)

    ```python
    """COL-63: CWAKE is flagged for backtracking but its kicks are not reversed, so backtracking repeats the wake

    `CWAKE` carries the `BACKTRACK` element flag, so `run_setup` with `back_tracking = 1` accepts it, but `modify_for_backtracking` has no `T_CWAKE` case to negate its scale `factor` as it does for `WAKE` and `TRWAKE`. Backtracking therefore applies every enabled `CWAKE` channel with its forward sign, doubling the wake on a forward-then-backward round trip. Because `CWAKE` requires an upstream `CHARGE` element and has no charge parameter, backtracking requires `CHARGE` at the line's downstream end. For a 1.000 nC, 200-electron bunch at βγ = 200.0 (β speed over c, γ Lorentz factor) with exponential wakes, round-trip mean residuals equal twice the forward kicks (−2.004×10⁻² mₑc², +2.015×10⁻⁶ rad dipole, +8.062×10⁻⁴ rad quadrupole, +2.015×10⁻⁶ rad constant), while `WAKE` and `TRWAKE` cancel to 4.0×10⁻¹² relative.

    The script tracks a 200-electron bunch forward through `(CHARGE, W)` and backward (`back_tracking = 1`) through `(W, CHARGE)` with CWAKE (longitudinal WZCOLUMN, transverse dipole WXCOLUMN, quadrupole QXCOLUMN, and constant CXCOLUMN) in serial Elegant and, with --mpi, 3-rank Pelegant. Each forward kick is verified against a direct causal pair sum, and each round trip is compared with the initial beam. Identical WAKE and TRWAKE round trips, the `(CHARGE, CWAKE)` backtracking abort check, and a forward CWAKE with FACTOR = -1 are the controls.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    ME_EV = 510999.06  # SDDS constants.h
    P0 = 200.0  # beta * gamma
    CHARGE = 1.0e-9  # C
    N_PART = 200
    DT = 10e-12  # s
    N_WAKE = 200
    X0 = 1.0e-3  # m
    Y0 = -0.5e-3  # m
    TOL = 1e-11  # relative tolerance against pair sum and exact cancellation

    # Causal exponential wakes on t = 0..199*DT. Longitudinal W_z(0) = W0/2; transverse wakes 0 at t=0.
    _LAGS = np.arange(N_WAKE)
    _T_WAKE = _LAGS * DT
    _DECAY = np.exp(-_LAGS / 4.0)
    W_Z = np.where(_LAGS == 0, 1.0e13, 2.0e13 * _DECAY)  # V/C
    W_X = np.where(_LAGS == 0, 0.0, 5.0e14 * _DECAY)  # V/C/m
    Q_X = np.where(_LAGS == 0, 0.0, 2.0e17 * _DECAY)  # V/C/m^2
    C_X = np.where(_LAGS == 0, 0.0, 5.0e11 * _DECAY)  # V/C

    WAKE_TABLE = (
        "SDDS1\n"
        "&column name=t, units=s, type=double &end\n"
        "&column name=Wz, units=V/C, type=double &end\n"
        "&column name=Wx, units=V/C/m, type=double &end\n"
        "&column name=Qx, units=V/C/m^2, type=double &end\n"
        "&column name=Cx, units=V/C, type=double &end\n"
        f"&data mode=ascii &end\n! page number 1\n{N_WAKE}\n"
        + "".join(
            f"{t!r} {wz!r} {wx!r} {qx!r} {cx!r}\n"
            for t, wz, wx, qx, cx in zip(
                _T_WAKE.tolist(), W_Z.tolist(), W_X.tolist(), Q_X.tolist(), C_X.tolist(), strict=True
            )
        )
    )

    # 200 electrons: 20 per bin across 10 consecutive bins (0..9*DT).
    _BINS = np.repeat(np.arange(10), N_PART // 10)
    _TIMES = _BINS * DT
    _IDS = np.arange(1, N_PART + 1, dtype=np.int32)
    INITIAL_BEAM = {
        "x": np.full(N_PART, X0),
        "xp": np.zeros(N_PART),
        "y": np.full(N_PART, Y0),
        "yp": np.zeros(N_PART),
        "t": _TIMES,
        "p": np.full(N_PART, P0),
        "particleID": _IDS,
    }


    def pair_sum_kick(channel: str) -> np.ndarray:
        """Direct causal pair-sum forward kick: delta_gamma (m_e c^2) for longitudinal, delta_xp for transverse."""
        d = _BINS[:, None] - _BINS[None, :]
        q_macro = CHARGE / N_PART
        if channel == "Wz":
            wmat = np.where(d >= 0, W_Z[np.maximum(d, 0)], 0.0)
            return -q_macro * np.sum(wmat, axis=1) / ME_EV
        if channel == "Wx":
            wmat = np.where(d >= 0, W_X[np.maximum(d, 0)], 0.0)
            return q_macro * (wmat @ np.full(N_PART, X0)) / (P0 * ME_EV)
        if channel == "Qx":
            wmat = np.where(d >= 0, Q_X[np.maximum(d, 0)], 0.0)
            return q_macro * np.sum(wmat, axis=1) * X0 / (P0 * ME_EV)
        if channel == "Cx":
            wmat = np.where(d >= 0, C_X[np.maximum(d, 0)], 0.0)
            return q_macro * np.sum(wmat, axis=1) / (P0 * ME_EV)
        raise ValueError(channel)


    def observable(beam: dict[str, np.ndarray], col: str) -> np.ndarray:
        """Energy gamma (m_e c^2) when col == 'p', else the requested coordinate column."""
        return np.hypot(1.0, beam["p"]) if col == "p" else beam[col]


    def track(mode: str, element: str, beam: dict[str, np.ndarray], *, backtrack: int, line: str | None = None) -> dict[str, np.ndarray]:
        if line is None:
            line = "(W,Q)" if backtrack else "(Q,W)"
        lattice = f"Q: CHARGE,TOTAL={CHARGE!r}\n{element}\nBL: LINE={line}\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            f"back_tracking={backtrack},load_balancing_on=0 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        out = particles(
            run({"lattice.lte": lattice, "run.ele": commands, "wake.sdds": WAKE_TABLE}, mode, {"beam.sdds": beam})[
                "out.sdds"
            ]
        )
        if len(out["p"]) != N_PART:
            sys.exit(f"{mode}: particles lost")
        return out


    CASES = (
        (
            "WAKE Wz (control)",
            'W: WAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WCOLUMN="Wz",INTERPOLATE=0,SMOOTHING=0,CHANGE_P0=0',
            "Wz",
            "p",
            True,
        ),
        (
            "TRWAKE Wx (control)",
            'W: TRWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WXCOLUMN="Wx",INTERPOLATE=0,SMOOTHING=0',
            "Wx",
            "xp",
            True,
        ),
        (
            "CWAKE WZCOLUMN",
            'W: CWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WZCOLUMN="Wz",INTERPOLATE=0,SMOOTHING=0,CHANGE_P0=0',
            "Wz",
            "p",
            False,
        ),
        (
            "CWAKE WXCOLUMN",
            'W: CWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WXCOLUMN="Wx",INTERPOLATE=0,SMOOTHING=0',
            "Wx",
            "xp",
            False,
        ),
        (
            "CWAKE QXCOLUMN",
            'W: CWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",QXCOLUMN="Qx",INTERPOLATE=0,SMOOTHING=0',
            "Qx",
            "xp",
            False,
        ),
        (
            "CWAKE CXCOLUMN",
            'W: CWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",CXCOLUMN="Cx",INTERPOLATE=0,SMOOTHING=0',
            "Cx",
            "xp",
            False,
        ),
    )

    defect = False
    for mode in modes():
        # Confirm reach precondition: single upstream CHARGE line (Q, W) aborts on backtracking.
        try:
            track(
                mode,
                'W: CWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WZCOLUMN="Wz",INTERPOLATE=0,SMOOTHING=0',
                INITIAL_BEAM,
                backtrack=1,
                line="(Q,W)",
            )
            sys.exit(f"{mode}: expected (Q, W) backtracking without exit CHARGE to abort")
        except RunFailure as exc:
            if "requires a CHARGE element upstream" not in exc.log:
                sys.exit(f"{mode}: unexpected abort message for (Q, W): {exc.log[-300:]}")

        for label, elem, chan, col, is_control in CASES:
            expected_fwd = pair_sum_kick(chan)
            peak = float(np.max(np.abs(expected_fwd)))
            init_val = observable(INITIAL_BEAM, col)
            fwd = track(mode, elem, INITIAL_BEAM, backtrack=0)
            fwd_val = observable(fwd, col)
            fwd_kick = fwd_val - init_val
            fwd_err = float(np.max(np.abs(fwd_kick - expected_fwd)) / peak)
            if fwd_err > TOL:
                sys.exit(f"{mode} {label}: forward kick disagrees with causal pair sum ({fwd_err:.3e})")

            bt = track(mode, elem, fwd, backtrack=1)
            bt_val = observable(bt, col)
            bt_kick = bt_val - fwd_val
            rt_residual = bt_val - init_val
            rt_rel = float(np.max(np.abs(rt_residual)) / peak)
            print(
                f"{mode} {label}: forward mean={fwd_kick.mean():+.6e}, backtrack mean={bt_kick.mean():+.6e}, "
                f"round-trip mean={rt_residual.mean():+.6e} (max|res|/peak={rt_rel:.3e}; expected 0)"
            )
            if is_control:
                if rt_rel > TOL:
                    sys.exit(f"{mode} {label}: control round trip failed ({rt_rel:.3e})")
            else:
                if rt_rel > TOL:
                    # On the second pass, transverse wake divides by pz = p / sqrt(1 + xp^2 + yp^2),
                    # scaling the repeated kick by sqrt(1 + fwd_kick^2).
                    expected_repeat = (
                        2.0 * expected_fwd
                        if col == "p"
                        else expected_fwd * (1.0 + np.sqrt(1.0 + expected_fwd**2))
                    )
                    double_err = float(np.max(np.abs(rt_residual - expected_repeat)) / peak)
                    if double_err > TOL:
                        sys.exit(
                            f"{mode} {label}: round-trip residual matches neither 0 nor repeated wake ({double_err:.3e})"
                        )
                    defect = True

        # Mechanism control: forward CWAKE with FACTOR=-1 cancels the forward WZCOLUMN kick.
        fwd_cw = track(
            mode,
            'W: CWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WZCOLUMN="Wz",INTERPOLATE=0,SMOOTHING=0,CHANGE_P0=0',
            INITIAL_BEAM,
            backtrack=0,
        )
        inv_cw = track(
            mode,
            'W: CWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WZCOLUMN="Wz",FACTOR=-1,INTERPOLATE=0,SMOOTHING=0,CHANGE_P0=0',
            fwd_cw,
            backtrack=0,
        )
        peak_z = float(np.max(np.abs(pair_sum_kick("Wz"))))
        inv_rel = float(
            np.max(np.abs(observable(inv_cw, "p") - observable(INITIAL_BEAM, "p"))) / peak_z
        )
        print(f"{mode} CWAKE FACTOR=-1 forward inverse (control): max|res|/peak={inv_rel:.3e} (expected 0)")
        if inv_rel > TOL:
            sys.exit(f"{mode} CWAKE FACTOR=-1 control failed ({inv_rel:.3e})")

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

