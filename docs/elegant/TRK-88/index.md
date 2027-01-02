---
title: "TRK-88: Backtracking applies a one-ended RFCA or RFCW end-focus lens at the wrong end"
hide:
  - toc
---

# TRK-88 — Backtracking applies a one-ended RFCA or RFCW end-focus lens at the wrong end

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`modify_for_backtracking`, src/get_beamline.c:2209–2218](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2209-L2218)<br>[kick entrance lens, src/simple_rfca.c:1427–1432](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1427-L1432)<br>[kick exit lens, src/simple_rfca.c:1488–1497](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1488-L1497)<br>[matrix dispatch, src/simple_rfca.c:1570–1571](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1570-L1571)<br>[`rfcaLgTrackParticle` end lenses, src/rfcaLinearGain.h:158–162](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L158-L162)<br>[exit lens, src/rfcaLinearGain.h:203–207](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L203-L207)<br>[SRS entrance lens, src/simple_rfca.c:1611–1616](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1611-L1616)<br>[SRS exit lens, src/simple_rfca.c:1664–1668](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1664-L1668)<br>[`back_tracking` contract, doc/elegant.tex:7565–7569](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7565-L7569)<br>[end-focus parameters, src/track_data.c:608–609](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L608-L609)<br>[`RFCW` flags, src/track_data.c:4251](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4251) |

With `back_tracking = 1`, `RFCA` and `RFCW` negate length and voltage without swapping `END1_FOCUS` and `END2_FOCUS`. When only one end-focus lens is enabled, backtracking applies it at the opposite physical end with the wrong focusing sign, breaking time-reversal invariance across kick, default matrix and `SRS` tracking. For 20.00 MeV/c electrons offset up to 1.800 mm through a 0.5000 m, 8.000 MV, 100.0 MHz crest cavity, a forward-then-backward round trip leaves residuals of 251.9 µm and 1.319 mrad for `END1_FOCUS = 1, END2_FOCUS = 0`, and 302.8 µm and 1.319 mrad for `0, 1`, against zero expected. Symmetric settings (`0, 0` and `1, 1`) and manual end swapping close the round trip within 6.534 pm and 17.84 prad.

Run `python TRK-88.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-88.py"

    [Download TRK-88.py](TRK-88.py)

    ```python
    """TRK-88: Backtracking applies a one-ended RFCA or RFCW end-focus lens at the wrong end

    With `back_tracking = 1`, `RFCA` and `RFCW` negate length and voltage without swapping `END1_FOCUS` and `END2_FOCUS`. When only one end-focus lens is enabled, backtracking applies it at the opposite physical end with the wrong focusing sign, breaking time-reversal invariance across kick, default matrix and `SRS` tracking. For 20.00 MeV/c electrons offset up to 1.800 mm through a 0.5000 m, 8.000 MV, 100.0 MHz crest cavity, a forward-then-backward round trip leaves residuals of 251.9 µm and 1.319 mrad for `END1_FOCUS = 1, END2_FOCUS = 0`, and 302.8 µm and 1.319 mrad for `0, 1`, against zero expected. Symmetric settings (`0, 0` and `1, 1`) and manual end swapping close the round trip within 6.534 pm and 17.84 prad.

    The script tracks six 20 MeV/c electrons (with transverse offsets up to 1.8 mm) forward through a 0.5 m, 8 MV, 100 MHz crest RFCA or RFCW cavity and then backtracks the exit beam with back_tracking = 1. It checks the transverse round-trip residuals Δx, Δx′, Δy, Δy′ against exact time-reversal invariance (zero residual) for kick tracking, default matrix tracking and SRS tracking. Symmetric end settings (0/0 and 1/1) and a manual end-swap backtracking run serve as controls.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_MEV = 20.0
    ME_MEV = 0.51099906
    P0 = P_MEV / ME_MEV
    L_CAV = 0.5
    VOLT = 8e6
    FREQ = 100e6
    X0 = np.array([0.0, 0.5e-3, -0.5e-3, 1.0e-3, -1.0e-3, 1.8e-3], dtype=float)
    Y0 = np.array([0.0, -0.5e-3, 0.5e-3, -1.0e-3, 1.0e-3, -1.8e-3], dtype=float)
    PIDS = np.arange(1, len(X0) + 1, dtype=np.int32)


    def make_beam() -> dict[str, np.ndarray]:
        n = len(X0)
        return {
            "x": X0.copy(),
            "xp": np.zeros(n),
            "y": Y0.copy(),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": PIDS.copy(),
        }


    def cav_def(kind: str, e1: int, e2: int, n_kicks: int, *, srs: bool = False) -> str:
        extra = f", CELL_LENGTH={L_CAV}, LSC=0" if kind == "RFCW" else ""
        model = "SRS" if srs else "None"
        sw = 1 if srs else 0
        return (
            f"C: {kind}, L={L_CAV}, VOLT={VOLT}, FREQ={FREQ}, PHASE=90, N_KICKS={n_kicks}, "
            f'END1_FOCUS={e1}, END2_FOCUS={e2}, BODY_FOCUS_MODEL="{model}", '
            f"STANDING_WAVE={sw}, CHANGE_P0=1{extra}"
        )


    def round_trip(
        mode: str,
        kind: str,
        fwd_ends: tuple[int, int],
        bwd_ends: tuple[int, int],
        n_kicks: int,
        *,
        srs: bool = False,
    ) -> tuple[float, float, float, float]:
        """Track forward then with back_tracking=1; return max(|dx|, |dxp|, |dy|, |dyp|)."""
        beam0 = make_beam()
        deck_fwd = (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0:.17g}, "
            "output=out.sdds, final=fin.sdds, random_number_seed=12345 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        res_fwd = run(
            {"line.lte": cav_def(kind, *fwd_ends, n_kicks, srs=srs) + "\nBL: LINE=(C)\n", "run.ele": deck_fwd},
            mode=mode,
            beams={"beam.sdds": beam0},
            outputs=("out.sdds", "fin.sdds"),
        )
        mid = particles(res_fwd["out.sdds"])
        if not np.array_equal(mid["particleID"], PIDS):
            raise RuntimeError("Forward tracking lost particles")
        p_exit = float(res_fwd["fin.sdds"].parameter_dict["pCentral"].data[0])

        # Backtrack from the forward exit beam and exit reference momentum.
        beam_mid = {k: mid[k] for k in ("x", "xp", "y", "yp", "t", "p", "particleID")}
        deck_bwd = (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={p_exit:.17g}, "
            "back_tracking=1, output=out.sdds, random_number_seed=12345 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        res_bwd = run(
            {"line.lte": cav_def(kind, *bwd_ends, n_kicks, srs=srs) + "\nBL: LINE=(C)\n", "run.ele": deck_bwd},
            mode=mode,
            beams={"beam.sdds": beam_mid},
            outputs=("out.sdds",),
        )
        end = particles(res_bwd["out.sdds"])
        if not np.array_equal(end["particleID"], PIDS):
            raise RuntimeError("Backtracking lost particles")

        dx = float(np.max(np.abs(end["x"] - beam0["x"])))
        dxp = float(np.max(np.abs(end["xp"] - beam0["xp"])))
        dy = float(np.max(np.abs(end["y"] - beam0["y"])))
        dyp = float(np.max(np.abs(end["yp"] - beam0["yp"])))
        return dx, dxp, dy, dyp


    def main() -> None:
        defect = False
        ctrl_x_tol, ctrl_xp_tol = 1e-10, 1e-9
        def_x_tol, def_xp_tol = 1e-6, 1e-5

        for mode in modes():
            cases = (
                ("RFCA N_KICKS=30 END=0/0 (control)", "RFCA", (0, 0), (0, 0), 30, False, True),
                ("RFCA N_KICKS=30 END=1/1 (control)", "RFCA", (1, 1), (1, 1), 30, False, True),
                ("RFCA N_KICKS=30 END=1/0 -> manual 0/1 (control)", "RFCA", (1, 0), (0, 1), 30, False, True),
                ("RFCA N_KICKS=0 END=1/0 -> manual 0/1 (control)", "RFCA", (1, 0), (0, 1), 0, False, True),
                ("RFCA N_KICKS=30 END=1/0", "RFCA", (1, 0), (1, 0), 30, False, False),
                ("RFCA N_KICKS=30 END=0/1", "RFCA", (0, 1), (0, 1), 30, False, False),
                ("RFCA N_KICKS=0 END=1/0", "RFCA", (1, 0), (1, 0), 0, False, False),
                ("RFCA N_KICKS=0 END=0/1", "RFCA", (0, 1), (0, 1), 0, False, False),
                ("RFCW N_KICKS=0 END=1/0", "RFCW", (1, 0), (1, 0), 0, False, False),
                ("RFCA SRS END=1/0", "RFCA", (1, 0), (1, 0), 0, True, False),
            )
            for label, kind, fwd, bwd, nk, srs, control in cases:
                dx, dxp, dy, dyp = round_trip(mode, kind, fwd, bwd, nk, srs=srs)
                print(
                    f"{mode} {label}: max|dx|={dx:.4e} m max|dxp|={dxp:.4e} "
                    f"max|dy|={dy:.4e} m max|dyp|={dyp:.4e} expected=0 (time-reversal round trip)"
                )
                if control:
                    if dx > ctrl_x_tol or dxp > ctrl_xp_tol or dy > ctrl_x_tol or dyp > ctrl_xp_tol:
                        raise RuntimeError(f"Control failed: {mode} {label}")
                else:
                    defect |= max(dx, dy) > def_x_tol or max(dxp, dyp) > def_xp_tol

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

