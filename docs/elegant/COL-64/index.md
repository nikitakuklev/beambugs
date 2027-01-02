---
title: "COL-64: File-based ZTRANSVERSE does not double the Nyquist row of trwake2impedance files as ZLONGIT and IMPEDANCE do"
hide:
  - toc
---

# COL-64 — File-based ZTRANSVERSE does not double the Nyquist row of trwake2impedance files as ZLONGIT and IMPEDANCE do

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [src/ztransverse.c:624–644](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ztransverse.c#L624-L644)<br>[632–635](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ztransverse.c#L632-L635)<br>[src/zlongit.c:761–773](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/zlongit.c#L761-L773)<br>[src/impedance.c:146–154](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/impedance.c#L146-L154)<br>[elegantTools/trwake2impedance:14–19](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/elegantTools/trwake2impedance#L14-L19)<br>[SDDSaps/sddsfft.c:804–815](https://github.com/rtsoliday/SDDS/blob/49c8c828c60ed4ca5ff80848a8c944c052b7619f/SDDSaps/sddsfft.c#L804-L815)<br>[doc/ztransverse.tex:32–36](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ztransverse.tex#L32-L36)<br>[doc/impedance.tex:29–32](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/impedance.tex#L29-L32)<br>[82–84](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/impedance.tex#L82-L84) |

When loading an impedance file, `ZTRANSVERSE` doubles the DC row to undo the folded-FFT scaling of `trwake2impedance` (via `sddsfft`), which multiplies interior frequencies by 2 relative to DC and Nyquist, yet leaves the even-length Nyquist row undoubled. `ZLONGIT` and `IMPEDANCE` double both DC and Nyquist rows, so file-based `ZTRANSVERSE` applies half the true Nyquist impedance and disagrees with `TRWAKE` and `IMPEDANCE`, although the manual states exact equivalence between `IMPEDANCE` and `ZTRANSVERSE`. For a 12-electron bunch across five bins and a causal wake with alternating content, `TRWAKE`, `IMPEDANCE` and `ZLONGIT` match a causal pair sum to 1.091×10⁻¹³, whereas `ZTRANSVERSE` departs by 1.911% of peak in both planes, matching a half-Nyquist model to 1.634×10⁻¹⁶.

Run `python COL-64.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-64.py"

    [Download COL-64.py](COL-64.py)

    ```python
    """COL-64: File-based ZTRANSVERSE does not double the Nyquist row of trwake2impedance files as ZLONGIT and IMPEDANCE do

    When loading an impedance file, `ZTRANSVERSE` doubles the DC row to undo the folded-FFT scaling of `trwake2impedance` (via `sddsfft`), which multiplies interior frequencies by 2 relative to DC and Nyquist, yet leaves the even-length Nyquist row undoubled. `ZLONGIT` and `IMPEDANCE` double both DC and Nyquist rows, so file-based `ZTRANSVERSE` applies half the true Nyquist impedance and disagrees with `TRWAKE` and `IMPEDANCE`, although the manual states exact equivalence between `IMPEDANCE` and `ZTRANSVERSE`. For a 12-electron bunch across five bins and a causal wake with alternating content, `TRWAKE`, `IMPEDANCE` and `ZLONGIT` match a causal pair sum to 1.091×10⁻¹³, whereas `ZTRANSVERSE` departs by 1.911% of peak in both planes, matching a half-Nyquist model to 1.634×10⁻¹⁶.

    The script constructs a causal finite-support transverse wake with nonzero alternating content, converts it to a frequency table using the exact folded-FFT scaling of sddsfft and trwake2impedance (which halves both DC and Nyquist rows relative to interior frequencies), and tracks a 12-electron bunch across five integer-spaced bins through TRWAKE, IMPEDANCE, ZLONGIT, and ZTRANSVERSE in serial Elegant and, with --mpi, 3-rank Pelegant. Each element is compared against a direct causal pair sum and against the half-Nyquist Fourier prediction; a second table with the Nyquist row pre-doubled tests the inverse discrepancy between ZTRANSVERSE and IMPEDANCE.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    ME_EV = 510999.06  # SDDS constants.h
    P0 = 100.0  # beta * gamma
    CHARGE = 1.0e-9  # C
    NB = 64
    DT = 10e-12  # s
    X0, Y0 = 1.0e-3, -0.5e-3  # m
    TOL = 1e-12  # relative tolerance against pair sum and half-Nyquist prediction

    # Causal finite-support wake on lags 0..NB-1 (nonzero for lags 1..15, W(0) = 0; bunch span is 4*DT,
    # so max delay 4*DT and wrap-around delay >= 60*DT have zero periodic aliasing).
    _N = np.arange(NB)
    W_WAKE = np.where(
        (_N >= 1) & (_N <= 15),
        1.0e14 * np.exp(-_N / 3.0) * (1.0 - 0.8 * np.cos(np.pi * _N)),
        0.0,
    )
    # Folded FFT matching SDDSaps/sddsfft.c:797-819 + elegantTools/trwake2impedance:14-19:
    # sddsfft -full doubles only interior bins 1..NB/2-1; trwake2impedance divides all rows by 2*df,
    # leaving interior rows at Z_k = DT * sum_n W[n] exp(-2*pi*i*k*n/NB) and DC & Nyquist at Z_k / 2.
    _FREQS = np.arange(NB // 2 + 1) / (NB * DT)
    _Z_EXACT = np.fft.rfft(W_WAKE) * DT


    def make_imp_table(*, double_nyquist: bool = False) -> str:
        zr = _Z_EXACT.real.copy()
        zi = _Z_EXACT.imag.copy()
        zr[0] /= 2.0
        if not double_nyquist:
            zr[-1] /= 2.0
        return (
            "SDDS1\n"
            "&column name=f, units=Hz, type=double &end\n"
            "&column name=ZxReal, units=Ohms/m, type=double &end\n"
            "&column name=ZxImag, units=Ohms/m, type=double &end\n"
            "&column name=ZyReal, units=Ohms/m, type=double &end\n"
            "&column name=ZyImag, units=Ohms/m, type=double &end\n"
            f"&data mode=ascii &end\n! page number 1\n{len(_FREQS)}\n"
            + "".join(
                f"{f!r} {r!r} {i!r} {r!r} {i!r}\n"
                for f, r, i in zip(_FREQS.tolist(), zr.tolist(), zi.tolist(), strict=True)
            )
        )


    WAKE_TABLE = (
        "SDDS1\n"
        "&column name=t, units=s, type=double &end\n"
        "&column name=Wx, units=V/C/m, type=double &end\n"
        "&column name=Wy, units=V/C/m, type=double &end\n"
        f"&data mode=ascii &end\n! page number 1\n{NB}\n"
        + "".join(
            f"{t!r} {w!r} {w!r}\n"
            for t, w in zip((_N * DT).tolist(), W_WAKE.tolist(), strict=True)
        )
    )

    # 12 electrons on 5 integer-spaced bins (span = 4*DT, exact integer so MPI reduction window covers
    # all occupied bins). Non-uniform counts [6, 1, 3, 1, 1] give nonzero alternating moment sum(-1)^j = +8.
    _BINS = np.array([0, 0, 0, 0, 0, 0, 1, 2, 2, 2, 3, 4], dtype=int)
    N_PART = len(_BINS)
    BEAM = {
        "x": np.full(N_PART, X0),
        "y": np.full(N_PART, Y0),
        "t": _BINS * DT,
        "p": np.full(N_PART, P0),
        "particleID": np.arange(1, N_PART + 1, dtype=np.int32),
    }


    def pair_sum_transverse(nyquist_scale: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
        """Transverse kicks (dx', dy') from causal pair sum, optionally scaling the Nyquist Fourier term."""
        d = _BINS[:, None] - _BINS[None, :]
        w_eff = W_WAKE + (nyquist_scale - 1.0) * (_Z_EXACT.real[-1] / (NB * DT)) * ((-1.0) ** _N)
        wmat = w_eff[d % NB]
        pref = (CHARGE / N_PART) / (P0 * ME_EV)
        return pref * (wmat @ BEAM["x"]), pref * (wmat @ BEAM["y"])


    def pair_sum_longitudinal() -> np.ndarray:
        """Longitudinal energy loss (m_e c^2) from causal pair sum using W_WAKE as a V/C wake."""
        d = _BINS[:, None] - _BINS[None, :]
        wmat = np.where(d >= 0, W_WAKE[np.maximum(d, 0)], 0.0)
        return (CHARGE / N_PART) * np.sum(wmat, axis=1) / ME_EV


    def track(mode: str, element: str, imp_text: str) -> dict[str, np.ndarray]:
        lattice = f"Q: CHARGE,TOTAL={CHARGE!r}\n{element}\nBL: LINE=(Q,W)\n"
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            "load_balancing_on=0 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        out = particles(
            run(
                {"lattice.lte": lattice, "run.ele": commands, "wake.sdds": WAKE_TABLE, "imp.sdds": imp_text},
                mode,
                {"beam.sdds": BEAM},
            )["out.sdds"]
        )
        if len(out["p"]) != N_PART:
            sys.exit(f"{mode}: particles lost")
        return out


    PAIR_XP, PAIR_YP = pair_sum_transverse(1.0)
    HALF_XP, HALF_YP = pair_sum_transverse(0.5)
    DBL_XP, DBL_YP = pair_sum_transverse(2.0)
    PAIR_LONG = pair_sum_longitudinal()
    PEAK_X = float(np.max(np.abs(PAIR_XP)))
    PEAK_Y = float(np.max(np.abs(PAIR_YP)))
    PEAK_L = float(np.max(np.abs(PAIR_LONG)))

    IMP_FOLDED = make_imp_table(double_nyquist=False)
    IMP_DOUBLED = make_imp_table(double_nyquist=True)

    defect = False
    for mode in modes():
        # 1. TRWAKE control
        o_tr = track(
            mode,
            'W: TRWAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WXCOLUMN="Wx",WYCOLUMN="Wy",INTERPOLATE=0,SMOOTHING=0',
            IMP_FOLDED,
        )
        e_tr = max(
            float(np.max(np.abs(o_tr["xp"] - PAIR_XP)) / PEAK_X),
            float(np.max(np.abs(o_tr["yp"] - PAIR_YP)) / PEAK_Y),
        )
        print(f"{mode} TRWAKE (control): max|err|/peak={e_tr:.3e} (expected 0 vs causal pair sum)")
        if e_tr > TOL:
            sys.exit(f"{mode} TRWAKE control failed ({e_tr:.3e})")

        # 2. IMPEDANCE control on trwake2impedance-convention table
        o_imp = track(
            mode,
            'W: IMPEDANCE,INPUTFILE="imp.sdds",FREQCOLUMN="f",ZXD_REAL="ZxReal",ZXD_IMAG="ZxImag",'
            'ZYD_REAL="ZyReal",ZYD_IMAG="ZyImag",INTERPOLATE=0,SMOOTHING=0',
            IMP_FOLDED,
        )
        e_imp = max(
            float(np.max(np.abs(o_imp["xp"] - PAIR_XP)) / PEAK_X),
            float(np.max(np.abs(o_imp["yp"] - PAIR_YP)) / PEAK_Y),
        )
        print(f"{mode} IMPEDANCE folded table (control): max|err|/peak={e_imp:.3e} (expected 0 vs causal pair sum)")
        if e_imp > TOL:
            sys.exit(f"{mode} IMPEDANCE control failed ({e_imp:.3e})")

        # 3. ZLONGIT control on same folded table (confirms ZLONGIT doubles Nyquist)
        o_zl = track(
            mode,
            'W: ZLONGIT,ZREAL="imp.sdds=f+ZxReal",ZIMAG="imp.sdds=f+ZxImag",BIN_CENTERED=1,INTERPOLATE=0,SMOOTHING=0',
            IMP_FOLDED,
        )
        loss_zl = np.hypot(1.0, P0) - np.hypot(1.0, o_zl["p"])
        e_zl = float(np.max(np.abs(loss_zl - PAIR_LONG)) / PEAK_L)
        print(f"{mode} ZLONGIT folded table (control): max|err|/peak={e_zl:.3e} (expected 0 vs causal pair sum)")
        if e_zl > TOL:
            sys.exit(f"{mode} ZLONGIT control failed ({e_zl:.3e})")

        # 4. ZTRANSVERSE on trwake2impedance-convention table (defect)
        o_zt = track(
            mode,
            'W: ZTRANSVERSE,INPUTFILE="imp.sdds",FREQCOLUMN="f",ZXREAL="ZxReal",ZXIMAG="ZxImag",'
            'ZYREAL="ZyReal",ZYIMAG="ZyImag",INTERPOLATE=0,SMOOTHING=0',
            IMP_FOLDED,
        )
        e_zt_x = float(np.max(np.abs(o_zt["xp"] - PAIR_XP)) / PEAK_X)
        e_zt_y = float(np.max(np.abs(o_zt["yp"] - PAIR_YP)) / PEAK_Y)
        e_half = max(
            float(np.max(np.abs(o_zt["xp"] - HALF_XP)) / PEAK_X),
            float(np.max(np.abs(o_zt["yp"] - HALF_YP)) / PEAK_Y),
        )
        print(
            f"{mode} ZTRANSVERSE folded table: max|err|/peak=(x {e_zt_x:.6e}, y {e_zt_y:.6e}), "
            f"vs half-Nyquist model={e_half:.3e} (expected 0 vs causal pair sum)"
        )
        if max(e_zt_x, e_zt_y) > TOL:
            if e_half > TOL:
                sys.exit(f"{mode} ZTRANSVERSE error does not match half-Nyquist model ({e_half:.3e})")
            defect = True

        # 5. Pre-doubled Nyquist table control: ZTRANSVERSE matches pair sum while IMPEDANCE doubles Nyquist
        o_zt2 = track(
            mode,
            'W: ZTRANSVERSE,INPUTFILE="imp.sdds",FREQCOLUMN="f",ZXREAL="ZxReal",ZXIMAG="ZxImag",'
            'ZYREAL="ZyReal",ZYIMAG="ZyImag",INTERPOLATE=0,SMOOTHING=0',
            IMP_DOUBLED,
        )
        o_imp2 = track(
            mode,
            'W: IMPEDANCE,INPUTFILE="imp.sdds",FREQCOLUMN="f",ZXD_REAL="ZxReal",ZXD_IMAG="ZxImag",'
            'ZYD_REAL="ZyReal",ZYD_IMAG="ZyImag",INTERPOLATE=0,SMOOTHING=0',
            IMP_DOUBLED,
        )
        e_zt2 = max(
            float(np.max(np.abs(o_zt2["xp"] - PAIR_XP)) / PEAK_X),
            float(np.max(np.abs(o_zt2["yp"] - PAIR_YP)) / PEAK_Y),
        )
        e_imp2 = max(
            float(np.max(np.abs(o_imp2["xp"] - PAIR_XP)) / PEAK_X),
            float(np.max(np.abs(o_imp2["yp"] - PAIR_YP)) / PEAK_Y),
        )
        e_imp2_dbl = max(
            float(np.max(np.abs(o_imp2["xp"] - DBL_XP)) / PEAK_X),
            float(np.max(np.abs(o_imp2["yp"] - DBL_YP)) / PEAK_Y),
        )
        print(
            f"{mode} pre-doubled Nyquist table: ZTRANSVERSE err={e_zt2:.3e}, "
            f"IMPEDANCE err={e_imp2:.6e} (vs 2x-Nyquist model={e_imp2_dbl:.3e})"
        )
        if e_imp2_dbl > TOL:
            sys.exit(f"{mode} IMPEDANCE pre-doubled check failed ({e_imp2_dbl:.3e})")

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

