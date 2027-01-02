---
title: "COL-61: Pelegant ZLONGIT, ZTRANSVERSE and IMPEDANCE sum the current histogram over a window that can omit the last occupied bin"
hide:
  - toc
---

# COL-61 — Pelegant ZLONGIT, ZTRANSVERSE and IMPEDANCE sum the current histogram over a window that can omit the last occupied bin

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/zlongit.c:391–415](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/zlongit.c#L391-L415)<br>[src/ztransverse.c:290–314](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ztransverse.c#L290-L314)<br>[src/impedance.c:464–486](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/impedance.c#L464-L486)<br>[src/ztransverse.c:227–230](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ztransverse.c#L227-L230)<br>[src/impedance.c:389–393](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/impedance.c#L389-L393)<br>[src/zlongit.c:307–349](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/zlongit.c#L307-L349)<br>[src/zlongit.c:335–345](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/zlongit.c#L335-L345)<br>[src/impedance.c:447–454](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/impedance.c#L447-L454) |

Under Pelegant, `ZLONGIT`, `ZTRANSVERSE` and `IMPEDANCE` sum current histograms over `floor(span / Δt) + 2` bins (Δt the bin width) from one bin before the earliest particle, omitting the last occupied bin whenever fractional alignment places it one bin further. Each worker then convolves the global interior with its local entry in that bin, departing from serial tracking; with `AREA_WEIGHT = 1` and `INTERPOLATE = 1`, the spill bin past the last particle is omitted for every span. For a 4000-particle 8.7-bin flat-top bunch on three ranks, peak-normalized kick errors against serial reach 3.797% in default `ZLONGIT`, 2.084% in `BIN_CENTERED = 1` `ZLONGIT` and `IMPEDANCE`, and 2.642% in `ZTRANSVERSE`, while spans within the window match serial.

Run `python COL-61.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-61.py"

    [Download COL-61.py](COL-61.py)

    ```python
    """COL-61: Pelegant ZLONGIT, ZTRANSVERSE and IMPEDANCE sum the current histogram over a window that can omit the last occupied bin

    Under Pelegant, `ZLONGIT`, `ZTRANSVERSE` and `IMPEDANCE` sum current histograms over `floor(span / Δt) + 2` bins (Δt the bin width) from one bin before the earliest particle, omitting the last occupied bin whenever fractional alignment places it one bin further. Each worker then convolves the global interior with its local entry in that bin, departing from serial tracking; with `AREA_WEIGHT = 1` and `INTERPOLATE = 1`, the spill bin past the last particle is omitted for every span. For a 4000-particle 8.7-bin flat-top bunch on three ranks, peak-normalized kick errors against serial reach 3.797% in default `ZLONGIT`, 2.084% in `BIN_CENTERED = 1` `ZLONGIT` and `IMPEDANCE`, and 2.642% in `ZTRANSVERSE`, while spans within the window match serial.

    Setup: always runs 3-rank Pelegant (Open MPI `mpirun` on `PATH`) beside serial Elegant, because
    the defect occurs only under MPI.

    The script tracks a deterministically permuted 4000-particle uniform flat-top electron bunch of four spans (8.2, 8.7, 9.2, and 9.7 bins) through ZLONGIT (default, BIN_CENTERED = 1, and AREA_WEIGHT = 1 with INTERPOLATE = 1), IMPEDANCE, and ZTRANSVERSE in serial Elegant and 3-rank Pelegant. Each case is compared with serial tracking and with an independent FFT convolution model that leaves bins outside the MPI reduction window [offset, offset + length) unreduced per worker. Spans whose last occupied bin falls inside the window are the controls.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    ME_EV = 510999.06  # SDDS constants.h
    P0 = 200.0  # beta * gamma
    CHARGE = 1.0e-9  # C
    N_PART = 4000
    NB = 64
    DT = 10e-12  # s
    X_OFFSET = 1.0e-3  # m
    SPANS = (8.2, 8.7, 9.2, 9.7)  # bunch length in units of DT
    MATCH_TOL = 1e-10  # relative tolerance for predicted matches and model checks (p->gamma rounding ~2e-12)

    # Causal finite-support exponential wakes sampled on NB bins (support <= 15*DT < NB*DT/2).
    # Longitudinal W_L(0) = W0/2 (self-bin term); transverse W_x(0) = 0 plus broadband-like discrete
    # impedance table with small non-zero W_x[0] = 0.25*W_x0 (e.g. a resonator with finite cutoff).
    _LAGS = np.arange(NB)
    _EXP = np.exp(-_LAGS / 3.0)
    W_LONG = np.where(_LAGS == 0, 1.0e13, np.where(_LAGS <= 15, 2.0e13 * _EXP, 0.0))
    # For ZTRANSVERSE, also build a damped broadband-resonator frequency table on f_k = k/(NB*DT),
    # f_r = 1/(4*DT), Q = 1, Rs = 1e6 Ohm/m (with Z[0]/2 for ZTRANSVERSE's DC doubling, Z[N/2] as-is).
    _FREQS = np.arange(NB // 2 + 1) / (NB * DT)
    _ZL = np.fft.rfft(W_LONG) * DT
    _ZL_R = _ZL.real.copy()
    _ZL_I = _ZL.imag.copy()
    _ZL_R[0] /= 2.0
    _ZL_R[-1] /= 2.0

    _FR = 1.0 / (4.0 * DT)
    _R = _FREQS / _FR
    _SAFE_R = np.where(_R == 0.0, 1.0, _R)
    _ZX_BB = np.where(_R == 0.0, 1.0e6, (-1j / _SAFE_R) * 1.0e6 / (1.0 + 1j * (_SAFE_R - 1.0 / _SAFE_R)))
    _ZX_R = _ZX_BB.real.copy()
    _ZX_I = _ZX_BB.imag.copy()
    _ZX_R[0] /= 2.0

    IMP_TABLE = (
        "SDDS1\n"
        "&column name=f, units=Hz, type=double &end\n"
        "&column name=ZLReal, units=Ohms, type=double &end\n"
        "&column name=ZLImag, units=Ohms, type=double &end\n"
        "&column name=ZxReal, units=Ohms/m, type=double &end\n"
        "&column name=ZxImag, units=Ohms/m, type=double &end\n"
        f"&data mode=ascii &end\n! page number 1\n{len(_FREQS)}\n"
        + "".join(
            f"{f!r} {lr!r} {li!r} {xr!r} {xi!r}\n"
            for f, lr, li, xr, xi in zip(
                _FREQS.tolist(), _ZL_R.tolist(), _ZL_I.tolist(), _ZX_R.tolist(), _ZX_I.tolist(), strict=True
            )
        )
    )

    PERM = np.random.default_rng(20270101).permutation(N_PART)


    def make_beam(span_bins: float) -> dict[str, np.ndarray]:
        """Uniform flat-top bunch of length span_bins * DT, shuffled across the two MPI workers."""
        t_sorted = np.linspace(0.0, span_bins * DT, N_PART)
        ids = np.arange(1, N_PART + 1, dtype=np.int32)
        return {
            "x": np.full(N_PART, X_OFFSET),
            "t": t_sorted[PERM],
            "p": np.full(N_PART, P0),
            "particleID": ids[PERM],
        }


    def predict_omitted(
        span_bins: float, *, bin_centered: bool, area_weight: bool, interpolate: bool = False
    ) -> bool:
        """Predict from the MPI reduction window [offset, offset+length) whether a particle sees an unreduced bin."""
        t_min_part = 0.0
        t_max_part = span_bins * DT
        t_mean = 0.5 * t_max_part
        tmin = (t_min_part - DT) if bin_centered else (t_mean - DT * NB / 2.0)
        raw_off = int((t_min_part - tmin) / DT) - 1
        offset = raw_off if raw_off != 0 else 0
        length = min(int((t_max_part - t_min_part) / DT) + 2, NB)
        if offset < 0:
            length -= offset
            offset = 0
        ib_max = int((t_max_part - tmin) / DT + 0.5) if bin_centered else int((t_max_part - tmin) / DT)
        # With AREA_WEIGHT=1, bin ib_max+1 receives spill charge; INTERPOLATE=1 reads V[ib_max+1].
        max_observed = ib_max + 1 if (area_weight and interpolate) else ib_max
        return max_observed >= offset + length


    def model_unreduced(
        beam: dict[str, np.ndarray],
        *,
        col: str,
        bin_centered: bool,
        area_weight: bool,
        interpolate: bool = False,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Independent serial and 2-worker Pelegant FFT models (delta_gamma or xp) sorted by particleID."""
        t = beam["t"]
        t_min_part, t_max_part, t_mean = float(t.min()), float(t.max()), float(t.mean())
        tmin = (t_min_part - DT) if bin_centered else (t_mean - DT * NB / 2.0)
        raw_off = int((t_min_part - tmin) / DT) - 1
        offset = raw_off if raw_off != 0 else 0
        length = min(int((t_max_part - t_min_part) / DT) + 2, NB)
        if offset < 0:
            length -= offset
            offset = 0
        if offset + length > NB:
            length = NB - offset

        def bin_subset(ts: np.ndarray, xs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            hist = np.zeros(NB)
            if bin_centered:
                ib = np.floor((ts - tmin) / DT + 0.5).astype(int)
            else:
                ib = np.floor((ts - tmin) / DT).astype(int)
            for idx, tv, xv in zip(ib.tolist(), ts.tolist(), xs.tolist(), strict=True):
                if 0 <= idx < NB:
                    w = xv if col == "xp" else 1.0
                    if area_weight and col == "p" and idx > (0 if bin_centered else 1) and idx < NB - 1:
                        center = (idx * DT + tmin) if bin_centered else ((idx + 0.5) * DT + tmin)
                        dist = (tv - center) / DT
                        hist[idx] += 0.5
                        hist[idx - 1] += 0.25 - 0.5 * dist
                        hist[idx + 1] += 0.25 + 0.5 * dist
                    else:
                        hist[idx] += w
            return hist, ib

        # With load_balancing_on=0 and 3 ranks, worker 1 takes the first half of rows, worker 2 the rest.
        half = N_PART // 2
        h1, ib1 = bin_subset(t[:half], beam["x"][:half])
        h2, ib2 = bin_subset(t[half:], beam["x"][half:])
        h_full = h1 + h2
        z_full = _ZX_BB.copy() if col == "xp" else _ZL.copy()

        def volt(hist: np.ndarray) -> np.ndarray:
            return np.fft.irfft(np.fft.rfft(hist) * z_full, n=NB) * (CHARGE / N_PART / DT)

        def sample(v: np.ndarray, ts: np.ndarray, ib: np.ndarray) -> np.ndarray:
            if not interpolate:
                return v[ib]
            out = np.empty(len(ts))
            for k, (tv, idx) in enumerate(zip(ts.tolist(), ib.tolist(), strict=True)):
                if idx <= 0:
                    out[k] = v[idx]
                    continue
                center = (idx * DT + tmin) if bin_centered else ((idx + 0.5) * DT + tmin)
                dt1 = tv - center
                if dt1 < 0.0:
                    dt1 += DT
                    j = idx
                else:
                    j = idx + 1
                out[k] = v[j - 1] + (v[j] - v[j - 1]) / DT * dt1 if j < NB else 0.0
            return out

        v_ser = volt(h_full)
        h1_mpi = h1.copy()
        h2_mpi = h2.copy()
        h1_mpi[offset : offset + length] = h_full[offset : offset + length]
        h2_mpi[offset : offset + length] = h_full[offset : offset + length]
        v_m1, v_m2 = volt(h1_mpi), volt(h2_mpi)

        scale = 1.0 / (P0 * ME_EV) if col == "xp" else 1.0 / ME_EV
        val_ser = np.concatenate([sample(v_ser, t[:half], ib1), sample(v_ser, t[half:], ib2)]) * scale
        val_mpi = np.concatenate([sample(v_m1, t[:half], ib1), sample(v_m2, t[half:], ib2)]) * scale
        order = np.argsort(beam["particleID"], kind="stable")
        return val_ser[order], val_mpi[order]


    def track(mode: str, element: str, beam: dict[str, np.ndarray], *, col: str) -> np.ndarray:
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
            run({"lattice.lte": lattice, "run.ele": commands, "imp.sdds": IMP_TABLE}, mode, {"beam.sdds": beam})[
                "out.sdds"
            ]
        )
        if len(out[col]) != N_PART:
            sys.exit(f"{mode}: particles lost")
        if col == "p":
            return np.hypot(1.0, P0) - np.hypot(1.0, out["p"])
        return out[col]


    CASES = (
        (
            "ZLONGIT default",
            'W: ZLONGIT,ZREAL="imp.sdds=f+ZLReal",ZIMAG="imp.sdds=f+ZLImag",SMOOTHING=0,INTERPOLATE=0',
            "p",
            False,
            False,
            False,
        ),
        (
            "ZLONGIT BIN_CENTERED=1",
            'W: ZLONGIT,ZREAL="imp.sdds=f+ZLReal",ZIMAG="imp.sdds=f+ZLImag",BIN_CENTERED=1,SMOOTHING=0,INTERPOLATE=0',
            "p",
            True,
            False,
            False,
        ),
        (
            "ZLONGIT AREA_WEIGHT=1 INTERPOLATE=1",
            'W: ZLONGIT,ZREAL="imp.sdds=f+ZLReal",ZIMAG="imp.sdds=f+ZLImag",AREA_WEIGHT=1,SMOOTHING=0,INTERPOLATE=1',
            "p",
            False,
            True,
            True,
        ),
        (
            "IMPEDANCE",
            'W: IMPEDANCE,INPUTFILE="imp.sdds",FREQCOLUMN="f",ZL_REAL="ZLReal",ZL_IMAG="ZLImag",SMOOTHING=0,INTERPOLATE=0',
            "p",
            True,
            False,
            False,
        ),
        (
            "ZTRANSVERSE",
            'W: ZTRANSVERSE,INPUTFILE="imp.sdds",FREQCOLUMN="f",ZXREAL="ZxReal",ZXIMAG="ZxImag",YFACTOR=0,SMOOTHING=0,INTERPOLATE=0',
            "xp",
            True,
            False,
            False,
        ),
    )

    # Always run 3-rank Pelegant beside serial Elegant (also consumes --mpi if passed).
    (MPI_MODE,) = modes(mpi_only=True)
    defect = False

    for label, elem, col, bin_centered, area_weight, interpolate in CASES:
        for span in SPANS:
            beam = make_beam(span)
            ser = track("serial", elem, beam, col=col)
            mpi = track(MPI_MODE, elem, beam, col=col)
            peak = float(np.max(np.abs(ser)))
            rel_diff = float(np.max(np.abs(mpi - ser)) / peak)
            predicted = predict_omitted(
                span, bin_centered=bin_centered, area_weight=area_weight, interpolate=interpolate
            )
            m_ser, m_mpi = model_unreduced(
                beam, col=col, bin_centered=bin_centered, area_weight=area_weight, interpolate=interpolate
            )
            ser_model_err = float(np.max(np.abs(ser - m_ser)) / peak)
            mpi_model_err = float(np.max(np.abs(mpi - m_mpi)) / peak)
            if ser_model_err > MATCH_TOL:
                sys.exit(f"{label} span={span}: serial disagrees with FFT model ({ser_model_err:.3e})")
            if rel_diff > MATCH_TOL and mpi_model_err > MATCH_TOL:
                sys.exit(
                    f"{label} span={span}: MPI mismatch ({rel_diff:.3e}) does not follow unreduced-window model ({mpi_model_err:.3e})"
                )
            role = "defect" if predicted else "control"
            print(
                f"{label} span={span:.1f} bins ({role}): max|Pelegant-serial|/peak={rel_diff:.6e} "
                f"(expected 0, serial parity; unreduced-window model err={mpi_model_err:.3e})"
            )
            if not predicted and rel_diff > MATCH_TOL:
                sys.exit(f"{label} span={span}: predicted-match control disagreed with serial ({rel_diff:.3e})")
            if predicted and rel_diff > MATCH_TOL:
                defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3- and 5-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3- and 5-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

