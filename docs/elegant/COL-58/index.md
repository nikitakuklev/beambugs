---
title: "COL-58: CORGPLATES ignores valid positive DT when sampling and binning its wake"
hide:
  - toc
---

# COL-58 — CORGPLATES ignores valid positive DT when sampling and binning its wake

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/wake.c:806–810](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L806-L810)<br>[src/wake.c:812–887](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L812-L887)<br>[233–274](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L233-L274)<br>[src/wake.c:661–667](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/wake.c#L661-L667)<br>[doc/corgplates.tex:7–10](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/corgplates.tex#L7-L10)<br>[src/track_data.c:4072–4073](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4072-L4073) |

CORGPLATES checks that a positive `DT` is no larger than its default interval 0.1/(kc), with k the plates' wake wavenumber and c the speed of light, but never uses it: the wake is sampled and the beam binned at the default interval whatever finer `DT` is given, so the resolution setting has no effect. CORGPIPE applies its `DT`. For a 180.0 pC, 8.393 ps electron bunch in 1.650 m of plates with a 0.9000 mm half-gap, the energy loss stays 178.1 keV rms from a causal pair sum at the actual arrival times with `DT` omitted, a quarter and a tenth of the default; honoring `DT` reduces that binning error to 78.45 and 33.90 keV.

Run `python COL-58.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-58.py"

    [Download COL-58.py](COL-58.py)

    ```python
    """COL-58: CORGPLATES ignores valid positive DT when sampling and binning its wake

    CORGPLATES checks that a positive `DT` is no larger than its default interval 0.1/(kc), with k the plates' wake wavenumber and c the speed of light, but never uses it: the wake is sampled and the beam binned at the default interval whatever finer `DT` is given, so the resolution setting has no effect. CORGPIPE applies its `DT`. For a 180.0 pC, 8.393 ps electron bunch in 1.650 m of plates with a 0.9000 mm half-gap, the energy loss stays 178.1 keV rms from a causal pair sum at the actual arrival times with `DT` omitted, a quarter and a tenth of the default; honoring `DT` reduces that binning error to 78.45 and 33.90 keV.

    The script tracks a fixed 1536-particle bunch through 1.65 m of CORGPLATES with DT omitted, a
    quarter and a tenth of the default interval, and compares each energy loss with a causal pair sum
    of the plate wake at the particles' actual arrival times and with the same sum on the histogram
    grid of the default and the requested interval. CORGPIPE with the same three settings, and a WAKE
    holding the plate formula tabulated at each interval, are the controls.
    """

    import math
    import sys

    import numpy as np
    from _elegant import particles, run, verdict

    C = 299_792_458.0
    Z0 = 4e-7 * math.pi * C  # ohm
    ELECTRON_KEV = 510.99906  # SDDS constants.h
    P0 = 1600.0  # beta gamma
    CHARGE = 180e-12  # C
    LENGTH = 1.65  # m
    PLATES = {"HALFGAP": 0.90e-3, "PERIOD": 0.40e-3, "DEPTH": 0.48e-3}
    PIPE = {"RADIUS": 2.8e-3, "PERIOD": 0.28e-3, "DEPTH": 0.31e-3, "GAP": 0.155e-3}
    MODEL_TOL = 1e-6  # keV, agreement of a native run with the binned pair sum


    def centers(lo, hi, n):
        return lo + (hi - lo) * (np.arange(n) + 0.5) / n


    # A uniform 8.4 ps bunch with two narrow peaks, 1536 particles of equal charge.
    TIMES = 1e-12 * np.sort(
        np.concatenate([centers(-4.2, 4.2, 1152), centers(-1.36, -1.23, 256), centers(1.49, 1.68, 128)])
    )
    N = TIMES.size
    SPAN = float(np.ptp(TIMES))


    def plate_wake():
        """(k, Q, W0): single-mode wake W0 cos(k c tau) exp(-k c tau/2Q), integrated over LENGTH.

        Zhang et al., PRSTAB 18, 010702 (2015), Eq. 18 and Appendix A, as the CORGPLATES manual cites.
        """
        a = PLATES["HALFGAP"]
        h, p = PLATES["DEPTH"] / a, PLATES["PERIOD"] / a
        amplitude = (
            (0.1483 * (1 - p) + 0.1418) * (1 - h) + (-0.0437 * (1 - p) + 0.1460) * (1 - p) + 0.5908
        )
        k = (1.7096 / math.sqrt(h) - 0.5026) / a
        quality = (3.2495 * h - 9.1830) * h + 10.2230
        return k, quality, amplitude * math.pi * Z0 * C * LENGTH / (16 * a**2)


    def pipe_wake():
        """(k, Q, W0) of the dominant corrugated-pipe mode (Bane and Stupakov, SLAC-PUB-14925)."""
        r = PIPE["RADIUS"]
        k = math.sqrt(2 * PIPE["PERIOD"] / (r * PIPE["DEPTH"] * PIPE["GAP"]))
        return k, math.inf, Z0 * C * LENGTH / (math.pi * r**2)


    def pair_loss(wake, dt=None, bins=None):
        """Energy loss (keV) of each particle from a causal sum over the particles ahead of it.

        Unbinned (dt None): actual time differences, half of W(0) for the particle's own field.
        Binned: times rounded to bin centers dt apart and centered on the mean, the whole source bin
        counted at zero lag, as Elegant's histogram convolution does.
        """
        k, quality, w0 = wake
        if dt is None:
            lags = TIMES[:, None] - TIMES[None, :]
            weights = (lags > 0).astype(float)
            np.fill_diagonal(weights, 0.5)
        else:
            if bins is None:
                raise ValueError("a binned sum needs the bin count")
            index = np.floor((TIMES - TIMES.mean()) / dt + bins / 2 + 0.5).astype(int)
            lags = (index[:, None] - index[None, :]) * dt
            weights = (lags >= 0).astype(float)
        phase = k * C * np.maximum(lags, 0)
        kernel = np.cos(phase) * np.exp(-phase / (2 * quality))
        return CHARGE / N * w0 * 1e-3 * np.sum(kernel * weights, axis=1)


    def track(element_line, table=None):
        """Energy loss (keV) of each particle, by particle ID."""
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        files = {"lattice.lte": f"Q: CHARGE,TOTAL={CHARGE!r}\n{element_line}", "run.ele": commands}
        if table is not None:
            files["wake.sdds"] = table
        beam = {"t": TIMES, "p": np.full(N, P0), "particleID": np.arange(1, N + 1)}
        out = particles(run(files, "serial", {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != N:
            sys.exit("particles lost")
        return (np.hypot(1, P0) - np.hypot(1, out["p"])) * ELECTRON_KEV


    def corrugated(element, geometry, dt):
        fields = ",".join(f"{key}={value!r}" for key, value in geometry.items())
        extra = "" if dt is None else f",DT={dt!r}"
        return f"W: {element},L={LENGTH!r},{fields}{extra}\nBL: LINE=(Q,W)\n"


    def tabulated(wake, dt):
        """WAKE of the plate formula sampled every dt over three bunch lengths, between half drifts."""
        k, quality, w0 = wake
        bins = int(3 * SPAN / dt)
        lag = dt * np.arange(bins)
        phase = k * C * lag
        values = w0 * np.exp(-phase / (2 * quality)) * np.cos(phase)
        rows = "".join(f"{a!r} {b!r}\n" for a, b in zip(lag.tolist(), values.tolist(), strict=True))
        table = (
            "SDDS1\n&column name=t, units=s, type=double &end\n&column name=W, units=V/C, type=double &end\n"
            "&data mode=ascii, no_row_counts=1 &end\n" + rows
        )
        line = (
            f"D: DRIFT,L={LENGTH / 2!r}\n"
            f'W: WAKE,INPUTFILE="wake.sdds",TCOLUMN="t",WCOLUMN="W",N_BINS={bins}\nBL: LINE=(Q,D,W,D)\n'
        )
        return line, table, bins


    def rms(values):
        return float(np.sqrt(np.mean(values**2)))


    defect = True
    for element, geometry, wake, span_factor in (
        ("CORGPLATES", PLATES, plate_wake(), 3.0),
        ("CORGPIPE", PIPE, pipe_wake(), 1.5),
    ):
        dt0 = 0.1 / (wake[0] * C)  # default interval, 0.1/(k c)
        exact = pair_loss(wake)
        print(f"{element}: default interval dt0={dt0 * 1e12:.6f} ps; bunch span {SPAN * 1e12:.3f} ps")
        base = None
        for label, divisor in (("DT omitted", 1), ("DT=dt0/4", 4), ("DT=dt0/10", 10)):
            loss = track(corrugated(element, geometry, None if divisor == 1 else dt0 / divisor))
            base = loss if base is None else base
            requested = dt0 / divisor
            # With automatic TMAX the histogram covers span_factor bunch lengths (wake.c).
            binned = {
                name: pair_loss(wake, step, int(span_factor * SPAN / step))
                for name, step in (("dt0", dt0), ("requested", requested))
            }
            used = [name for name, model in binned.items() if np.abs(loss - model).max() < MODEL_TOL]
            print(
                f"  {label}: rms error vs unbinned pair sum={rms(loss - exact):.3f} keV (binned at the "
                f"requested interval: {rms(binned['requested'] - exact):.3f} keV); identical to DT omitted="
                f"{bool(np.array_equal(loss, base))}; matches the binned sum at "
                f"{' and '.join(used) if used else 'neither interval'}"
            )
            if "requested" not in used and "dt0" not in used:
                sys.exit(f"{element} {label}: run matches neither binned sum; invalid comparison")
            if element == "CORGPLATES" and divisor > 1:
                defect &= used == ["dt0"] and bool(np.array_equal(loss, base))
            elif "requested" not in used:
                sys.exit(f"{element} {label}: control ignores the requested interval")
        if element == "CORGPLATES":
            for divisor in (4, 10):
                line, table, bins = tabulated(wake, dt0 / divisor)
                loss = track(line, table)
                print(
                    f"  WAKE with the plate formula every dt0/{divisor} ({bins} bins, control): rms error "
                    f"vs unbinned pair sum={rms(loss - exact):.3f} keV"
                )
    print(
        f"comparison: native vs binned pair sum within {MODEL_TOL:g} keV; expected: DT sets the interval"
    )
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |

