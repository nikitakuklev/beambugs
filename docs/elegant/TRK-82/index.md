---
title: "TRK-82: Matrix-method RFCA/RFCW with Q evaluates the fill factor L/(2βc) late under the default PHASE_AT_CENTER=1"
hide:
  - toc
---

# TRK-82 — Matrix-method RFCA/RFCW with Q evaluates the fill factor L/(2βc) late under the default PHASE_AT_CENTER=1

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/simple_rfca.c:1043–1044](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1043-L1044)<br>[src/simple_rfca.c:1037–1038](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1037-L1038)<br>[1098–1101](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1098-L1101)<br>[src/simple_rfca.c:1559–1564](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1559-L1564)<br>[src/simple_rfca.c:1264–1270](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1264-L1270)<br>[src/simple_rfca.c:1040–1042](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1040-L1042)<br>[src/simple_rfca.c:1918–1925](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1918-L1925)<br>[doc/rfca.tex:185–192](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L185-L192)<br>[250–254](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L250-L254) |

For an RFCA or RFCW with nonzero quality factor Q under default PHASE_AT_CENTER=1, matrix tracking (N_KICKS=0) sets reference time t₀ at cavity center but computes fill time dt = t−t₀ from entrance time t, clamping negative values to zero. The fill factor lags by half-cavity transit L/(2βc), with length L, speed βc, and light speed c. In a 0.75 m, 1 GHz, 1 MV cavity (Q=20 000, PHASE=90, momentum p=2000 mₑc, lag 1.251 ns), a particle reaching center 1 RF period after t₀ gains 0 versus 0.01772 of peak voltage; at 2, 10, and 100 periods gains are 0.01534, 0.05239, and 0.1748 versus 0.02506, 0.05601, and 0.1759. Kick tracking (N_KICKS=1) and PHASE_AT_CENTER=0 follow the unlagged law.

Run `python TRK-82.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-82.py"

    [Download TRK-82.py](TRK-82.py)

    ```python
    """TRK-82: Matrix-method RFCA/RFCW with Q evaluates the fill factor L/(2βc) late under the default PHASE_AT_CENTER=1

    For an RFCA or RFCW with nonzero quality factor Q under default PHASE_AT_CENTER=1, matrix tracking (N_KICKS=0) sets reference time t₀ at cavity center but computes fill time dt = t−t₀ from entrance time t, clamping negative values to zero. The fill factor lags by half-cavity transit L/(2βc), with length L, speed βc, and light speed c. In a 0.75 m, 1 GHz, 1 MV cavity (Q=20 000, PHASE=90, momentum p=2000 mₑc, lag 1.251 ns), a particle reaching center 1 RF period after t₀ gains 0 versus 0.01772 of peak voltage; at 2, 10, and 100 periods gains are 0.01534, 0.05239, and 0.1748 versus 0.02506, 0.05601, and 0.1759. Kick tracking (N_KICKS=1) and PHASE_AT_CENTER=0 follow the unlagged law.

    The script tracks electrons at p = 2000 mₑc timed to reach the cavity reference point at 1, 2, 10, 100, and 3183 RF periods after T_REFERENCE = 0 through a 0.75 m, 1 GHz, 1 MV RFCA or RFCW with Q = 20 000, and also tests automatic fiducialization (FIDUCIAL = "first"). It compares N_KICKS = 0 under default PHASE_AT_CENTER = 1 against Elegant's unlagged fill factor √(1 − exp(−ωt/Q)) and prints the L/(2βc)-lagged prediction alongside it. Controls are N_KICKS = 1 under PHASE_AT_CENTER = 1 and N_KICKS = 0 under PHASE_AT_CENTER = 0, both of which match the unlagged fill factor.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    # SDDS constants.h, as Elegant uses them.
    C, ME_MEV = 299792458.0, 0.51099906
    LENGTH, FREQ, VOLT, Q, P0 = 0.75, 1e9, 1e6, 2e4, 2000.0  # m, Hz, V, -, m_e c
    OMEGA = 2.0 * math.pi * FREQ
    PERIODS = np.array([1, 2, 10, 100, 3183], dtype=float)
    TOL = 1e-5  # fractional gain tolerance


    def track_fill(
        mode: str, elem: str, kicks: int, pac: int, *, auto_fiducial: bool = False
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return (observed fractional gain/V, elapsed times at reference point in s)."""
        beta = P0 / math.hypot(P0, 1.0)
        lag = LENGTH / (2.0 * beta * C)
        extra = ",CELL_LENGTH=0.05,ZWAKE=0,TRWAKE=0" if elem == "RFCW" else ""
        if auto_fiducial:
            t_ref_pts = np.array([0.0, 1.0, 2.0, 10.0, 100.0]) / FREQ
            t_in = t_ref_pts.copy()
            fid_str = ',FIDUCIAL="first"'
        else:
            t_ref_pts = PERIODS / FREQ
            t_in = t_ref_pts - (lag if pac == 1 else 0.0)
            fid_str = ",T_REFERENCE=0"
        lat = (
            f"R: {elem},L={LENGTH!r},VOLT={VOLT!r},FREQ={FREQ!r},Q={Q!r},PHASE=90,"
            f"N_KICKS={kicks},PHASE_AT_CENTER={pac},END1_FOCUS=0,END2_FOCUS=0,"
            f"CHANGE_P0=0{fid_str}{extra}\n"
            "BL: LINE=(R)\n"
        )
        ele = (
            f"&run_setup lattice=lat.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,default_order=1 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"t": t_in, "p": np.full(len(t_in), P0), "particleID": np.arange(1, len(t_in) + 1)}
        out = particles(run({"lat.lte": lat, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != len(t_in):
            raise SystemExit(f"{mode} {elem}: particles lost")
        gain_frac = (np.hypot(out["p"], 1.0) - math.hypot(P0, 1.0)) * ME_MEV * 1e6 / VOLT
        return gain_frac, t_ref_pts


    def main() -> None:
        defect = False
        beta = P0 / math.hypot(P0, 1.0)
        lag = LENGTH / (2.0 * beta * C)
        exp_unlagged = np.sqrt(1.0 - np.exp(-OMEGA * (PERIODS / FREQ) / Q))
        exp_lagged = np.sqrt(1.0 - np.exp(-OMEGA * np.maximum(PERIODS / FREQ - lag, 0.0) / Q))

        for mode in modes():
            # Controls: N_KICKS=1 with PAC=1, and N_KICKS=0 with PAC=0.
            for label, kicks, pac in (
                ("control N_KICKS=1, PAC=1", 1, 1),
                ("control N_KICKS=0, PAC=0", 0, 0),
            ):
                obs_c, _ = track_fill(mode, "RFCA", kicks, pac)
                max_err = float(np.max(np.abs(obs_c - exp_unlagged)))
                print(
                    f"{mode} {label}: observed={np.array2string(obs_c, precision=6)} "
                    f"expected={np.array2string(exp_unlagged, precision=6)} (max_err={max_err:.2e})"
                )
                if max_err > TOL:
                    raise SystemExit(f"{mode} {label} disagrees with unlagged fill law by {max_err}")

            # Defect cases: RFCA and RFCW, N_KICKS=0, PHASE_AT_CENTER=1 (explicit T_REFERENCE=0).
            for elem in ("RFCA", "RFCW"):
                obs, _ = track_fill(mode, elem, kicks=0, pac=1)
                for n_per, o_v, e_v, l_v in zip(PERIODS, obs, exp_unlagged, exp_lagged, strict=True):
                    print(
                        f"{mode} {elem} N_KICKS=0 PAC=1, {int(n_per):4d} periods: "
                        f"observed={o_v:.6f} expected(unlagged)={e_v:.6f}; lagged({lag * 1e9:.4f} ns)={l_v:.6f}"
                    )
                if float(np.max(np.abs(obs - exp_unlagged))) > TOL:
                    defect = True

            # Automatic fiducialization check (FIDUCIAL="first"): N_KICKS=1 control vs N_KICKS=0.
            obs_a1, t_a = track_fill(mode, "RFCA", kicks=1, pac=1, auto_fiducial=True)
            exp_a = np.sqrt(1.0 - np.exp(-OMEGA * t_a / Q))
            if float(np.max(np.abs(obs_a1 - exp_a))) > TOL:
                raise SystemExit(f"{mode} auto-fiducial N_KICKS=1 control failed")
            obs_a0, _ = track_fill(mode, "RFCA", kicks=0, pac=1, auto_fiducial=True)
            print(
                f"{mode} RFCA auto-fiducial (FIDUCIAL=first): "
                f"N_KICKS=0={np.array2string(obs_a0, precision=6)} "
                f"N_KICKS=1(expected)={np.array2string(obs_a1, precision=6)}"
            )
            if float(np.max(np.abs(obs_a0 - obs_a1))) > TOL:
                defect = True

        print(f"comparison: half-cavity lag L/(2*beta*c) = {lag * 1e9:.6f} ns; tolerance {TOL:g}")
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

