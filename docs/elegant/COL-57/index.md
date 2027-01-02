---
title: "COL-57: One RF-stopped macroparticle corrupts RFCW longitudinal collective kicks"
hide:
  - toc
---

# COL-57 — One RF-stopped macroparticle corrupts RFCW longitudinal collective kicks

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">extreme-regime</span> [?](../../methodology.md#tags) |
| Source | [src/simple_rfca.c:1304–1324](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1304-L1324)<br>[1480–1500](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1480-L1500)<br>[1655–1694](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1655-L1694)<br>[src/simple_rfca.c:1706](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1706)<br>[src/lsc.c:468–528](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lsc.c#L468-L528)<br>[src/lsc.c:22–28](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lsc.c#L22-L28)<br>[src/wake.c:120–210](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/wake.c#L120-L210)<br>[doc/rfcw.tex:1–19](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfcw.tex#L1-L19) |

When an RFCW decelerates a macroparticle to rest, Elegant marks it lost but retains it in the particle array until the cavity ends, so longitudinal space-charge (LSC) and longitudinal-wake calls between RF kicks compute an infinite arrival time for it. Collective kicks then fail for the whole bunch: with LSC, every other particle gets NaN momentum and is lost with exit status 0; with a wake, tracking aborts on an infinite beam length. Without the stopped particle at the same charge per particle, the cavity transmits the bunch with finite kicks matching a causal pair sum. In a two-kick cavity at normalized momentum βγ = 20.00, one particle at βγ = 0.8000 removes all 64 others.

Run `python COL-57.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-57.py"

    [Download COL-57.py](COL-57.py)

    ```python
    """COL-57: One RF-stopped macroparticle corrupts RFCW longitudinal collective kicks

    When an RFCW decelerates a macroparticle to rest, Elegant marks it lost but retains it in the particle array until the cavity ends, so longitudinal space-charge (LSC) and longitudinal-wake calls between RF kicks compute an infinite arrival time for it. Collective kicks then fail for the whole bunch: with LSC, every other particle gets NaN momentum and is lost with exit status 0; with a wake, tracking aborts on an infinite beam length. Without the stopped particle at the same charge per particle, the cavity transmits the bunch with finite kicks matching a causal pair sum. In a two-kick cavity at normalized momentum βγ = 20.00, one particle at βγ = 0.8000 removes all 64 others.

    The script tracks 64 particles at βγ = 20 through a decelerating two-kick RFCW, with or without
    one slow particle 17 ps behind them that the first RF kick stops, with RF only, with LSC and with
    a longitudinal wake. The expected result for the 64 particles is the run without the slow
    particle at the same charge per particle. RF-only runs are the control, and the wake run without
    the slow particle is checked against a direct causal pair sum.
    """

    import sys

    import numpy as np
    from _elegant import RunFailure, particles, run, verdict

    N = 64  # particles of the bunch
    P_MAIN, P_SLOW = 20.0, 0.8  # beta gamma
    REST_EV = 510999.06  # SDDS constants.h: electron rest energy, eV
    MACRO = 1e-12  # C per particle
    W_FLAT = 1e14  # V/C: the wake table is flat at positive delays up to 150 ps
    WAKE_TOL = 0.01  # eV


    def beam(slow):
        """64 particles on a 0.35 mm circle, 1 ps apart from 20 ps; optionally a slow one at 100 ps."""
        i = np.arange(N)
        phase = 2 * np.pi * ((17 * i) % N) / N
        columns = {
            "x": 0.35e-3 * np.cos(phase),
            "y": 0.35e-3 * np.sin(phase),
            "t": (20 + i) * 1e-12,
            "p": np.full(N, P_MAIN),
        }
        if slow:
            columns = {k: np.r_[v, v[-1]] for k, v in columns.items()}
            columns["t"][-1], columns["p"][-1] = 100e-12, P_SLOW
        columns["particleID"] = np.arange(1, len(columns["x"]) + 1)
        return columns


    def wake_table():
        """W = W_FLAT for 0 < tau <= 150 ps, falling linearly to 0 at 200 ps; W(0) = W_FLAT/2."""
        tau = 0.1e-12 * np.arange(2001)
        w = W_FLAT * np.clip((200e-12 - tau) / 50e-12, 0, 1)
        w[0] *= 0.5
        rows = "".join(f"{a!r} {b!r}\n" for a, b in zip(tau.tolist(), w.tolist(), strict=True))
        return (
            "SDDS1\n&column name=t, units=s, type=double &end\n"
            "&column name=W, units=V/C, type=double &end\n"
            "&data mode=ascii, no_row_counts=1 &end\n" + rows
        )


    def track(collective, slow):
        """(exit status, survivors' p by ID or None, loss table, log) of one serial run."""
        columns = beam(slow)
        extra = {
            "rf": "",
            "lsc": ",LSC=1,LSC_BINS=256",
            "wake": ',ZWAKEFILE="wake.sdds",TCOLUMN="t",WZCOLUMN="W"',
        }
        # Two kicks of 300 kV at the decelerating crest; the reference momentum stays at 20 m c.
        lattice = (
            f"Q: CHARGE,TOTAL={len(columns['x']) * MACRO!r}\n"
            "CAV: RFCW,L=0.02,CELL_LENGTH=0.02,VOLT=6e5,PHASE=270,FREQ=1e6,N_KICKS=2,CHANGE_P0=0,"
            f"T_REFERENCE=0{extra[collective]}\n"
            "BL: LINE=(Q,CAV)\n"
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P_MAIN!r},output=out.sdds,"
            "losses=loss.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n&sdds_beam input=beam.sdds &end\n&track &end\n"
        )
        files = {"lattice.lte": lattice, "run.ele": commands, "wake.sdds": wake_table()}
        try:
            result = run(files, "serial", {"beam.sdds": columns}, outputs=("out.sdds", "loss.sdds"))
        except RunFailure as failure:
            return failure.status, None, None, failure.log
        out = particles(result["out.sdds"])
        loss = result["loss.sdds"]
        lost = {"id": np.asarray(loss[0, "particleID"]), "p": np.asarray(loss[0, "p"])}
        return 0, out, lost, result["log"]


    def energy(p):
        return REST_EV * np.hypot(1, p)


    def summary(label, status, out, lost, log):
        if status:
            message = [line.strip() for line in log.splitlines() if "length is" in line]
            print(f"{label}: exit {status}; {message[0] if message else ''}")
            return
        nan = int(np.count_nonzero(np.isnan(lost["p"])))
        stopped = lost["id"][lost["p"] == 0].tolist()
        binned = [
            line.split("*** Warning: ")[-1].strip()
            for line in log.splitlines()
            if "were binned" in line
        ]
        print(
            f"{label}: exit 0, survivors={len(out['p'])} of {N}, lost with p=0: IDs {stopped}, "
            f"lost with NaN p: {nan}" + (f"; warnings: {' / '.join(binned)}" if binned else "")
        )


    results = {}
    for collective in ("rf", "lsc", "wake"):
        for slow in (False, True):
            results[collective, slow] = track(collective, slow)
            label = f"{collective.upper()}{'' if collective == 'rf' else ' with RF'}, " + (
                "slow particle present" if slow else "slow particle omitted (expected)"
            )
            summary(label, *results[collective, slow])

    # Controls: without the slow particle every run keeps the 64 particles; RF-only transport of the
    # 64 is unchanged by the slow particle, which the first kick stops (gamma 1.281 - 0.587 < 1).
    for collective in ("rf", "lsc", "wake"):
        status, out, _, _ = results[collective, False]
        if status or len(out["p"]) != N:
            sys.exit(f"{collective}: the run without the slow particle failed; invalid comparison")
    status, out, lost, _ = results["rf", True]
    if (
        status
        or not np.array_equal(out["p"], results["rf", False][1]["p"])
        or lost["id"].tolist() != [N + 1]
    ):
        sys.exit("RF only: the slow particle changed the other particles or was not stopped")
    print("RF only: the 64 particles agree exactly with and without the slow particle (control)")

    # Independent check of the expected wake run: relative to RF only, particle j (1-based, in time
    # order) loses (Q/N)[W(0) + (j - 1) W_FLAT] = 100 (j - 1/2) eV, the causal pair sum.
    j = np.arange(1, N + 1)
    expected = -MACRO * W_FLAT * (j - 0.5)
    observed = energy(results["wake", False][1]["p"]) - energy(results["rf", False][1]["p"])
    print(
        f"wake without the slow particle minus RF only: first/last particle {observed[0]:.6f}/"
        f"{observed[-1]:.6f} eV, pair sum {expected[0]:.1f}/{expected[-1]:.1f} eV, "
        f"max |difference|={np.abs(observed - expected).max():.3g} eV"
    )
    if np.abs(observed - expected).max() > WAKE_TOL:
        sys.exit("wake: the run without the slow particle misses the pair sum; invalid comparison")
    lsc_effect = energy(results["lsc", False][1]["p"]) - energy(results["rf", False][1]["p"])
    print(
        f"LSC without the slow particle minus RF only: first/last particle {lsc_effect[0]:.3f}/"
        f"{lsc_effect[-1]:.3f} eV (finite)"
    )

    status, out, lost, _ = results["lsc", True]
    lsc_defect = status == 0 and len(out["p"]) == 0 and np.count_nonzero(np.isnan(lost["p"])) == N
    wake_defect = results["wake", True][0] != 0
    verdict(lsc_defect and wake_defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |

