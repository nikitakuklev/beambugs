---
title: "COL-54: fast_orbit_feedback's correctable and uncorrectable rms do not add in quadrature to the BPM rms when monitor weights differ"
hide:
  - toc
---

# COL-54 — fast_orbit_feedback's correctable and uncorrectable rms do not add in quadrature to the BPM rms when monitor weights differ

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-28 on Elegant commit [`5643c5b`](https://github.com/rtsoliday/elegant/commit/5643c5b1344e), committed 2026-11-16 |
| Source | [src/fast_orbit_feedback.c:2097–2108](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L2097-L2108)<br>[src/fast_orbit_feedback.c:2110–2112](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L2110-L2112)<br>[src/fast_orbit_feedback.c:651](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L651)<br>[src/fast_orbit_feedback.c:701](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L701)<br>[src/fast_orbit_feedback.c:576–610](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/fast_orbit_feedback.c#L576-L610)<br>[src/track_data.c:661](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/src/track_data.c#L661)<br>[doc/elegant.tex:3796–3799](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L3796-L3799)<br>[doc/elegant.tex:3594–3603](https://github.com/rtsoliday/elegant/blob/5643c5b1344e035aaab0967daf4b5600f0a73b81/doc/elegant.tex#L3594-L3603) |

With unequal monitor weights, `fast_orbit_feedback` splits the orbit into its correctable and uncorrectable rms parts in the weighted monitor space but reports the unweighted BPM rms, so the two parts no longer add in quadrature to the rms column as the manual states. In a 16-monitor ring with a quarter of the monitors at weight 0.5, they reconstruct 21.08 µm instead of the reported 23.39 µm horizontally (−9.861%) and 11.31 µm instead of 13.66 µm vertically (−17.19%), exactly the rms of the weighted readings. Equal weights, all 1 or all 0.5, satisfy the identity, and the reported rms equals that of the readings.

Run `python COL-54.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-54.py"

    [Download COL-54.py](COL-54.py)

    ```python
    """COL-54: fast_orbit_feedback's correctable and uncorrectable rms do not add in quadrature to the BPM rms when monitor weights differ

    With unequal monitor weights, `fast_orbit_feedback` splits the orbit into its correctable and uncorrectable rms parts in the weighted monitor space but reports the unweighted BPM rms, so the two parts no longer add in quadrature to the rms column as the manual states. In a 16-monitor ring with a quarter of the monitors at weight 0.5, they reconstruct 21.08 µm instead of the reported 23.39 µm horizontally (−9.861%) and 11.31 µm instead of 13.66 µm vertically (−17.19%), exactly the rms of the weighted readings. Equal weights, all 1 or all 0.5, satisfy the identity, and the reported rms equals that of the readings.

    The script tracks one on-axis electron for one feedback iteration, with zero gains, around a
    3 GeV ring of 16 monitors and 4 correctors per plane. Each monitor's setpoint fixes its reading
    at minus the setpoint, so the reported rms is known exactly. For equal weights (all 1, all 0.5)
    the two parts reconstruct it; with a quarter of the monitors at weight 0.5 they instead
    reconstruct the rms of the weighted readings.
    """

    import math
    import sys

    import numpy as np
    from _elegant import particles, run, verdict

    CELLS = 8
    MONITORS = 2 * CELLS
    # Deterministic readings in micrometres, one per monitor around the ring.
    PHASE = 2 * np.pi * np.arange(MONITORS) / MONITORS
    READINGS = {
        "x": 30 * np.cos(2 * PHASE) + 12 * np.sin(5 * PHASE) + 5,
        "y": 18 * np.sin(3 * PHASE) + 7 * np.cos(PHASE),
    }
    RTOL = 1e-10


    def lattice(weights):
        """FODO ring; monitor i reads x - XSETPOINT, so a particle on axis reads minus the setpoint."""
        lines = [
            "QF: QUAD,L=0.3,K1=0.8",
            "QD: QUAD,L=0.3,K1=-0.8",
            "D: DRIF,L=1",
            f"B: SBEN,L=2,ANGLE={math.pi / CELLS!r}",
        ]
        cells = []
        for cell in range(CELLS):
            items = []
            if cell % 2 == 0:
                lines += [f"HC{cell}: HKICK", f"VC{cell}: VKICK"]
                items += [f"HC{cell}", f"VC{cell}"]
            for half, quad in enumerate(("QF", "QD")):
                i = 2 * cell + half
                setpoint = {plane: -float(READINGS[plane][i]) * 1e-6 for plane in "xy"}
                lines.append(
                    f"M{i}: MONI,WEIGHT={float(weights[i])!r},"
                    f"XSETPOINT={setpoint['x']!r},YSETPOINT={setpoint['y']!r}"
                )
                items += [quad, f"M{i}", "D", "B", "D"]
            lines.append(f"CELL{cell}: LINE=({','.join(items)})")
            cells.append(f"CELL{cell}")
        lines.append(f"RING: LINE=({','.join(cells)})")
        return "\n".join(lines) + "\n"


    def split(weights):
        """(reported rms, correctable, uncorrectable) per plane, in micrometres."""
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            "&run_setup lattice=ring.lte,use_beamline=RING,p_central_mev=3000,default_order=1 &end\n"
            "&run_control n_steps=1 &end\n"
            "&twiss_output matched=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&fast_orbit_feedback fixed_length_matrix=1,passes_between_updates=1,"
            "steering_Kp=0,steering_Ki=0,steering_Kd=0,output=fofb.sdds &end\n"
        )
        result = run(
            {"ring.lte": lattice(weights), "run.ele": commands},
            "serial",
            {"beam.sdds": {"p": np.array([3000 / 0.51099906]), "particleID": np.array([1])}},
            outputs=("fofb.sdds",),
        )
        table = particles(result["fofb.sdds"])
        out = {}
        for plane in "xy":
            values = [
                table[f"{plane}{name}"] for name in ("BpmRms", "RmsCorrectable", "RmsUncorrectable")
            ]
            if any(len(v) != 1 or not np.isfinite(v[0]) for v in values):
                sys.exit("expected one finite feedback row")
            out[plane] = [float(v[0]) * 1e6 for v in values]
        return out


    def rms(values):
        return float(np.sqrt(np.mean(np.square(values))))


    defect = True
    unequal = np.where(np.arange(MONITORS) % 4 == 1, 0.5, 1.0)
    for label, weights in (
        ("all weights 1", np.ones(MONITORS)),
        ("all weights 0.5", np.full(MONITORS, 0.5)),
        ("weight 0.5 at every fourth monitor", unequal),
    ):
        result = split(weights)
        for plane in "xy":
            reported, correctable, uncorrectable = result[plane]
            # The monitor rms is that of the readings, which equal minus the setpoints.
            if not math.isclose(reported, rms(READINGS[plane]), rel_tol=RTOL):
                sys.exit(f"{label} {plane}: the reported rms is not that of the set readings")
            quadrature = math.hypot(correctable, uncorrectable)
            weighted = rms(weights * READINGS[plane])
            print(
                f"serial {label}, {plane}: reported rms={reported:.6f} um, correctable={correctable:.6f} um, "
                f"uncorrectable={uncorrectable:.6f} um, quadrature sum={quadrature:.6f} um "
                f"expected={reported:.6f} um (manual: the parts add in quadrature to the rms); "
                f"rms of weighted readings={weighted:.6f} um; error={quadrature / reported - 1:+.4%}"
            )
            closes = math.isclose(quadrature, reported, rel_tol=RTOL)
            if weights is not unequal:
                if not closes:
                    sys.exit(f"{label} {plane}: the equal-weight control fails")
                continue
            # Cause: the parts decompose the weighted readings, the rms column the raw ones.
            if not math.isclose(quadrature, weighted, rel_tol=RTOL):
                sys.exit(f"{label} {plane}: the parts follow neither rms")
            defect &= not closes
    print(f"comparison: relative tolerance {RTOL:g}")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | max | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial |

