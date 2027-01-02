---
title: "TRK-35: CSBEND with EXPAND_HAMILTONIAN=1 leaves the curvature term out of the path length"
hide:
  - toc
---

# TRK-35 — CSBEND with EXPAND_HAMILTONIAN=1 leaves the curvature term out of the path length

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`integrate_csbend_ordn_expanded`, csbend.c:2359–2367](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L2359-L2367)<br>[csbend.c:2453](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L2453)<br>[CUDA kernel, gpu_cuda_runtime.cu:13555](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L13555)<br>[parameter table, track_data.c:1978](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1978) |

A CSBEND with EXPAND_HAMILTONIAN=1 accumulates the path length without the leading curvature term hx, where h is the curvature and x the horizontal offset, so the bend body adds no first-order path dependence on x, the slope x′ or the momentum deviation δ. For a 1.2 m, 0.13 rad sector bend, the path-length matrix elements R51, R52 and R56 are 9.992×10⁻¹¹, 7.772×10⁻¹¹ m and −1.835×10⁻⁸ m instead of the linear sector-bend values 0.1296, 0.07789 m and 3.377×10⁻³ m, which the exact Hamiltonian reproduces. The dispersion R16 = 0.07789 m is kept, so a ring of such bends loses the bend contribution to momentum compaction.

Run `python TRK-35.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-35.py"

    [Download TRK-35.py](TRK-35.py)

    ```python
    """TRK-35: CSBEND with EXPAND_HAMILTONIAN=1 leaves the curvature term out of the path length

    A CSBEND with EXPAND_HAMILTONIAN=1 accumulates the path length without the leading curvature term
    hx, where h is the curvature and x the horizontal offset, so the bend body adds no first-order path
    dependence on x, the slope x′ or the momentum deviation δ. For a 1.2 m, 0.13 rad sector bend, the
    path-length matrix elements R51, R52 and R56 are 9.992×10⁻¹¹, 7.772×10⁻¹¹ m and −1.835×10⁻⁸ m
    instead of the linear sector-bend values 0.1296, 0.07789 m and 3.377×10⁻³ m, which the exact
    Hamiltonian reproduces. The dispersion R16 = 0.07789 m is kept, so a ring of such bends loses the
    bend contribution to momentum compaction.

    The script tracks a reference electron and pairs of electrons offset by ±10⁻⁵ in x, x′ and δ
    through a sector CSBEND without edges or radiation, for the exact and the expanded Hamiltonian, and
    forms the path-length row R51, R52, R56 and the dispersion R16 by central differences. It compares
    them with the linear sector-bend transfer matrix; the exact-Hamiltonian run is the control.
    """

    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    C = 299792458.0  # speed of light (m/s)
    P0 = 6000.0  # reference momentum in m_e c
    LENGTH, ANGLE, SLICES = 1.2, 0.13, 128
    STEP = 1e-5
    # The exact-Hamiltonian row agrees with the linear matrix to about 1.4e-10; second-order terms of a
    # central difference with step 1e-5 are below 1e-10.
    TOL = 1e-8


    def fmt(values):
        return "[" + ", ".join(f"{v:.12g}" for v in np.atleast_1d(values)) + "]"


    def response(mode, expand):
        """(R51, R52, R56, R16) by central differences in x, xp and delta."""
        lattice = (
            f"B: CSBEND,L={LENGTH!r},ANGLE={ANGLE!r},N_SLICES={SLICES},INTEGRATION_ORDER=6,"
            f"EXPAND_HAMILTONIAN={expand},EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,SYNCH_RAD=0,ISR=0\n"
            "BL: LINE=(B)\n"
        )
        commands = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        # Rows: reference, +x, -x, +xp, -xp, +delta, -delta (two copies so every MPI worker tracks some).
        offsets = np.zeros((7, 3))
        for j in range(3):
            offsets[1 + 2 * j, j], offsets[2 + 2 * j, j] = STEP, -STEP
        offsets = np.vstack([offsets, offsets])
        beam = {
            "x": offsets[:, 0],
            "xp": offsets[:, 1],
            "p": P0 * (1 + offsets[:, 2]),
            "particleID": np.arange(1, len(offsets) + 1),
        }
        files = {"lattice.lte": lattice, "run.ele": commands}
        out = particles(run(files, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != len(offsets):
            sys.exit(f"{mode}: particles were lost")
        # Elegant writes the arrival time t = path/(beta c); convert back with each particle's speed.
        path = out["t"] * C * out["p"] / np.sqrt(1 + out["p"] ** 2)
        x = out["x"]
        rows = [(path[1 + 2 * j] - path[2 + 2 * j]) / (2 * STEP) for j in range(3)]
        r16 = (x[5] - x[6]) / (2 * STEP)
        return np.array([*rows, r16])


    # Linear sector bend of radius rho and angle theta: x(s) = R11 x0 + R12 x0' + rho(1 - cos(s/rho)) delta,
    # and the physical path grows at d(path)/ds = 1 + x/rho to first order, so
    # R51 = sin(theta), R52 = rho (1 - cos(theta)), R56 = rho (theta - sin(theta)), R16 = rho (1 - cos(theta)).
    rho = LENGTH / ANGLE
    expected = np.array(
        [
            np.sin(ANGLE),
            rho * (1 - np.cos(ANGLE)),
            rho * (ANGLE - np.sin(ANGLE)),
            rho * (1 - np.cos(ANGLE)),
        ]
    )

    defect = []
    print(
        f"columns: R51, R52, R56 (m), R16 (m); L={LENGTH} m, ANGLE={ANGLE} rad, {SLICES} slices, order 6"
    )
    for mode in modes():
        exact = response(mode, 0)
        print(
            f"{mode} exact Hamiltonian (control): observed={fmt(exact)} expected={fmt(expected)}"
            f" max|diff|={np.max(np.abs(exact - expected)):.3g}"
        )
        if np.max(np.abs(exact - expected)) > TOL:
            sys.exit("The exact-Hamiltonian control disagrees with the linear matrix: invalid.")
        expanded = response(mode, 1)
        print(
            f"{mode} EXPAND_HAMILTONIAN=1: observed={fmt(expanded)} expected={fmt(expected)}"
            f" max|diff|={np.max(np.abs(expanded - expected)):.3g}"
        )
        if abs(expanded[3] - expected[3]) > TOL:
            sys.exit("The expanded Hamiltonian loses the dispersion too: the cause differs.")
        defect.append(bool(np.max(np.abs(expanded[:3] - expected[:3])) > TOL))
    print(f"comparison: abs tolerance {TOL:g}")
    verdict(any(defect))

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

