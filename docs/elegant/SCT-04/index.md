---
title: "SCT-04: MATTER and material SCRAPER collision slices omit incoming transverse drift"
hide:
  - toc
---

# SCT-04 — MATTER and material SCRAPER collision slices omit incoming transverse drift

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [single-scattering selection, matter.c:107](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L107)<br>[collision slice, matter.c:224–232](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L224-L232)<br>[no-collision slice, matter.c:233–237](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L233-L237)<br>[multiple-scattering branch, matter.c:189–193](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/matter.c#L189-L193)<br>[material SCRAPER dispatch, limit_amplitudes.c:688–727](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/limit_amplitudes.c#L688-L727)<br>[GPU collision slice, gpu_ports_device.h:2624–2625](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_ports_device.h#L2624-L2625)<br>[slice model, matter.tex:21–37](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/matter.tex#L21-L37)<br>[MATTER parameters, track_data.c:2138–2139](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2138-L2139) |

When MATTER or a finite-length material SCRAPER uses single scattering, each slice containing a collision omits the transverse drift from the slope entering that slice. This branch runs for thin targets and, unless FORCE_MCS=1, at any thickness with NUCLEAR_BREMSSTRAHLUNG=1 or ELECTRON_RECOIL=1. Geometric transport across a slice adds the incoming slope times the slice length to the displacement from the scattering kick. In a one-slice, 0.01 m helium target, shifting the incoming horizontal and vertical slopes by 0.002 and −0.003 leaves all scattered electrons' exit positions unchanged, instead of shifting them by 20.00 µm and −30.00 µm; unscattered electrons drift correctly.

Run `python SCT-04.py` with [_elegant.py](../helpers/_elegant.py) and [_matter.py](../helpers/_matter.py) in the same directory.

??? example "Reproducer: SCT-04.py"

    [Download SCT-04.py](SCT-04.py)

    ```python
    """SCT-04: MATTER and material SCRAPER collision slices omit incoming transverse drift

    When MATTER or a finite-length material SCRAPER uses single scattering, each slice containing a
    collision omits the transverse drift from the slope entering that slice. This branch runs for thin
    targets and, unless FORCE_MCS=1, at any thickness with NUCLEAR_BREMSSTRAHLUNG=1 or
    ELECTRON_RECOIL=1. Geometric transport across a slice adds the incoming slope times the slice
    length to the displacement from the scattering kick. In a one-slice, 0.01 m helium target, shifting
    the incoming horizontal and vertical slopes by 0.002 and −0.003 leaves all scattered electrons'
    exit positions unchanged, instead of shifting them by 20.00 µm and −30.00 µm; unscattered electrons
    drift correctly.

    The script tracks 2400 electrons through the target twice with the same random seed, once on axis
    and once with the incoming slopes shifted, so that both runs draw identical collisions and kicks. It
    compares the shift of the exit positions with the geometric requirement L·(a, b), separately for the
    electrons that scattered and for those that did not; the unscattered electrons serve as the control.
    """

    import sys

    import numpy as np
    from _elegant import modes, verdict
    from _matter import LENGTH, beam, track

    COUNT, SEED = 2400, 56731
    SHIFT = np.array([0.002, -0.003])  # incoming slope shift (xp, yp)
    # One slice (PLIMIT above the mean 0.3 collisions per electron); no energy loss.
    ELEMENT = f"L={LENGTH!r},PLIMIT=0.5,ENERGY_DECAY=0,NUCLEAR_BREMSSTRAHLUNG=0,ELECTRON_RECOIL=0"
    ATOL = 1e-18  # m; positions are about 1e-5 m, so this is about 1e-13 relative


    def fmt(values):
        return "[" + ", ".join(f"{v:.10g}" for v in np.ravel(values)) + "]"


    def compare(label, observed, expected):
        bad = not np.allclose(observed, expected, rtol=0, atol=ATOL)
        print(f"{label}: observed={fmt(observed)} expected={fmt(expected)}")
        return bad


    defect = False
    print(
        "exit-position shift in m, as (x min, x max, y min, y max) over electrons, for shifted slopes"
    )
    for mode in modes():
        zero = track(mode, ELEMENT, SEED, beam(COUNT))
        sloped = track(mode, ELEMENT, SEED, beam(COUNT, *SHIFT))
        # The same seed gives the same collisions and kicks in both runs, so the outgoing slopes differ
        # by exactly the incoming shift. Otherwise the electrons cannot be paired.
        kick = np.column_stack([sloped["xp"] - SHIFT[0], sloped["yp"] - SHIFT[1]])
        if not np.allclose(kick, np.column_stack([zero["xp"], zero["yp"]]), rtol=0, atol=1e-17):
            sys.exit(f"{mode}: the paired runs drew different kicks")
        scattered = (zero["xp"] != 0) | (zero["yp"] != 0)
        if not 0 < scattered.sum() < COUNT:
            sys.exit(f"{mode}: need both scattered and unscattered electrons")
        shift = np.column_stack([sloped["x"] - zero["x"], sloped["y"] - zero["y"]])
        # A kick at depth z of a slice of length L gives x_out = x_in + z a + (L - z)(a + k)
        # = x_in + L a + (L - z) k, so the incoming slope a adds L a whatever z and k are.
        expected = LENGTH * SHIFT
        for name, rows in (("unscattered control", ~scattered), ("scattered", scattered)):
            label = f"{mode} {name} ({rows.sum()} electrons)"
            observed = np.ravel([shift[rows].min(axis=0), shift[rows].max(axis=0)], order="F")
            bad = compare(label, observed, np.repeat(expected, 2))
            if name == "unscattered control" and bad:
                sys.exit(f"{mode}: the unscattered control disagrees: the comparison is not valid")
            defect |= bad
    print(f"comparison: atol={ATOL:g} m")
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source reading, not executed for this claim |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-15</span> | 2026.4.0 (`d177ff5347c7`), source with SDDS 3fa650ee9a1c, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | high | <span class="bb-nowrap">2026-10-25</span> | master (`75a2e1a1a58b`), source with SDDS a60b9bbed7cc, CPU, serial and 3-rank Pelegant |

