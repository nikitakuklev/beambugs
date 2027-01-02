---
title: "SCT-07: Smooth IBS ignores the plane switches DO_X, DO_Y and DO_Z"
hide:
  - toc
---

# SCT-07 — Smooth IBS ignores the plane switches DO_X, DO_Y and DO_Z

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [random-method plane gates, ibs_tracking.c:525–535](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L525-L535)<br>[negative-rate aborts, ibs_tracking.c:500–505](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L500-L505)<br>[smooth update, ibs_tracking.c:559–562](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibs_tracking.c#L559-L562)<br>[GPU support check, gpu_stub.c:3179–3193](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_stub.c#L3179-L3193)<br>[GPU slice packing, gpu_stub.c:23282–23306](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_stub.c#L23282-L23306)<br>[GPU kernel, gpu_cuda_runtime.cu:21673–21705](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L21673-L21705)<br>[IBSCATTER parameters, track_data.c:2513–2516](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2513-L2516) |

With the smooth method (SMOOTH=1), an IBSCATTER element applies intrabeam-scattering growth to all three planes regardless of the plane switches DO_X, DO_Y, and DO_Z. By the documented parameter contract, setting all three switches to 0 leaves the beam unchanged (as with FACTOR=0), and enabling one switch modifies only that plane. In a closed ring of 16 identical bends and 256 particles, every switch combination reproduces the all-on output: horizontal variance grows by 1.707% and rms momentum deviation by 2.000%, where all-off is expected to give 0%.

Run `python SCT-07.py` with [_elegant.py](../helpers/_elegant.py) and [_ibs_ring.py](../helpers/_ibs_ring.py) in the same directory.

??? example "Reproducer: SCT-07.py"

    [Download SCT-07.py](SCT-07.py)

    ```python
    """SCT-07: Smooth IBS ignores the plane switches DO_X, DO_Y and DO_Z

    With the smooth method (SMOOTH=1), an IBSCATTER element applies intrabeam-scattering growth to all
    three planes regardless of the plane switches DO_X, DO_Y, and DO_Z. By the documented parameter
    contract, setting all three switches to 0 leaves the beam unchanged (as with FACTOR=0), and enabling
    one switch modifies only that plane. In a closed ring of 16 identical bends and 256 particles, every
    switch combination reproduces the all-on output: horizontal variance grows by 1.707% and rms
    momentum deviation by 2.000%, where all-off is expected to give 0%.

    The script tracks a 256-particle beam once around a ring of sixteen identical sector bends, with
    constant matched beta functions, ending in an IBSCATTER with the smooth method and a growth-rate
    factor that makes the largest applied change 2%. It compares the beam's variances and momentum
    spread with those of a run with FACTOR=0, for all planes switched off and for each plane alone. A
    disabled plane is expected to keep its FACTOR=0 spread, and an enabled plane to match its spread in
    the all-planes control run.
    """

    import sys

    import numpy as np
    from _elegant import modes, verdict
    from _ibs_ring import FACTOR, beam, spreads, track

    RTOL = 1e-12  # relative; serial runs agree exactly and MPI reductions differ at about 1e-16
    MEAN_DELTA = 1e-4


    def fmt(values):
        return "[" + ", ".join(f"{v:.10g}" for v in np.ravel(values)) + "]"


    def compare(label, observed, expected):
        bad = not np.allclose(observed, expected, rtol=RTOL, atol=0)
        print(f"{label}: observed={fmt(observed)} expected={fmt(expected)}")
        return bad


    def checked(spread, positive=False):
        """The spreads of a run; exits when they are not finite (and, for a reference, positive)."""
        if not np.all(np.isfinite(spread)) or (positive and not np.all(spread > 0)):
            sys.exit(f"invalid spreads {fmt(spread)}: the comparison is not valid")
        return spread


    columns = beam(MEAN_DELTA)
    defect = False
    print("spread ratios to the FACTOR=0 run: var(x), var(x'), var(y), var(y'), rms(p)")
    for mode in modes():
        reference = checked(spreads(track(mode, columns, 0.0)), positive=True)
        full = checked(spreads(track(mode, columns, FACTOR))) / reference
        # The control must show a visible update in x and in p, or the comparison is empty.
        if full[0] < 1.01 or full[4] < 1.01:
            sys.exit(f"{mode}: the all-planes update is not visible: the comparison is not valid")
        for label, planes in (
            ("all planes off", (0, 0, 0)),
            ("x only", (1, 0, 0)),
            ("y only", (0, 1, 0)),
            ("z only", (0, 0, 1)),
        ):
            observed = checked(spreads(track(mode, columns, FACTOR, planes))) / reference
            # The smooth update of a plane does not depend on the other planes' switches, so a plane
            # that is on changes its spread as in the all-planes run, and a plane that is off keeps
            # the FACTOR=0 value (ratio 1). Columns: x and x' follow DO_X, y and y' DO_Y, rms(p) DO_Z.
            on = np.array([planes[0], planes[0], planes[1], planes[1], planes[2]], dtype=bool)
            defect |= compare(f"{mode} {label}", observed, np.where(on, full, 1.0))
    print(f"comparison: rtol={RTOL:g}")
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

