---
title: "TRK-109: Exact correctors skip radiation for the last particle in the array"
hide:
  - toc
---

# TRK-109 — Exact correctors skip radiation for the last particle in the array

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`i_top` setup and loop, src/exactCorrector.c:219–229](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L219-L229)<br>[radiation call and return, src/exactCorrector.c:303–306](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/exactCorrector.c#L303-L306)<br>[`addCorrectorRadiationKick`, src/csbend.c:6969](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L6969)<br>[early return, src/csbend.c:6989–6990](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L6989-L6990)<br>[particle loop, src/csbend.c:7060–7080](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L7060-L7080)<br>[matrix correctors, src/do_tracking.c:3193–3210](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/do_tracking.c#L3193-L3210)<br>[`determineRadiationMatrix1`, src/analyze.c:2324](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/analyze.c#L2324)<br>[`EHKICK`, doc/ehkick.tex:5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ehkick.tex#L5)<br>[`EVKICK`, doc/evkick.tex:5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/evkick.tex#L5)<br>[`EKICKER`, doc/ekicker.tex:5](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ekicker.tex#L5)<br>[parameter tables, src/track_data.c:3559–3560](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3559-L3560)<br>[src/track_data.c:3580–3581](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3580-L3581)<br>[src/track_data.c:3603–3604](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3603-L3604) |

With `SYNCH_RAD=1`, `EHKICK`, `EVKICK` and `EKICKER` pass the zero-based index of the last surviving particle where the radiation routine expects a particle count. A single-particle run therefore receives zero radiation, a serial multi-particle run skips its final surviving particle, and a parallel run skips the final surviving particle on every worker rank. For a 0.5000 m corrector with total kick 0.01500 rad at reference momentum p₀ = 20000 mₑc, theory and an equivalent `HKICK` give fractional momentum loss Δδ = −6.763×10⁻⁶ for every electron. All three exact correctors give Δδ = 0 for 1 electron, skip 1 of 12 in serial, and skip 2 of 12 across two MPI workers.

Run `python TRK-109.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-109.py"

    [Download TRK-109.py](TRK-109.py)

    ```python
    """TRK-109: Exact correctors skip radiation for the last particle in the array

    With `SYNCH_RAD=1`, `EHKICK`, `EVKICK` and `EKICKER` pass the zero-based index of the last
    surviving particle where the radiation routine expects a particle count. A single-particle run
    therefore receives zero radiation, a serial multi-particle run skips its final surviving particle,
    and a parallel run skips the final surviving particle on every worker rank. For a 0.5000 m
    corrector with total kick 0.01500 rad at reference momentum p₀ = 20000 mₑc, theory and an
    equivalent `HKICK` give fractional momentum loss Δδ = −6.763×10⁻⁶ for every electron. All three
    exact correctors give Δδ = 0 for 1 electron, skip 1 of 12 in serial, and skip 2 of 12 across two
    MPI workers.

    The script tracks 1 particle (serial) and 12 identical on-axis electrons (serial and, with
    `--mpi`, 3-rank Pelegant) through 0.5 m `EHKICK`, `EVKICK` and `EKICKER` elements with total kick
    0.015 rad and `SYNCH_RAD = 1, ISR = 0` at p₀ = 20000 mₑc. It checks every particle's fractional
    momentum loss against the uniform-field classical radiation formula and an equivalent `HKICK`
    control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 20000.0  # reference momentum (m_e c), 10.22 GeV electrons
    GAMMA0 = math.hypot(1.0, P0)
    LENGTH = 0.5  # m
    KICK = 0.015  # total deflection (rad); 1/rho = 0.03 m^-1
    HKICK_C = 0.012  # EKICKER horizontal kick: sqrt(0.012^2 + 0.009^2) = 0.015 rad
    VKICK_C = 0.009  # EKICKER vertical kick
    N_MULTI = 12

    RE = 2.8179403205e-15  # classical electron radius (m), CODATA 2022
    INV_RHO = KICK / LENGTH
    DP_EXACT = -(2.0 / 3.0) * RE * GAMMA0**3 * LENGTH * INV_RHO**2
    RTOL = 1e-3
    ZERO_ATOL = 1e-15


    def track_losses(elem_def: str, npart: int, mode: str) -> tuple[np.ndarray, np.ndarray]:
        """Return (particleID, fractional momentum change) for npart on-axis electrons."""
        lattice = f"E: {elem_def}\nBL: LINE=(E)\n"
        commands = (
            "&change_particle name=electron &end\n"
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0!r}, "
            "output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"p": np.full(npart, P0)}
        out = particles(run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})["out.sdds"])
        if len(out["p"]) != npart:
            sys.exit(f"{mode} {elem_def} n={npart}: lost particles")
        pids = np.asarray(out["particleID"], dtype=int)
        dps = out["p"] / P0 - 1.0
        return pids, dps


    ELEMENTS = (
        ("EHKICK", f"EHKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=0"),
        ("EVKICK", f"EVKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=0"),
        ("EKICKER", f"EKICKER,L={LENGTH},HKICK={HKICK_C},VKICK={VKICK_C},SYNCH_RAD=1,ISR=0"),
    )
    HKICK_CTRL = f"HKICK,L={LENGTH},KICK={KICK},SYNCH_RAD=1,ISR=0"

    print(
        f"analytic (p0={P0:g} m_e c, L={LENGTH} m, kick={KICK} rad): "
        f"expected dp={DP_EXACT:.6e} for every particle"
    )

    defect = False
    for mode in modes():
        # Single-particle check in serial (Pelegant distributes 1 particle to one worker; run serial).
        if mode == "serial":
            _, hk1 = track_losses(HKICK_CTRL, 1, mode)
            print(
                f"serial control HKICK n=1: observed=[{hk1[0]:.6e}] expected=[{DP_EXACT:.6e}]"
            )
            if not np.allclose(hk1, DP_EXACT, rtol=RTOL, atol=0):
                sys.exit("serial HKICK n=1 control failed.")

            for name, elem_def in ELEMENTS:
                _, dp1 = track_losses(elem_def, 1, mode)
                print(
                    f"serial {name} n=1: observed=[{dp1[0]:.6e}] expected=[{DP_EXACT:.6e}]"
                )
                if abs(dp1[0] - DP_EXACT) > RTOL * abs(DP_EXACT):
                    if abs(dp1[0]) > ZERO_ATOL:
                        sys.exit(f"serial {name} n=1 gave unexpected nonzero loss {dp1[0]:.6e}")
                    defect = True

        # Multi-particle check: serial (1 skipped particle) and 3-rank MPI (1 per worker rank).
        _, hkm = track_losses(HKICK_CTRL, N_MULTI, mode)
        print(
            f"{mode} control HKICK n={N_MULTI}: "
            f"observed=[min={np.min(hkm):.6e}, max={np.max(hkm):.6e}, skipped=0] "
            f"expected=[{DP_EXACT:.6e}, {DP_EXACT:.6e}, 0]"
        )
        if not np.allclose(hkm, DP_EXACT, rtol=RTOL, atol=0):
            sys.exit(f"{mode} HKICK n={N_MULTI} control failed.")

        for name, elem_def in ELEMENTS:
            pids, dpm = track_losses(elem_def, N_MULTI, mode)
            skipped_mask = np.abs(dpm) <= ZERO_ATOL
            skipped_ids = pids[skipped_mask].tolist()
            radiated = dpm[~skipped_mask]
            if len(radiated) == 0 or not np.allclose(radiated, DP_EXACT, rtol=RTOL, atol=0):
                sys.exit(f"{mode} {name} n={N_MULTI}: radiating particles disagree with analytic loss.")
            print(
                f"{mode} {name} n={N_MULTI}: "
                f"observed=[radiated={len(radiated)}, skipped={len(skipped_ids)} (IDs {skipped_ids}), "
                f"rad_dp={radiated[0]:.6e}] "
                f"expected=[radiated={N_MULTI}, skipped=0, rad_dp={DP_EXACT:.6e}]"
            )
            if skipped_ids:
                defect = True

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

