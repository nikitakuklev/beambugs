---
title: "COL-66: Pelegant aborts with a file-lock error whenever CSRDRIFT STUPAKOV_OUTPUT is set"
hide:
  - toc
---

# COL-66 — Pelegant aborts with a file-lock error whenever CSRDRIFT STUPAKOV_OUTPUT is set

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/csbend.c:5604–5623](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L5604-L5623)<br>[src/csbend.c:5805–5833](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L5805-L5833)<br>[src/csbend.c:3189–3194](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3189-L3194)<br>[src/track_data.c:2705–2706](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L2705-L2706) |

Setting STUPAKOV_OUTPUT on a Stupakov-mode CSRDRIFT causes MPI tracking (Pelegant) to abort with an SDDS file-lock error during output initialization. Every MPI rank runs the Stupakov kick loop and opens the same output filename, so concurrent ranks collide on the exclusive SDDS file lock. Neither the manual nor the element parameter table restricts STUPAKOV_OUTPUT to serial runs. For a 2000-particle, 1.000 nC electron bunch at momentum 1000 mₑc through a 0.5000 m, 0.05000 rad bend and a four-kick drift, serial Elegant writes four wake pages with peak |Δγ| = 5.793×10⁻² (γ is the Lorentz factor) without altering tracking, while three-rank Pelegant aborts with exit status 1; runs without STUPAKOV_OUTPUT agree within 5.684×10⁻¹³ mₑc.

Run `python COL-66.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-66.py"

    [Download COL-66.py](COL-66.py)

    ```python
    """COL-66: Pelegant aborts with a file-lock error whenever CSRDRIFT STUPAKOV_OUTPUT is set

    Setting STUPAKOV_OUTPUT on a Stupakov-mode CSRDRIFT causes MPI tracking (Pelegant) to abort with an SDDS file-lock error during output initialization. Every MPI rank runs the Stupakov kick loop and opens the same output filename, so concurrent ranks collide on the exclusive SDDS file lock. Neither the manual nor the element parameter table restricts STUPAKOV_OUTPUT to serial runs. For a 2000-particle, 1.000 nC electron bunch at momentum 1000 mₑc through a 0.5000 m, 0.05000 rad bend and a four-kick drift, serial Elegant writes four wake pages with peak |Δγ| = 5.793×10⁻² (γ is the Lorentz factor) without altering tracking, while three-rank Pelegant aborts with exit status 1; runs without STUPAKOV_OUTPUT agree within 5.684×10⁻¹³ mₑc.

    Setup: always runs 3-rank Pelegant (`Pelegant` and Open MPI `mpirun` on `PATH`) beside serial
    Elegant, because the defect occurs only under MPI.

    The script tracks a deterministic 2000-particle electron bunch through a 0.5 m CSRCSBEND dipole and
    a 0.5 m Stupakov-mode CSRDRIFT (4 kicks) in serial Elegant and 3-rank Pelegant, first without
    STUPAKOV_OUTPUT as a control and then with STUPAKOV_OUTPUT set. The serial run with STUPAKOV_OUTPUT
    establishes that tracking succeeds unchanged and writes a valid 4-page wake file; Pelegant is
    checked against the same output expectation and for the SDDS file-lock abort.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import RunFailure, particles, run, verdict

    C_MKS = 299792458.0  # m/s
    P0 = 1000.0  # reference momentum, units of m_e c
    CHARGE = 1.0e-9  # C
    N = 2000
    N_KICKS = 4
    BINS = 64
    ATOL_P = 1e-8  # m_e c, serial vs 3-rank Pelegant agreement
    LOCK_TEXT = "file is locked (SDDS_InitializeOutput)"

    _RNG = np.random.default_rng(20270101)
    BEAM = {
        "x": _RNG.normal(0.0, 1.0e-4, N),
        "xp": _RNG.normal(0.0, 1.0e-5, N),
        "y": _RNG.normal(0.0, 1.0e-4, N),
        "yp": _RNG.normal(0.0, 1.0e-5, N),
        "t": _RNG.normal(0.0, 1.0e-4 / C_MKS, N),
        "p": np.full(N, P0),
        "particleID": np.arange(1, N + 1, dtype=np.int32),
    }


    def track(mode: str, stupakov_output: bool) -> dict | RunFailure:
        """Track B1 -> D1 (USE_STUPAKOV=1) with or without STUPAKOV_OUTPUT."""
        extra = ',STUPAKOV_OUTPUT="stup.sdds"' if stupakov_output else ""
        lattice = (
            f"Q: CHARGE,TOTAL={CHARGE!r}\n"
            f"B1: CSRCSBEND,L=0.5,ANGLE=0.05,N_SLICES=10,BINS={BINS},CSR=1,"
            "EDGE1_EFFECTS=0,EDGE2_EFFECTS=0\n"
            f"D1: CSRDRIFT,L=0.5,N_KICKS={N_KICKS},USE_STUPAKOV=1{extra}\n"
            "BL: LINE=(Q,B1,D1)\n"
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            "load_balancing_on=0 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        outputs = ("out.sdds", "stup.sdds") if stupakov_output else ("out.sdds",)
        try:
            result = run(
                {"lattice.lte": lattice, "run.ele": commands},
                mode,
                {"beam.sdds": BEAM},
                outputs=outputs,
            )
        except RunFailure as failure:
            return failure
        out = particles(result["out.sdds"])
        if not np.array_equal(out["particleID"], BEAM["particleID"]):
            sys.exit(f"{mode}: particles lost unexpectedly")
        info: dict = {"p": out["p"]}
        if stupakov_output:
            stup = result["stup.sdds"]
            pages = [np.asarray(stup[i, "DeltaGamma"], dtype=float) for i in range(stup.n_pages)]
            if stup.n_pages != N_KICKS or any(
                len(dg) != BINS or not np.all(np.isfinite(dg)) for dg in pages
            ):
                sys.exit(f"{mode}: invalid STUPAKOV_OUTPUT file (pages={stup.n_pages})")
            info["stup_pages"] = stup.n_pages
            info["stup_peak"] = max(float(np.max(np.abs(dg))) for dg in pages)
            info["stup_dgamma"] = np.vstack(pages)
        return info


    # 1. Control without STUPAKOV_OUTPUT
    ctrl_serial = track("serial", False)
    ctrl_mpi = track("mpi", False)
    if isinstance(ctrl_serial, RunFailure) or isinstance(ctrl_mpi, RunFailure):
        sys.exit("control without STUPAKOV_OUTPUT failed")
    ctrl_diff = float(np.max(np.abs(ctrl_serial["p"] - ctrl_mpi["p"])))
    ctrl_mean_dp = float(np.mean(ctrl_serial["p"] - P0))
    print(
        f"no STUPAKOV_OUTPUT (control): serial exit 0 (mean dp={ctrl_mean_dp:.6e} m_e c); "
        f"Pelegant observed=exit 0 (max |p_serial - p_mpi|={ctrl_diff:.3e}) "
        f"expected=exit 0 matching serial (atol={ATOL_P:g})"
    )
    if ctrl_diff > ATOL_P:
        sys.exit(f"control mismatch between serial and Pelegant: {ctrl_diff:.3e}")

    # 2. With STUPAKOV_OUTPUT set
    out_serial = track("serial", True)
    if isinstance(out_serial, RunFailure):
        sys.exit(f"serial run with STUPAKOV_OUTPUT failed unexpectedly: {out_serial}")
    serial_delta = float(np.max(np.abs(out_serial["p"] - ctrl_serial["p"])))
    if serial_delta > 1e-12 or out_serial["stup_peak"] <= 0.0:
        sys.exit(f"serial STUPAKOV_OUTPUT altered beam or wrote empty wake: {serial_delta:.3e}")
    print(
        f"STUPAKOV_OUTPUT serial (control): observed=exit 0, {out_serial['stup_pages']} pages, "
        f"max |DeltaGamma|={out_serial['stup_peak']:.6e}, max |p - no_output|={serial_delta:.3e} "
        f"expected=exit 0, {N_KICKS} pages, unchanged tracking"
    )

    out_mpi = track("mpi", True)
    defect = False
    if isinstance(out_mpi, RunFailure):
        has_lock = LOCK_TEXT in out_mpi.log
        print(
            f"STUPAKOV_OUTPUT Pelegant: observed=exit {out_mpi.status} (file-lock error={has_lock}) "
            f"expected=exit 0, {N_KICKS} pages matching serial"
        )
        if not has_lock:
            sys.exit(f"Pelegant failed without file-lock message: {out_mpi}")
        defect = True
    else:
        p_diff = float(np.max(np.abs(out_mpi["p"] - out_serial["p"])))
        w_diff = float(np.max(np.abs(out_mpi["stup_dgamma"] - out_serial["stup_dgamma"])))
        print(
            f"STUPAKOV_OUTPUT Pelegant: observed=exit 0, {out_mpi['stup_pages']} pages, "
            f"max |p_serial - p_mpi|={p_diff:.3e}, max |DeltaGamma diff|={w_diff:.3e} "
            f"expected=exit 0, {N_KICKS} pages matching serial"
        )
        if p_diff > ATOL_P or w_diff > ATOL_P:
            sys.exit(f"Pelegant STUPAKOV_OUTPUT disagrees with serial: p={p_diff:.3e}, w={w_diff:.3e}")

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

