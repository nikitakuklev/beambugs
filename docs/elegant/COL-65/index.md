---
title: "COL-65: Pelegant aborts when two bends are followed by different CSRDRIFT models because rank 0 keeps the previous mode"
hide:
  - toc
---

# COL-65 — Pelegant aborts when two bends are followed by different CSRDRIFT models because rank 0 keeps the previous mode

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/csbend.c:2963–2966](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L2963-L2966)<br>[src/csbend.c:5038–5060](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L5038-L5060)<br>[src/csbend.c:4252–4256](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L4252-L4256)<br>[src/csbend.c:4679–4698](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L4679-L4698)<br>[src/csbend.c:4694–4697](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L4694-L4697) |

When a lattice tracked under MPI (Pelegant) places different CSRDRIFT models after two CSRCSBEND dipoles, the run aborts at the second drift reporting a mode change between dipoles. At each CSRCSBEND entry, only tracking worker ranks reset the drift-wake state, so rank 0 retains the first drift's model and stops when the next dipole uses another model. Serial Elegant resets the state at every bend and completes. For a 2000-particle, 1.000 nC electron bunch at momentum 1000 mₑc through two 0.5000 m, ±0.05000 rad bends, serial runs finish with mean momentum loss 0.2673 mₑc (Stupakov then overtaking-length) and 0.2678 mₑc (reversed), while three-rank Pelegant aborts on both; same-mode pairs agree with serial within 6.594×10⁻¹² mₑc.

Run `python COL-65.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: COL-65.py"

    [Download COL-65.py](COL-65.py)

    ```python
    """COL-65: Pelegant aborts when two bends are followed by different CSRDRIFT models because rank 0 keeps the previous mode

    When a lattice tracked under MPI (Pelegant) places different CSRDRIFT models after two CSRCSBEND dipoles, the run aborts at the second drift reporting a mode change between dipoles. At each CSRCSBEND entry, only tracking worker ranks reset the drift-wake state, so rank 0 retains the first drift's model and stops when the next dipole uses another model. Serial Elegant resets the state at every bend and completes. For a 2000-particle, 1.000 nC electron bunch at momentum 1000 mₑc through two 0.5000 m, ±0.05000 rad bends, serial runs finish with mean momentum loss 0.2673 mₑc (Stupakov then overtaking-length) and 0.2678 mₑc (reversed), while three-rank Pelegant aborts on both; same-mode pairs agree with serial within 6.594×10⁻¹² mₑc.

    Setup: always runs 3-rank Pelegant (`Pelegant` and Open MPI `mpirun` on `PATH`) beside serial
    Elegant, because the defect occurs only under MPI.

    The script tracks a deterministic 2000-particle electron bunch through two CSRCSBEND dipoles, each
    followed by a CSRDRIFT element, comparing serial Elegant and 3-rank Pelegant across four mode
    pairings: Stupakov after both bends and overtaking-length after both bends as controls, and the two
    mixed pairings (Stupakov then overtaking-length, and overtaking-length then Stupakov). Serial runs
    complete and establish the expected momentum loss; Pelegant is checked against serial on both
    same-mode controls and for the mode-change abort on the mixed pairings.
    """

    from __future__ import annotations

    import sys

    import numpy as np
    from _elegant import RunFailure, particles, run, verdict

    C_MKS = 299792458.0  # m/s
    P0 = 1000.0  # reference momentum, units of m_e c
    CHARGE = 1.0e-9  # C
    N = 2000
    ATOL_P = 1e-8  # m_e c, serial vs 3-rank Pelegant agreement on controls
    ABORT_TEXT = "CSRDRIFT mode changed between dipoles"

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

    CASES = (
        ("both Stupakov (control)", "USE_STUPAKOV=1", "USE_STUPAKOV=1", True),
        ("both overtaking-length (control)", "USE_OVERTAKING_LENGTH=1", "USE_OVERTAKING_LENGTH=1", True),
        ("Stupakov then overtaking-length", "USE_STUPAKOV=1", "USE_OVERTAKING_LENGTH=1", False),
        ("overtaking-length then Stupakov", "USE_OVERTAKING_LENGTH=1", "USE_STUPAKOV=1", False),
    )


    def track(mode: str, d1_opt: str, d2_opt: str) -> np.ndarray | RunFailure:
        """Track B1 -> D1 -> B2 -> D2 and return final momenta by particle ID, or RunFailure."""
        lattice = (
            f"Q: CHARGE,TOTAL={CHARGE!r}\n"
            "B1: CSRCSBEND,L=0.5,ANGLE=0.05,N_SLICES=10,BINS=64,CSR=1,"
            "EDGE1_EFFECTS=0,EDGE2_EFFECTS=0\n"
            f"D1: CSRDRIFT,L=0.5,N_KICKS=5,{d1_opt}\n"
            "B2: CSRCSBEND,L=0.5,ANGLE=-0.05,N_SLICES=10,BINS=64,CSR=1,"
            "EDGE1_EFFECTS=0,EDGE2_EFFECTS=0\n"
            f"D2: CSRDRIFT,L=0.5,N_KICKS=5,{d2_opt}\n"
            "BL: LINE=(Q,B1,D1,B2,D2)\n"
        )
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds,"
            "load_balancing_on=0 &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        try:
            result = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": BEAM})
        except RunFailure as failure:
            return failure
        out = particles(result["out.sdds"])
        if not np.array_equal(out["particleID"], BEAM["particleID"]):
            sys.exit(f"{mode}: particles lost unexpectedly")
        return out["p"]


    defect = False
    for label, d1_opt, d2_opt, control in CASES:
        p_serial = track("serial", d1_opt, d2_opt)
        if isinstance(p_serial, RunFailure):
            sys.exit(f"serial {label} failed unexpectedly: {p_serial}")
        mean_dp = float(np.mean(p_serial - P0))
        p_mpi = track("mpi", d1_opt, d2_opt)
        if isinstance(p_mpi, RunFailure):
            has_msg = ABORT_TEXT in p_mpi.log
            print(
                f"{label}: serial exit 0 (mean dp={mean_dp:.6e} m_e c); "
                f"Pelegant observed=exit {p_mpi.status} (mode-change error={has_msg}) "
                f"expected=exit 0 matching serial"
            )
            if control:
                sys.exit(f"Pelegant failed on control '{label}'")
            if not has_msg:
                sys.exit(f"Pelegant failed on '{label}' without expected message: {p_mpi}")
            defect = True
        else:
            diff = float(np.max(np.abs(p_serial - p_mpi)))
            print(
                f"{label}: serial exit 0 (mean dp={mean_dp:.6e} m_e c); "
                f"Pelegant observed=exit 0 (max |p_serial - p_mpi|={diff:.3e}) "
                f"expected=exit 0 matching serial (atol={ATOL_P:g})"
            )
            if diff > ATOL_P:
                sys.exit(f"serial and Pelegant disagree on '{label}': {diff:.3e}")

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

