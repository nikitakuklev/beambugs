---
title: "SCT-17: ibsEmittance stops the equilibrium emittance at ε₀/(1+κ) and reports convergence"
hide:
  - toc
---

# SCT-17 — ibsEmittance stops the equilibrium emittance at ε₀/(1+κ) and reports convergence

| | |
|---|---|
| Code | [Elegant](../index.md) · Scattering and pressure |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [simplex limits, ibsEmittance.c:806–812](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L806-L812)<br>[simplex call, ibsEmittance.c:871–873](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L871-L873)<br>[balance, ibsEmittance.c:1085–1095](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L1085-L1095)<br>[`emitxInput`, ibsEmittance.c:740–748](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L740-L748)<br>[fixed `emity`, ibsEmittance.c:1065–1068](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L1065-L1068)<br>[ibsEmittance.c:910–914](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ibsEmittance.c#L910-L914)<br>[description, elegant.tex:9764–9766](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9764-L9766)<br>[`-coupling`, elegant.tex:9801](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9801)<br>[sddsbrightness `-coupling`, elegant.tex:10190–10191](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L10190-L10191) |

In equilibrium mode with coupling ratio κ = εy/εx, ibsEmittance floors the horizontal emittance at ε₀/(1+κ), where ε₀ is the uncoupled natural emittance. When horizontal damping time τx exceeds vertical τy (damping partition Jx < 1) and IBS is weak, the balance root lies below that floor, at ε₀/(1+κτx/τy) without IBS, yet ibsEmittance returns the floor and reports "Emittance converged". For a 3 GeV, 288.0 m ring with Jx = 0.9634, κ = 0.1, and 1 nC, it returns 48.96 nm instead of 48.79 nm (+0.3408%), leaving a 0.3408% transverse balance residual. Under -coupling, weak-IBS equilibria with τx ≤ τy are unaffected; with -fixEmity=1, the floor also blocks ε₀ − εyτx/τy whenever τx/τy > 1/(1+εy/ε₀).

Run `python SCT-17.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: SCT-17.py"

    [Download SCT-17.py](SCT-17.py)

    ```python
    """SCT-17: ibsEmittance stops the equilibrium emittance at ε₀/(1+κ) and reports convergence

    In equilibrium mode with coupling ratio κ = εy/εx, ibsEmittance floors the horizontal emittance at
    ε₀/(1+κ), where ε₀ is the uncoupled natural emittance. When horizontal damping time τx exceeds
    vertical τy (damping partition Jx < 1) and IBS is weak, the balance root lies below that floor, at
    ε₀/(1+κτx/τy) without IBS, yet ibsEmittance returns the floor and reports "Emittance converged". For
    a 3 GeV, 288.0 m ring with Jx = 0.9634, κ = 0.1, and 1 nC, it returns 48.96 nm instead of 48.79 nm
    (+0.3408%), leaving a 0.3408% transverse balance residual. Under -coupling, weak-IBS equilibria with
    τx ≤ τy are unaffected; with -fixEmity=1, the floor also blocks ε₀ − εyτx/τy whenever
    τx/τy > 1/(1+εy/ε₀).

    Setup: the `ibsEmittance` program of the Elegant build on `PATH`; the script runs it on the ring's
    Twiss output.

    The script builds a 3 GeV periodic model of 12 FODO cells, with 55.2 m total length and sector bends
    totaling π, writes its Twiss and radiation integrals with elegant, and runs ibsEmittance for the
    equilibrium at κ = 0.1, at 10⁻¹² nC (no IBS) and at 1 nC. It compares the returned εx with the root
    of the program's own radiation balance, ε₀/(1+κτx/τy), and evaluates that balance, IBS terms
    included, at the returned emittances. The control is the same model with a defocusing gradient in
    the bends, which makes τx < τy; there the program returns the root.
    """

    import os
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import pysdds
    from _elegant import TIMEOUT, RunFailure, verdict

    KAPPA = 0.1  # coupling ratio epsilon_y/epsilon_x given to -coupling
    CELLS = 12


    def lattice(bend_k1):
        # FODO ring of 12 cells, 24 sector bends of 1 m (circumference 12 x 4.6 m = 55.2 m). With
        # bend_k1 = 0 the bends have no gradient and the damping partition is Jx = 1 - D < 1, so
        # tau_x > tau_y; a defocusing gradient in the bends raises Jx above 1 (tau_x < tau_y).
        return (
            "D: DRIF,L=0.5\n"
            "QF: QUAD,L=0.3,K1=1.2\n"
            "QD: QUAD,L=0.3,K1=-1.2\n"
            f"B: SBEN,L=1,ANGLE={3.141592653589793 / (2 * CELLS)!r},K1={bend_k1!r}\n"
            "CELL: LINE=(QF,D,B,D,QD,D,B,D)\n"
            f"RING: LINE=({CELLS}*CELL)\n"
        )


    TWISS = (
        '&run_setup lattice="ring.lte",use_beamline=RING,p_central_mev=3000,default_order=2 &end\n'
        '&twiss_output filename="ring.twi",matched=1,radiation_integrals=1 &end\n'
        "&run_control &end\n"
        "&bunched_beam &end\n"
        "&track &end\n"
    )


    def equilibrium(bend_k1, charge_nc):
        """Parameters of ibsEmittance's equilibrium output for the ring (no -integrate, no -growthRatesOnly)."""
        if "RPN_DEFNS" not in os.environ:
            sys.exit("Set RPN_DEFNS to the defns.rpn file of SDDS (see the elegant installation).")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with tempfile.TemporaryDirectory(prefix="elegant-repro-") as tmp:
            work = Path(tmp)
            (work / "ring.lte").write_text(lattice(bend_k1))
            (work / "twiss.ele").write_text(TWISS)
            for argv in (
                ["elegant", "twiss.ele"],
                # -length is the rms bunch length in mm; no RF is needed for a fixed length.
                [
                    "ibsEmittance",
                    "ring.twi",
                    "ring.ibs",
                    f"-charge={charge_nc!r}",
                    f"-coupling={KAPPA!r}",
                    "-length=5",
                ],
            ):
                done = subprocess.run(
                    argv,
                    cwd=work,
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=TIMEOUT,
                    check=False,
                )
                if done.returncode:
                    raise RunFailure(argv[0], done.returncode, done.stdout + done.stderr)
            out = pysdds.read(work / "ring.ibs")
        return {p.name: p.data[0] for p in out.parameters}


    def case(label, bend_k1, charge_nc):
        p = equilibrium(bend_k1, charge_nc)
        ex0, taux, tauy = float(p["emitx0"]), float(p["taux"]), float(p["tauy"])
        ex, ey = float(p["emitx"]), float(p["emity"])
        # Equilibrium balance solved by IBSequations (ibsEmittance.c:1085-1090): summing the x and y
        # action equations with epsilon_y = kappa epsilon_x,
        #   0 = -2 ex/taux - 2 ey/tauy + 2 ex0/taux + gx ex + gy ey.
        # Without IBS (gx = gy = 0) its root is ex = ex0/(1 + kappa taux/tauy), the value the program
        # itself reports as emitxInput (ibsEmittance.c:741) and the manual gives for sddsbrightness.
        floor = ex0 / (1 + KAPPA)  # the simplex lower limit, ibsEmittance.c:806,810
        # With IBS, the root of the same balance with the rates gx, gy the program returns; at these
        # charges gx/(2/taux) < 1e-7, so holding the rates at their returned values is exact to that order.
        gx, gy = float(p["xGrowthRate"]), float(p["yGrowthRate"])
        root = (2 * ex0 / taux) / (2 / taux + 2 * KAPPA / tauy - gx - KAPPA * gy)
        # Balance at the returned point, normalized by the excitation term 2 ex0/taux as the program's
        # objective is.
        residual = (-2 * ex / taux - 2 * ey / tauy + 2 * ex0 / taux + gx * ex + gy * ey) / (
            2 * ex0 / taux
        )
        if gx * taux / 2 > 1e-7:
            raise SystemExit(f"{label}: IBS is not weak; the fixed-rate root is not exact")
        print(f"{label}: taux/tauy={taux / tauy:.6f} gx={gx:.4g}/s 2/taux={2 / taux:.6g}/s")
        print(f"  emitx observed={ex:.10g} expected={root:.10g} (relative {ex / root - 1:+.4%}), "
              f"floor ex0/(1+kappa)={floor:.10g}")  # fmt: skip
        print(f"  balance residual={residual:+.4%}; emitxInput={float(p['emitxInput']):.10g}; "
              f"Convergence=\"{p['Convergence']}\"")  # fmt: skip
        return ex, root, floor, residual, str(p["Convergence"])


    # Control: bends with K1 = -0.02 m^-2 give tau_x < tau_y; the root lies above the floor.
    ex, root, floor, residual, _ = case("control, bend K1=-0.02, 1e-12 nC", -0.02, 1e-12)
    if not root > floor or abs(ex / root - 1) > 1e-9 or abs(residual) > 1e-9:
        raise SystemExit("control: the equilibrium misses the radiation balance")

    defect = False
    for charge in (1e-12, 1.0):
        ex, root, _, _, _ = case(f"sector bends, {charge:g} nC", 0.0, charge)
        defect |= abs(ex / root - 1) > 1.5e-3
    print(
        "comparison: control rtol=1e-9; defect needs |emitx/expected - 1| > 0.15% "
        "(floor and Convergence are diagnostics)"
    )
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | high | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed<br><small class="bb-scope">equilibria below ε₀/(1+κ), weak IBS with τx > τy</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`7514db36f764`), source with SDDS a3f730a14c49, CPU, serial |

