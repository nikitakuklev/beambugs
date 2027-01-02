---
title: "OPT-61: moments_output force_e1_gt_e2 exchanges the x and y planes of the starting covariance, so the _BEG_ row disagrees with every other row"
hide:
  - toc
---

# OPT-61 — moments_output force_e1_gt_e2 exchanges the x and y planes of the starting covariance, so the _BEG_ row disagrees with every other row

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`propagateBeamMoments` call, src/moments.c:590–592](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L590-L592)<br>[`computeNaturalEmittances` call, src/moments.c:607–617](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L607-L617)<br>[`force_e1_gt_e2` plane swap, src/moments.c:1096–1112](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L1096-L1112)<br>[`dumpBeamMoments` `_BEG_` output, src/moments.c:267–282](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/moments.c#L267-L282)<br>[`force_e1_gt_e2`, doc/elegant.tex:5892–5893](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L5892-L5893) |

With `equilibrium=1` and `force_e1_gt_e2=1`, Elegant's `moments_output` exchanges the x and y planes of the starting covariance matrix in place whenever normal-mode emittance e₁ < e₂, after propagating moments to every element. The `_BEG_` row at position s = 0 then displays swapped horizontal and vertical sizes and emittances, while downstream rows—including a zero-length marker at s = 0 and the periodic exit—keep the physical values. In a 2.000 GeV ring with bends rolled 1.400 rad (e₁ = 28.00 nm, e₂ = 2.522 µm), `_BEG_` reports σₓ = 2.279 mm and σᵧ = 1.244 mm against 1.244 mm and 2.279 mm at the marker and exit. With `force_e1_gt_e2=0`, or when e₁ > e₂, all rows agree.

Run `python OPT-61.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-61.py"

    [Download OPT-61.py](OPT-61.py)

    ```python
    """OPT-61: moments_output force_e1_gt_e2 exchanges the x and y planes of the starting covariance, so the _BEG_ row disagrees with every other row

    With `equilibrium=1` and `force_e1_gt_e2=1`, Elegant's `moments_output` exchanges the x and y planes
    of the starting covariance matrix in place whenever normal-mode emittance e₁ < e₂, after propagating
    moments to every element. The `_BEG_` row at position s = 0 then displays swapped horizontal and
    vertical sizes and emittances, while downstream rows—including a zero-length marker at s = 0 and the
    periodic exit—keep the physical values. In a 2.000 GeV ring with bends rolled 1.400 rad
    (e₁ = 28.00 nm, e₂ = 2.522 µm), `_BEG_` reports σₓ = 2.279 mm and σᵧ = 1.244 mm against 1.244 mm and
    2.279 mm at the marker and exit. With `force_e1_gt_e2=0`, or when e₁ > e₂, all rows agree.

    The script runs `moments_output` (`matched=1`, `equilibrium=1`, `radiation=1`) in serial Elegant
    (and with `--mpi`, 3-rank Pelegant) on a 12-cell 2 GeV storage ring beginning with a zero-length
    marker `M0`, comparing row 0 (`_BEG_`), row 1 (`M0` at s = 0), and the last row (periodic return at
    s = C), which are identical by periodicity. It tests rolled bends (`TILT=1.40` rad, where both
    modes are positive with e₁ < e₂) and pure vertical bends (`TILT=π/2`, where e₁ = 0 < e₂) with
    `force_e1_gt_e2=0` (control) and `1`, plus a horizontal ring (`TILT=0`, e₁ > e₂) as a control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, run, verdict

    ANGLE = 2.0 * math.pi / 24.0
    RTOL = 1e-10
    ATOL = 1e-15


    def run_ring(tilt: float, force: int, mode: str) -> dict:
        lattice = (
            "M0: MARK\n"
            f"B: CSBEND,L=1.0,ANGLE={ANGLE:.16g},TILT={tilt:.16g},SYNCH_RAD=1,ISR=1,N_SLICES=10\n"
            "QF: KQUAD,L=0.3,K1=1.6,SYNCH_RAD=1,ISR=1,N_SLICES=10\n"
            "QD: KQUAD,L=0.3,K1=-1.5,SYNCH_RAD=1,ISR=1,N_SLICES=10\n"
            "D1: DRIF,L=0.5\n"
            "D2: DRIF,L=0.5\n"
            "RF: RFCA,L=0.2,VOLT=1.5e6,FREQ=500e6,PHASE=165\n"
            "CELL: LINE=(QF,D1,B,D2,QD,D2,B,D1)\n"
            "RING: LINE=(M0,12*CELL,RF)\n"
        )
        commands = (
            "&run_setup lattice=lattice.lte, use_beamline=RING, p_central_mev=2000, default_order=2 &end\n"
            "&run_control &end\n"
            "&twiss_output matched=1, radiation_integrals=1 &end\n"
            "&rf_setup filename=rf.sdds, harmonic=100, over_voltage=3.0 &end\n"
            f"&moments_output filename=mom.sdds, matched=1, equilibrium=1, radiation=1,"
            f" force_e1_gt_e2={force} &end\n"
            "&bunched_beam &end\n&track &end\n"
        )
        m = run({"lattice.lte": lattice, "run.ele": commands}, mode, outputs=("mom.sdds",))["mom.sdds"]
        cols = ("s1", "s2", "s3", "s4", "ex", "ey")
        data = {c: np.asarray(m[0, c], float) for c in cols}
        names = [str(n) for n in m[0, "ElementName"]]
        if names[0] != "_BEG_" or names[1] != "M0":
            sys.exit(f"Unexpected leading rows {names[:2]}: invalid.")
        return {
            "e1": float(m["e1"][0]),
            "e2": float(m["e2"][0]),
            "beg": np.array([data[c][0] for c in cols]),
            "m0": np.array([data[c][1] for c in cols]),
            "end": np.array([data[c][-1] for c in cols]),
        }


    def close(a: np.ndarray, b: np.ndarray) -> bool:
        return bool(np.allclose(a, b, rtol=RTOL, atol=ATOL))


    def swapped_planes(vec: np.ndarray) -> np.ndarray:
        """Apply the (x, x') <-> (y, y') swap to [s1, s2, s3, s4, ex, ey]."""
        return np.array([vec[2], vec[3], vec[0], vec[1], vec[5], vec[4]])


    defect = True
    for mode in modes():
        # Control 1: horizontal ring (TILT=0, e1 > e2) is unaffected by force_e1_gt_e2.
        h0 = run_ring(0.0, 0, mode)
        h1 = run_ring(0.0, 1, mode)
        print(
            f"{mode} control TILT=0 (e1={h0['e1']:.4e}, e2={h0['e2']:.4e}): "
            f"force=1 _BEG_ (s1,s3)=[{h1['beg'][0]:.6e}, {h1['beg'][2]:.6e}] m "
            f"expected(M0)=[{h1['m0'][0]:.6e}, {h1['m0'][2]:.6e}] m"
        )
        if not (
            h0["e1"] > h0["e2"]
            and close(h0["beg"], h0["m0"])
            and close(h0["m0"], h0["end"])
            and close(h1["beg"], h1["m0"])
        ):
            sys.exit(f"{mode} horizontal control failed: invalid.")

        # Defect cases: TILT=1.40 rad (both modes nonzero, e1 < e2) and TILT=pi/2 (e1 = 0 < e2).
        mode_defect = True
        for label, tilt in (("TILT=1.40 rad", 1.40), ("TILT=pi/2", math.pi / 2)):
            r0 = run_ring(tilt, 0, mode)
            r1 = run_ring(tilt, 1, mode)
            # Periodic-equilibrium controls: with force=0, _BEG_ == M0 == END; with force=1, M0 == END.
            if not (
                r0["e1"] < r0["e2"]
                and close(r0["beg"], r0["m0"])
                and close(r0["m0"], r0["end"])
                and close(r1["m0"], r0["m0"])
                and close(r1["m0"], r1["end"])
            ):
                sys.exit(f"{mode} {label} periodicity control failed: invalid.")
            # Expected: _BEG_ equals M0 (unswapped physical moments); observed: _BEG_ has x and y swapped.
            is_swapped = close(r1["beg"], swapped_planes(r1["m0"])) and not close(r1["beg"], r1["m0"])
            print(
                f"{mode} {label} force=0 (e1={r0['e1']:.4e}, e2={r0['e2']:.4e}): "
                f"_BEG_ (s1,s3)=[{r0['beg'][0]:.6e}, {r0['beg'][2]:.6e}] m "
                f"M0=[{r0['m0'][0]:.6e}, {r0['m0'][2]:.6e}] m"
            )
            print(
                f"{mode} {label} force=1 (e1={r1['e1']:.4e}, e2={r1['e2']:.4e}): "
                f"observed _BEG_ (s1,s3,ex,ey)=[{r1['beg'][0]:.6e}, {r1['beg'][2]:.6e}, "
                f"{r1['beg'][4]:.4e}, {r1['beg'][5]:.4e}] "
                f"expected(M0)=[{r1['m0'][0]:.6e}, {r1['m0'][2]:.6e}, "
                f"{r1['m0'][4]:.4e}, {r1['m0'][5]:.4e}]"
            )
            mode_defect &= is_swapped
        defect &= mode_defect

    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

