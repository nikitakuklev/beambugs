---
title: "OPT-58: sasefel treats slices with fewer than two particles as valid, writing NaN for the slice and the slice average"
hide:
  - toc
---

# OPT-58 — sasefel treats slices with fewer than two particles as valid, writing NaN for the slice and the slice average

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [slice selection, src/sasefel.c:614–635](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sasefel.c#L614-L635)<br>[`count < 2` fall-through, src/sasefel.c:636–655](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sasefel.c#L636-L655)<br>[centroid division, src/sasefel.c:664–667](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sasefel.c#L664-L667)<br>[unreachable error, src/sasefel.c:769–770](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sasefel.c#L769-L770)<br>[`slice_fraction` and `n_slices`, doc/elegant.tex:7610–7619](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7610-L7619) |

In `sasefel` slice analysis (`n_slices > 1`), slices with fewer than two particles strictly between time-percentile bounds fall through their guard without skipping the calculation, incrementing `slicesFound`, marking the slice valid and writing `DBL_MAX` placeholders into slice-average accumulator slots. Empty slices (`count = 0`) divide by zero, writing `NaN` to all slice outputs and every slice-average `Ave` parameter even when other slices are valid; one-particle slices (`count = 1`) yield `NaN` optics and `enxAve` near `DBL_MAX` divided by `slicesFound` (4.494×10³⁰⁷ m for four slices). A default `bunched_beam` (`sigma_s = 0`, 2000 particles, four slices) makes every slice and average `NaN` with exit status 0, leaving the empty-slice error unreachable. Setting `sigma_s = 100.0 µm` yields finite outputs.

Run `python OPT-58.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-58.py"

    [Download OPT-58.py](OPT-58.py)

    ```python
    """OPT-58: sasefel treats slices with fewer than two particles as valid, writing NaN for the slice and the slice average

    In `sasefel` slice analysis (`n_slices > 1`), slices with fewer than two particles strictly between
    time-percentile bounds fall through their guard without skipping the calculation, incrementing
    `slicesFound`, marking the slice valid and writing `DBL_MAX` placeholders into slice-average
    accumulator slots. Empty slices (`count = 0`) divide by zero, writing `NaN` to all slice outputs and every
    slice-average `Ave` parameter even when other slices are valid; one-particle slices (`count = 1`)
    yield `NaN` optics and `enxAve` near `DBL_MAX` divided by `slicesFound` (4.494×10³⁰⁷ m for four
    slices). A default `bunched_beam` (`sigma_s = 0`, 2000 particles, four slices) makes every slice
    and average `NaN` with exit status 0, leaving the empty-slice error unreachable. Setting
    `sigma_s = 100.0 µm` yields finite outputs.

    The script runs `sasefel` (`n_slices=4, slice_fraction=0.25`) in serial Elegant (and 3-rank Pelegant
    with `--mpi`) on four cases: a default `bunched_beam` with `sigma_s=0` (2000 particles), a
    discrete-time beam of four 500-particle clusters where one slice is empty and three are valid, a
    5-particle `bunched_beam` with `sigma_s=1e-4` (triggering empty slices in serial and one-particle
    slices in MPI), and a 2000-particle `bunched_beam` control with `sigma_s=1e-4` whose slices and
    averages are all finite.
    """

    from __future__ import annotations

    import sys
    from dataclasses import dataclass

    import numpy as np
    from _elegant import RunFailure, modes, run, verdict

    SEED = 987654321
    LATTICE = "Q: CHARGE,TOTAL=1e-9\nD: EDRIFT,L=0\nBL: LINE=(Q,D)\n"
    CHECK_PARAMS = ("enx", "eny", "betaxBeam", "gainLength", "pCentral")


    @dataclass
    class SliceSummary:
        whole_enx: float
        slices_enx: list[float]
        slices_bx: list[float]
        slices_lg: list[float]
        ave: dict[str, float]


    def run_bunched(mode: str, n_part: int, sigma_s: float):
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central=1000, "
            f"random_number_seed={SEED} &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sasefel output=sase.sdds, beta=10, undulator_K=3.1, undulator_period=0.033, "
            "n_slices=4, slice_fraction=0.25 &end\n"
            f"&bunched_beam n_particles_per_bunch={n_part}, emit_x=1e-6, emit_y=1e-6, "
            f"beta_x=10, beta_y=10, sigma_dp=1e-4, sigma_s={sigma_s!r} &end\n"
            "&track &end\n"
        )
        return run({"lattice.lte": LATTICE, "run.ele": ele}, mode, outputs=("sase.sdds",))["sase.sdds"]


    def make_discrete_clusters() -> dict[str, np.ndarray]:
        """2000 electrons in 4 discrete time clusters of 500; strict percentile bounds empty slice 1."""
        n_cl = 500
        a, b = 8e-4, 3e-4
        rng = np.random.default_rng(5801)
        t = np.repeat([0.0, 1e-12, 2e-12, 3e-12], n_cl)
        x = np.tile([a, a, -a, -a], n_cl)
        xp = np.tile([b, -b, b, -b], n_cl)
        return {
            "x": x,
            "xp": xp,
            "y": 2.0 * x,
            "yp": 0.5 * xp,
            "t": t,
            "p": 1000.0 * (1.0 + 1e-4 * rng.normal(size=4 * n_cl)),
        }


    def run_clusters(mode: str):
        ele = (
            "&run_setup lattice=lattice.lte, use_beamline=BL, p_central=1000 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sasefel output=sase.sdds, beta=10, undulator_K=3.1, undulator_period=0.033, "
            "n_slices=4, slice_fraction=0.25 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        return run(
            {"lattice.lte": LATTICE, "run.ele": ele},
            mode,
            {"beam.sdds": make_discrete_clusters()},
            outputs=("sase.sdds",),
        )["sase.sdds"]


    def read_summary(s) -> SliceSummary:
        return SliceSummary(
            whole_enx=float(s["enx"].data[0]),
            slices_enx=[float(s[f"enxSlice{i:02d}"].data[0]) for i in range(1, 5)],
            slices_bx=[float(s[f"betaxBeamSlice{i:02d}"].data[0]) for i in range(1, 5)],
            slices_lg=[float(s[f"gainLengthSlice{i:02d}"].data[0]) for i in range(1, 5)],
            ave={k: float(s[f"{k}Ave"].data[0]) for k in CHECK_PARAMS},
        )


    def has_invalid_nan_or_dblmax(info: SliceSummary) -> bool:
        vals = [*info.ave.values(), *info.slices_enx, *info.slices_bx, *info.slices_lg]
        return any(bool(np.isnan(v)) or abs(v) > 1e300 for v in vals)


    def main() -> None:
        defect = False
        for mode in modes():
            # Control: 2000 particles with sigma_s = 1e-4 m (100 um) gives finite slices and averages.
            ctrl = read_summary(run_bunched(mode, 2000, 1e-4))
            print(
                f"{mode} control (2000 part, sigma_s=1e-4): "
                f"enxSlices={[float(f'{v:.4g}') for v in ctrl.slices_enx]}, "
                f"enxAve={ctrl.ave['enx']:.4g}, gainLengthAve={ctrl.ave['gainLength']:.4g} "
                "(expected all finite)"
            )
            if has_invalid_nan_or_dblmax(ctrl):
                sys.exit(f"{mode}: control case produced NaN or DBL_MAX")

            # Case 1: default bunched_beam (sigma_s = 0) -> every slice has count = 0.
            # The guard at src/sasefel.c:769-770 checks for zero valid slices and prints "No valid slices found ...".
            try:
                s_zero = read_summary(run_bunched(mode, 2000, 0.0))
                print(
                    f"{mode} default sigma_s=0 (2000 part): exit=0, "
                    f"enxSlices={s_zero.slices_enx}, enxAve={s_zero.ave['enx']}, "
                    f"gainLengthAve={s_zero.ave['gainLength']} "
                    "(expected abort 'No valid slices found' or no NaN)"
                )
                defect |= has_invalid_nan_or_dblmax(s_zero)
            except RunFailure as err:
                if "No valid slices found" in err.log:
                    print(
                        f"{mode} default sigma_s=0 (2000 part): "
                        "aborted cleanly with 'No valid slices found'"
                    )
                else:
                    raise

            # Case 2: 4 discrete time clusters (500 each) -> 3 valid slices, 1 empty slice turns Ave to NaN.
            s_cl = read_summary(run_clusters(mode))
            valid_enx = [v for v in s_cl.slices_enx if bool(np.isfinite(v)) and abs(v) < 1e300]
            exp_ave = float(np.mean(valid_enx)) if valid_enx else float("nan")
            print(
                f"{mode} 4 discrete clusters (3 valid, 1 empty): "
                f"enxSlices={[float(f'{v:.4g}') if bool(np.isfinite(v)) else v for v in s_cl.slices_enx]}, "
                f"enxAve={s_cl.ave['enx']} expected={exp_ave:.4g}, "
                f"gainLengthAve={s_cl.ave['gainLength']} (expected finite mean of valid slices)"
            )
            defect |= any(bool(np.isnan(v)) or abs(v) > 1e300 for v in s_cl.ave.values())

            # Case 3: 5 particles, sigma_s=1e-4 -> serial count=0 (NaN); MPI count=1 (enxAve ~ DBL_MAX/4).
            try:
                s_five = read_summary(run_bunched(mode, 5, 1e-4))
                print(
                    f"{mode} 5 particles (sigma_s=1e-4): exit=0, "
                    f"enxSlices={s_five.slices_enx}, enxAve={s_five.ave['enx']:.4g}, "
                    f"betaxBeamAve={s_five.ave['betaxBeam']}, gainLengthAve={s_five.ave['gainLength']} "
                    "(expected abort 'No valid slices found' or no NaN/DBL_MAX)"
                )
                defect |= has_invalid_nan_or_dblmax(s_five)
            except RunFailure as err:
                if "No valid slices found" in err.log:
                    print(
                        f"{mode} 5 particles (sigma_s=1e-4): "
                        "aborted cleanly with 'No valid slices found'"
                    )
                else:
                    raise

        print(
            "comparison: control must be finite; "
            "defect if <2-particle slices yield NaN or DBL_MAX (~4.5e307)"
        )
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

