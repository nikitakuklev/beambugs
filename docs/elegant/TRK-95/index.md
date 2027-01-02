---
title: "TRK-95: CCBEND reoptimization after a parameter change stores its reference path correction relative to the previous one"
hide:
  - toc
---

# TRK-95 — CCBEND reoptimization after a parameter change stores its reference path correction relative to the previous one

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [reoptimization trigger, src/ccbend.c:257–266](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L257-L266)<br>[reference tracking before overwrite, src/ccbend.c:349–356](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L349-L356)<br>[reference subtraction, src/ccbend.c:756–766](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L756-L766)<br>[`REFERENCE_CORRECTION`, doc/ccbend.tex:40–46](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ccbend.tex#L40-L46)<br>[`ccbend_param`, src/track_data.c:3857](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3857) |

When a `CCBEND` with `REFERENCE_CORRECTION=1` (the default) reoptimizes after a parameter change, it tracks the new reference particle before clearing the previously stored reference trajectory, subtracting the old path correction from the new one. Each subsequent step therefore retains the previous step's stored correction as an alternating-sign error in exit path length s relative to arc length L. Varying quadrupole gradient K₁ from 0.4000 to 0 m⁻² in five steps across a 0.9000 m, 0.1500 rad `CCBEND` produces on-axis errors s − L of 0, +9.158, −2.298, +6.865 and −4.584 µm, matching the alternating recurrence to 1.110×10⁻¹⁶ m. Varying `ANGLE`, `K2` or `YAW` reproduces the error; fresh single-step runs at every value give zero.

Run `python TRK-95.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-95.py"

    [Download TRK-95.py](TRK-95.py)

    ```python
    """TRK-95: CCBEND reoptimization after a parameter change stores its reference path correction relative to the previous one

    When a `CCBEND` with `REFERENCE_CORRECTION=1` (the default) reoptimizes after a parameter change, it tracks the new reference particle before clearing the previously stored reference trajectory, subtracting the old path correction from the new one. Each subsequent step therefore retains the previous step's stored correction as an alternating-sign error in exit path length s relative to arc length L. Varying quadrupole gradient K₁ from 0.4000 to 0 m⁻² in five steps across a 0.9000 m, 0.1500 rad `CCBEND` produces on-axis errors s − L of 0, +9.158, −2.298, +6.865 and −4.584 µm, matching the alternating recurrence to 1.110×10⁻¹⁶ m. Varying `ANGLE`, `K2` or `YAW` reproduces the error; fresh single-step runs at every value give zero.

    The script scans `K1` from 0.4 to 0 m⁻² in five steps with `vary_element` through a default `CCBEND`, comparing each step's on-axis path excess s − L against zero and against fresh single-step runs at the same `K1` values. It also runs the scan with `REFERENCE_CORRECTION=0` to measure the raw per-step path excesses and checks them against the alternating recurrence c_k = e_k − c_{k−1}, then repeats three-step scans for `ANGLE`, `K2` and `YAW`.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    C_LIGHT = 299792458.0  # m/s
    P0 = 1000.0  # reference momentum, units of m_e c
    BETA0 = P0 / math.sqrt(P0 * P0 + 1.0)
    LENGTH = 0.9  # arc length, m
    ANGLE = 0.15  # bend angle, rad
    K1_INIT = 0.4  # m^-2
    N_PART = 6
    TOL = 1e-12  # m, fresh single-step path error is ~1e-16 m


    def make_beam() -> dict[str, np.ndarray]:
        """Six identical on-axis reference particles so 3-rank Pelegant distributes work to both workers."""
        return {
            "x": np.zeros(N_PART),
            "xp": np.zeros(N_PART),
            "y": np.zeros(N_PART),
            "yp": np.zeros(N_PART),
            "t": np.zeros(N_PART),
            "p": np.full(N_PART, P0),
            "particleID": np.arange(1, N_PART + 1),
        }


    def path_errors(sdds, n_steps: int) -> np.ndarray:
        """Exit path excess s - L (m) for the on-axis reference ray on each step."""
        errs = []
        for step in range(n_steps):
            data = particles(sdds, page=step)
            s = BETA0 * C_LIGHT * float(data["t"][0])
            errs.append(s - LENGTH)
        return np.asarray(errs, dtype=float)


    def run_vary(
        mode: str,
        beam: dict[str, np.ndarray],
        item: str,
        initial: float,
        final: float,
        n_steps: int,
        *,
        ref_corr: int = 1,
    ) -> np.ndarray:
        lte = (
            f"B: CCBEND,L={LENGTH},ANGLE={ANGLE},K1={K1_INIT},"
            f"N_SLICES=40,INTEGRATION_ORDER=4,REFERENCE_CORRECTION={ref_corr}\n"
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_indices=1, n_passes=1 &end\n"
            f"&vary_element name=B, item={item}, initial={initial:.17g}, final={final:.17g}, "
            f"index_number=0, index_limit={n_steps} &end\n"
            "&sdds_beam input=beam.sdds, reuse_bunch=1 &end\n"
            "&track &end\n"
        )
        sdds = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"]
        return path_errors(sdds, n_steps)


    def run_fresh(mode: str, beam: dict[str, np.ndarray], **overrides: float) -> float:
        params = dict(L=LENGTH, ANGLE=ANGLE, K1=K1_INIT, K2=0.0, YAW=0.0)
        params.update(overrides)
        attrs = ",".join(f"{k}={v:.17g}" for k, v in params.items())
        lte = (
            f"B: CCBEND,{attrs},N_SLICES=40,INTEGRATION_ORDER=4,REFERENCE_CORRECTION=1\n"
            "BL: LINE=(B)\n"
        )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        sdds = run({"lattice.lte": lte, "run.ele": ele}, mode, {"beam.sdds": beam})["out.sdds"]
        return float(path_errors(sdds, 1)[0])


    def recurrence_prediction(raw_excesses: np.ndarray) -> np.ndarray:
        """Path error produced when each step stores c_k = e_k - c_{k-1} (with c_0 = 0).

        The tracked particle then gets e_k - c_k = c_{k-1}.
        """
        c_prev = 0.0
        pred = []
        for e_k in raw_excesses:
            pred.append(c_prev)
            c_prev = float(e_k) - c_prev
        return np.asarray(pred, dtype=float)


    def main() -> None:
        beam = make_beam()
        failures: list[bool] = []
        k1_vals = np.linspace(0.4, 0.0, 5)

        for mode in modes():
            # Fresh single-step runs at each K1 establish s - L = 0.
            fresh_errs = np.array([run_fresh(mode, beam, K1=float(k)) for k in k1_vals])
            if np.max(np.abs(fresh_errs)) > TOL:
                sys.exit(f"{mode}: fresh CCBEND control failed: {fresh_errs.tolist()}")

            # Primary case: vary K1 from 0.4 to 0.0 in 5 steps.
            obs_k1 = run_vary(mode, beam, "K1", 0.4, 0.0, 5, ref_corr=1)
            raw_k1 = run_vary(mode, beam, "K1", 0.4, 0.0, 5, ref_corr=0)
            pred_k1 = recurrence_prediction(raw_k1)
            k1_max = float(np.max(np.abs(obs_k1)))
            failures.append(k1_max > TOL)

            mech_note = ""
            if k1_max > TOL:
                mech_res = float(np.max(np.abs(obs_k1 - pred_k1)))
                mech_note = f"; vs recurrence c_{{k-1}} max_diff={mech_res:.4g} m"
            print(
                f"{mode} vary K1 (0.4->0, 5 steps) s-L (um): "
                f"{[float(f'{v * 1e6:.6g}') for v in obs_k1]} "
                f"expected=[0, 0, 0, 0, 0] (fresh max={np.max(np.abs(fresh_errs)):.3g} m)"
                f"{mech_note}"
            )
            print(
                f"{mode} REFERENCE_CORRECTION=0 raw excess (um): "
                f"{[float(f'{v * 1e6:.6g}') for v in raw_k1]}"
            )

            # Additional reoptimization triggers: ANGLE, K2, YAW (3 steps each).
            for item, init_val, final_val in (
                ("ANGLE", 0.15, 0.19),
                ("K2", 0.0, 4.0),
                ("YAW", 0.0, 2.0e-3),
            ):
                obs = run_vary(mode, beam, item, init_val, final_val, 3, ref_corr=1)
                fresh_last = run_fresh(mode, beam, **{item: final_val})
                if abs(fresh_last) > TOL:
                    sys.exit(f"{mode}: fresh control for {item}={final_val} failed: {fresh_last:.4g}")
                max_err = float(np.max(np.abs(obs)))
                failures.append(max_err > TOL)
                print(
                    f"{mode} vary {item} ({init_val:g}->{final_val:g}, 3 steps) s-L (um): "
                    f"{[float(f'{v * 1e6:.6g}') for v in obs]} "
                    f"expected=[0, 0, 0] (fresh last={fresh_last:.3g} m)"
                )

        verdict(any(failures))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

