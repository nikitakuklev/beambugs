---
title: "TRK-91: KQUAD, KSEXT and DQCOR steering multipole cutoffs select rows by the body table's order labels and crash without a body table"
hide:
  - toc
---

# TRK-91 — KQUAD, KSEXT and DQCOR steering multipole cutoffs select rows by the body table's order labels and crash without a body table

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [steering cutoff test, src/multipole.c:1848–1862](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1848-L1862)<br>[`KQUAD` setup, src/multipole.c:728–755](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L728-L755)<br>[`KSEXT` setup, src/multipole.c:757–784](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L757-L784)<br>[`DQCOR` setup, src/multipole.c:786–812](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L786-L812)<br>[steering consumer, src/multipole.c:1494–1506](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1494-L1506)<br>[`KQUAD` steering contract, doc/kquad.tex:38–56](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L38-L56)<br>[`KSEXT` steering contract, doc/ksext.tex:35–53](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/ksext.tex#L35-L53)<br>[`KQUAD` cutoff metadata, src/track_data.c:1280–1283](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1280-L1283)<br>[`DQCOR` cutoff metadata, src/track_data.c:4126–4129](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4126-L4129) |

In `KQUAD`, `KSEXT` and `DQCOR`, normal and skew multipole order cutoffs filter steering row `i` against the body table's `order[i]` instead of the steering table's own order label. Relabelling zero-amplitude body rows changes the applied steering harmonics, and omitting the body table dereferences `NULL`, terminating with `SIGSEGV`. In a 0.2000 m `KQUAD` (`K₁ = −0.7000 m⁻²`, `HKICK = 1.000 mrad`, `VKICK = −0.7000 mrad`, steering orders `[2, 4]`, minimum cutoffs 3), reversing zero-amplitude body labels from `[2, 4]` to `[4, 2]` produces a `7.313×10⁻⁵` slope error against independent Lorentz integration (`7.293×10⁻⁵` in `KSEXT`, `7.308×10⁻⁵` in `DQCOR`). Without cutoffs or with aligned labels, all three match the integrator within `3.063×10⁻¹⁵`.

Run `python TRK-91.py` with [_elegant.py](../helpers/_elegant.py) and [_multipole.py](../helpers/_multipole.py) in the same directory.

??? example "Reproducer: TRK-91.py"

    [Download TRK-91.py](TRK-91.py)

    ```python
    """TRK-91: KQUAD, KSEXT and DQCOR steering multipole cutoffs select rows by the body table's order labels and crash without a body table

    In `KQUAD`, `KSEXT` and `DQCOR`, normal and skew multipole order cutoffs filter steering row `i` against the body table's `order[i]` instead of the steering table's own order label. Relabelling zero-amplitude body rows changes the applied steering harmonics, and omitting the body table dereferences `NULL`, terminating with `SIGSEGV`. In a 0.2000 m `KQUAD` (`K₁ = −0.7000 m⁻²`, `HKICK = 1.000 mrad`, `VKICK = −0.7000 mrad`, steering orders `[2, 4]`, minimum cutoffs 3), reversing zero-amplitude body labels from `[2, 4]` to `[4, 2]` produces a `7.313×10⁻⁵` slope error against independent Lorentz integration (`7.293×10⁻⁵` in `KSEXT`, `7.308×10⁻⁵` in `DQCOR`). Without cutoffs or with aligned labels, all three match the integrator within `3.063×10⁻¹⁵`.

    The script tracks 12 electrons through KQUAD, KSEXT and DQCOR magnets with a two-row steering multipole file (orders 2 and 4), minimum or maximum order cutoffs of 3, and a zero-amplitude body multipole file whose order labels are varied across [2, 4], [4, 2], [0, 1] and [6, 8]. It compares exit coordinates against an independent Lorentz integration for both retained-row and unfiltered interpretations, and also tests each element with cutoffs and no body file for the NULL-dereference crash. Aligned body labels and a no-cutoff, no-body-file run serve as controls.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict
    from _multipole import P0, beam, canonical, observable, straight_body, table_text

    LENGTH = 0.2  # m
    HKICK = 1.0e-3
    VKICK = -0.7e-3
    STEER_ORDERS = [2, 4]
    STEER_NORMAL = [0.07, -0.025]
    BODY_LABELS = {
        "aligned [2,4]": [2, 4],
        "reversed [4,2]": [4, 2],
        "low [0,1]": [0, 1],
        "high [6,8]": [6, 8],
    }
    # element: (main_order, main_param, strength, body_param, steer_param)
    ELEMENTS = {
        "KQUAD": (1, "K1", -0.7, "SYSTEMATIC_MULTIPOLES", "STEERING_MULTIPOLES"),
        "KSEXT": (2, "K2", -17.0, "SYSTEMATIC_MULTIPOLES", "STEERING_MULTIPOLES"),
        "DQCOR": (1, "K1", 0.0, "QUADRUPOLE_SYSTEMATIC_MULTIPOLES", "DIPOLE_SYSTEMATIC_MULTIPOLES"),
    }
    CUTOFFS = {
        "MIN_NORMAL_ORDER=3,MIN_SKEW_ORDER=3": lambda n: n >= 3,
        "MAX_NORMAL_ORDER=3,MAX_SKEW_ORDER=3": lambda n: n <= 3,
    }
    ATOL = 1e-12
    SPLIT = 1e-7
    P_ATOL = 2e-13


    def steer_oracle(initial: dict[str, np.ndarray], main_order: int, strength: float, keep: set[int]) -> np.ndarray:
        """Exit (x, xp, y, yp) from the independent DOP853 Lorentz integrator for kept steering orders."""
        harmonics = tuple(
            (n, a) for n, a in zip(STEER_ORDERS, STEER_NORMAL, strict=True) if n in keep
        )
        state = straight_body(
            canonical(initial),
            initial,
            main_order,
            strength,
            LENGTH,
            factor=1.0,
            kick=(HKICK, VKICK),
            harmonics=harmonics,
        )
        res = observable(state, initial)
        if not np.all(np.isfinite(res)):
            raise RuntimeError("Independent steering oracle returned nonfinite values")
        return res


    def track(
        mode: str,
        kind: str,
        cutoff: str,
        body_labels: list[int] | None,
        initial: dict[str, np.ndarray],
    ) -> np.ndarray:
        _, main_param, strength, body_param, steer_param = ELEMENTS[kind]
        body_clause = f',{body_param}="body.sdds"' if body_labels is not None else ""
        cut_clause = f",{cutoff}" if cutoff else ""
        lattice = (
            f"E: {kind},L={LENGTH},{main_param}={strength},HKICK={HKICK},VKICK={VKICK},"
            f'N_SLICES=96,INTEGRATION_ORDER=4{cut_clause}{body_clause},{steer_param}="steer.sdds",'
            "SYNCH_RAD=0,ISR=0\n"
            "BL: LINE=(E)\n"
        )
        deck = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds, "
            "random_number_seed=753219 &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        files = {
            "lattice.lte": lattice,
            "run.ele": deck,
            "steer.sdds": table_text(STEER_ORDERS, STEER_NORMAL),
        }
        if body_labels is not None:
            files["body.sdds"] = table_text(body_labels, [0.0, 0.0], [0.0, 0.0])
        out = particles(run(files, mode, {"beam.sdds": initial})["out.sdds"])
        if len(out["p"]) != len(initial["p"]):
            raise RuntimeError(f"{mode} {kind}: unexpected particle loss")
        if not np.allclose(out["p"], initial["p"], rtol=0, atol=P_ATOL, equal_nan=False):
            raise RuntimeError(f"{mode} {kind}: momentum not conserved")
        return np.column_stack((out["x"], out["xp"], out["y"], out["yp"]))


    def main() -> None:
        defect = False
        initial = beam()

        for mode in modes():
            for kind, (main_order, _, strength, _, _) in ELEMENTS.items():
                # Control 1: no cutoffs and no body file must match all steering orders retained.
                exp_all = steer_oracle(initial, main_order, strength, set(STEER_ORDERS))
                obs_nocut = track(mode, kind, "", None, initial)
                err_nc = float(np.max(np.abs(obs_nocut - exp_all)))
                print(
                    f"{mode} {kind} no-cutoff no-body (control): last_xp={obs_nocut[-1, 1]:.10g} "
                    f"expected={exp_all[-1, 1]:.10g} max|diff|={err_nc:.4g} (DOP853 Lorentz)"
                )
                if err_nc > ATOL:
                    raise RuntimeError(f"Control failed: {mode} {kind} no-cutoff err={err_nc}")

                # Relabelled zero-amplitude body file under MIN and MAX cutoffs.
                for cutoff, passes in CUTOFFS.items():
                    keep_filtered = {n for n in STEER_ORDERS if passes(n)}
                    exp_filt = steer_oracle(initial, main_order, strength, keep_filtered)
                    obs_aligned = None
                    for name, labels in BODY_LABELS.items():
                        obs = track(mode, kind, cutoff, labels, initial)
                        err_filt = float(np.max(np.abs(obs - exp_filt)))
                        err_all = float(np.max(np.abs(obs - exp_all)))
                        by_body = {
                            n for n, label in zip(STEER_ORDERS, labels, strict=True) if passes(label)
                        }
                        exp_body = steer_oracle(initial, main_order, strength, by_body)
                        err_body = float(np.max(np.abs(obs - exp_body)))
                        print(
                            f"{mode} {kind} {cutoff} body {name}: last_xp={obs[-1, 1]:.10g} "
                            f"expected_filtered={exp_filt[-1, 1]:.10g} max|diff|={err_filt:.4g} "
                            f"body_model_diff={err_body:.4g} (DOP853 Lorentz)"
                        )
                        if name.startswith("aligned"):
                            obs_aligned = obs
                            # Aligned labels match either filtered (cutoffs apply) or unfiltered (body-only cutoffs).
                            if min(err_filt, err_all) > ATOL:
                                raise RuntimeError(f"Control failed: {mode} {kind} {cutoff} aligned")
                        else:
                            assert obs_aligned is not None
                            invariance_err = float(np.max(np.abs(obs - obs_aligned)))
                            if invariance_err > ATOL:
                                if invariance_err <= SPLIT:
                                    raise RuntimeError(f"Unresolved discrepancy: {mode} {kind} {name}")
                                if err_body > ATOL:
                                    raise RuntimeError(
                                        f"Result matches neither invariant nor body-label model: {err_body}"
                                    )
                                defect = True

                # No body file + MIN cutoff: crashes with SIGSEGV due to NULL totalMult->order dereference.
                cutoff_min = "MIN_NORMAL_ORDER=3,MIN_SKEW_ORDER=3"
                exp_min = steer_oracle(initial, main_order, strength, {4})
                try:
                    obs_nb = track(mode, kind, cutoff_min, None, initial)
                    err_nb = min(
                        float(np.max(np.abs(obs_nb - exp_min))),
                        float(np.max(np.abs(obs_nb - exp_all))),
                    )
                    print(
                        f"{mode} {kind} {cutoff_min} no-body: survived max|diff|={err_nb:.4g} "
                        "(fixed: no crash)"
                    )
                    if err_nb > ATOL:
                        defect = True
                except RunFailure as exc:
                    low = exc.log.lower()
                    is_sigsegv = "sigsegv" in low or "segmentation" in low or "signal 11" in low
                    is_mpi_crash = mode == "mpi" and "mpi_abort" in low and "tracking 12 particles" in low
                    print(
                        f"{mode} {kind} {cutoff_min} no-body: CRASH status={exc.status} "
                        f"sigsegv={is_sigsegv or is_mpi_crash} expected=clean run without crash (NULL totalMult->order)"
                    )
                    if not (is_sigsegv or is_mpi_crash):
                        raise RuntimeError(f"Unexpected non-SIGSEGV failure:\n{exc.log[-600:]}") from exc
                    defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

