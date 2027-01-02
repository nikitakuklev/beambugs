---
title: "IO-27: sdds_beam n_duplicates copies raw (t, p) into (s, δ), compounds count and stagger across calls, and overruns beam->original"
hide:
  - toc
---

# IO-27 — sdds_beam n_duplicates copies raw (t, p) into (s, δ), compounds count and stagger across calls, and overruns beam->original

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/sdds_beam.c:159–168](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L159-L168)<br>[src/elegant.c:1277–1280](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L1277-L1280)<br>[src/sdds_beam.c:239–244](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L239-L244)<br>[src/sdds_beam.c:274–279](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L274-L279)<br>[src/sdds_beam.c:475–530](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L475-L530)<br>[src/elegant.c:1351–1357](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L1351-L1357)<br>[src/elegant.c:1516–1525](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L1516-L1525)<br>[src/sdds_beam.c:725–738](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L725-L738)<br>[doc/elegant.tex:7754–7762](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7754-L7762) |

In `sdds_beam` with `n_duplicates > 0`, three coupled faults affect serial Elegant and Pelegant. Whenever `beam->particle` differs from `beam->original` (default `correct`, or `reuse_bunch=1, sample_interval=2`), duplicates copy raw arrival time t and momentum p into path length s and momentum offset δ, launching reference p₀ = 2000 mₑc duplicates at 4.002×10⁶ mₑc and dropping t = 10.00 ns. Each call increments `n_duplicates` and scales `duplicate_stagger[4]` by βc (β = v/c) in place, turning 6 particles (`n_duplicates=1`, 1.000 ns stagger) into 12, 18 and 24 spanning 1.000 ns, 0.5996 s and 2.696×10⁸ s over three steps. Under `reuse_bunch=1` (`save_initial_coordinates=1`), saving overruns `beam->original` (NULL abort, SIGSEGV or `MPI_ABORT`); single-step tracking without `correct` or with `start_from_centroid=0` succeeds.

Run `python IO-27.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-27.py"

    [Download IO-27.py](IO-27.py)

    ```python
    """IO-27: sdds_beam n_duplicates copies raw (t, p) into (s, δ), compounds count and stagger across calls, and overruns beam->original

    In `sdds_beam` with `n_duplicates > 0`, three coupled faults affect serial Elegant and Pelegant. Whenever `beam->particle` differs from `beam->original` (default `correct`, or `reuse_bunch=1, sample_interval=2`), duplicates copy raw arrival time t and momentum p into path length s and momentum offset δ, launching reference p₀ = 2000 mₑc duplicates at 4.002×10⁶ mₑc and dropping t = 10.00 ns. Each call increments `n_duplicates` and scales `duplicate_stagger[4]` by βc (β = v/c) in place, turning 6 particles (`n_duplicates=1`, 1.000 ns stagger) into 12, 18 and 24 spanning 1.000 ns, 0.5996 s and 2.696×10⁸ s over three steps. Under `reuse_bunch=1` (`save_initial_coordinates=1`), saving overruns `beam->original` (NULL abort, SIGSEGV or `MPI_ABORT`); single-step tracking without `correct` or with `start_from_centroid=0` succeeds.

    The script tracks deterministic particles at p₀ = 2000 mₑc and t₀ = 10.00 ns with `n_duplicates=1` and `duplicate_stagger[4]=1e-9` through a 0.5 m exact drift (and a drift–corrector–monitor line for `correct`) in serial and, with `--mpi`, three-rank Pelegant. It checks clean controls without `correct` and with `start_from_centroid=0`, then demonstrates all three faults: raw `(t, p)` duplication under `sample_interval=2` and default `correct`, count and stagger compounding under `save_initial_coordinates=0` reuse and `track_pages_separately=1`, and `beam->original` overruns for even (n₀ = 6) and odd (n₀ = 7) bunch sizes under default `reuse_bunch=1`.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    P0 = 2000.0
    C_MKS = 299792458.0
    BETA0 = P0 / math.hypot(P0, 1.0)
    DRIFT_L = 0.5
    T0 = 1e-8  # 10.00 ns input arrival time
    DT_STAG = 1e-9  # 1.000 ns requested duplicate time stagger

    L_DRIFT = f"D: EDRIFT, L={DRIFT_L}\nBL: LINE=(D)\n"
    L_CORR = """\
    D1: EDRIFT, L=0.25
    H1: HKICK, L=0.0
    V1: VKICK, L=0.0
    D2: EDRIFT, L=0.25
    M1: MONI
    BL: LINE=(D1, H1, V1, D2, M1)
    """


    def make_beam(n: int, t0: float = T0) -> dict[str, np.ndarray]:
        return {
            "x": np.linspace(1e-4, 1e-4 * n, n),
            "xp": np.zeros(n),
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.full(n, t0),
            "p": np.full(n, P0),
            "particleID": np.arange(1, n + 1, dtype=np.int32),
        }


    def make_deck(n_steps: int, beam_cmd: str, corr_cmd: str = "") -> str:
        return (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0}, "
            "output=out.sdds, random_number_seed=12345 &end\n"
            f"&run_control n_steps={n_steps} &end\n"
            f"{corr_cmd}"
            f"{beam_cmd}\n"
            "&track soft_failure=0 &end\n"
        )


    def drift_time(p: np.ndarray) -> np.ndarray:
        beta = p / np.hypot(p, 1.0)
        return DRIFT_L / (beta * C_MKS)


    def main() -> None:
        defect = False
        p_corrupt_expected = P0 * (1.0 + P0)
        beta_c = BETA0 * C_MKS

        for mode in modes():
            # Control 1: single step, no &correct, reuse_bunch=0.
            r1 = run(
                {
                    "line.lte": L_DRIFT,
                    "run.ele": make_deck(
                        1,
                        f"&sdds_beam input=beam.sdds, n_duplicates=1, duplicate_stagger[4]={DT_STAG} &end",
                    ),
                },
                mode=mode,
                beams={"beam.sdds": make_beam(6)},
                outputs=("out.sdds",),
            )
            d1 = particles(r1["out.sdds"], 0)
            t_in1 = d1["t"] - drift_time(d1["p"])
            if len(d1["p"]) != 12:
                raise RuntimeError(f"{mode} control 1: expected 12 particles, got {len(d1['p'])}")
            np.testing.assert_allclose(d1["p"], P0, rtol=1e-13, atol=0.0)
            np.testing.assert_allclose(t_in1[:6], T0, rtol=1e-12, atol=1e-18)
            np.testing.assert_allclose(t_in1[6:], T0 + DT_STAG, rtol=1e-12, atol=1e-18)
            print(
                f"{mode} control (no correct, single step): n={len(d1['p'])} "
                f"p={d1['p'][0]:.6g} t_orig={t_in1[0]:.6g} s t_dup={t_in1[6]:.6g} s "
                f"(expected n=12 p={P0:.6g} t_orig={T0:.6g} s t_dup={T0 + DT_STAG:.6g} s)"
            )

            # Control 2: single step, &correct with start_from_centroid=0.
            r2 = run(
                {
                    "line.lte": L_CORR,
                    "run.ele": make_deck(
                        1,
                        f"&sdds_beam input=beam.sdds, n_duplicates=1, duplicate_stagger[4]={DT_STAG} &end",
                        '&correct mode="trajectory", start_from_centroid=0 &end\n',
                    ),
                },
                mode=mode,
                beams={"beam.sdds": make_beam(6)},
                outputs=("out.sdds",),
            )
            d2 = particles(r2["out.sdds"], 0)
            t_in2 = d2["t"] - drift_time(d2["p"])
            if len(d2["p"]) != 12:
                raise RuntimeError(f"{mode} control 2: expected 12 particles, got {len(d2['p'])}")
            np.testing.assert_allclose(d2["p"], P0, rtol=1e-13, atol=0.0)
            np.testing.assert_allclose(t_in2[:6], T0, rtol=1e-12, atol=1e-18)
            np.testing.assert_allclose(t_in2[6:], T0 + DT_STAG, rtol=1e-12, atol=1e-18)
            print(
                f"{mode} control (correct start_from_centroid=0): n={len(d2['p'])} "
                f"p={d2['p'][0]:.6g} dt_dup={t_in2[6] - t_in2[0]:.6g} s "
                f"(expected n=12 p={P0:.6g} dt_dup={DT_STAG:.6g} s)"
            )

            # Fault (a) isolated: reuse_bunch=1, sample_interval=2, 8 particles (4 per worker -> 2 kept -> 4 <= 4).
            ra = run(
                {
                    "line.lte": L_DRIFT,
                    "run.ele": make_deck(
                        1,
                        (
                            "&sdds_beam input=beam.sdds, reuse_bunch=1, sample_interval=2, "
                            f"n_duplicates=1, duplicate_stagger[4]={DT_STAG} &end"
                        ),
                    ),
                },
                mode=mode,
                beams={"beam.sdds": make_beam(8)},
                outputs=("out.sdds",),
            )
            da = particles(ra["out.sdds"], 0)
            t_ina = da["t"] - drift_time(da["p"])
            # Separate originals and duplicates by momentum (particleIDs collide because :516 also reads original[]).
            orig_mask = np.isclose(da["p"], P0, rtol=1e-9)
            dup_mask = ~orig_mask
            p_dup_a = float(np.mean(da["p"][dup_mask]))
            t_dup_a = float(np.mean(t_ina[dup_mask]))
            t_orig_a = float(np.mean(t_ina[orig_mask]))
            print(
                f"{mode} fault (a) isolated (reuse_bunch=1, sample_interval=2): "
                f"n={len(da['p'])} n_corrupt={int(np.sum(dup_mask))} "
                f"p_dup={p_dup_a:.6g} (expected {P0:.6g}; raw-p formula {p_corrupt_expected:.6g}) "
                f"t_orig={t_orig_a:.6g} s t_dup={t_dup_a:.6g} s (expected {T0 + DT_STAG:.6g} s)"
            )
            defect |= (
                int(np.sum(dup_mask)) == 4
                and math.isclose(p_dup_a, p_corrupt_expected, rel_tol=1e-9)
                and math.isclose(t_dup_a, DT_STAG, rel_tol=1e-6)
            )

            # Fault (a)+(b) under default &correct (start_from_centroid=1, reuse_bunch=0).
            rc = run(
                {
                    "line.lte": L_CORR,
                    "run.ele": make_deck(
                        1,
                        f"&sdds_beam input=beam.sdds, n_duplicates=1, duplicate_stagger[4]={DT_STAG} &end",
                        '&correct mode="trajectory" &end\n',
                    ),
                },
                mode=mode,
                beams={"beam.sdds": make_beam(6)},
                outputs=("out.sdds",),
            )
            dc = particles(rc["out.sdds"], 0)
            t_inc = dc["t"] - drift_time(dc["p"])
            p_dup_c = float(np.mean(dc["p"][6:]))
            dt_dup1_c = float(t_inc[6] - t_inc[0])
            dt_dup2_c = float(t_inc[12] - t_inc[0])
            print(
                f"{mode} fault (a)+(b) default &correct: n={len(dc['p'])} (expected 12) "
                f"p_dup={p_dup_c:.6g} (expected {P0:.6g}) "
                f"dt_dup=({dt_dup1_c:.6g}, {dt_dup2_c:.6g}) s (expected {DT_STAG:.6g} s)"
            )
            defect |= (
                len(dc["p"]) == 18
                and math.isclose(p_dup_c, p_corrupt_expected, rel_tol=1e-9)
                and math.isclose(dt_dup1_c, beta_c * DT_STAG, rel_tol=1e-4)
            )

            # Fault (b): in-place mutation of n_duplicates and duplicate_stagger[4] across calls.
            for label, n_steps, beam_cmd, beam_data in (
                (
                    "reuse_bunch=1, save_initial_coordinates=0",
                    3,
                    (
                        "&sdds_beam input=beam.sdds, reuse_bunch=1, save_initial_coordinates=0, "
                        f"n_duplicates=1, duplicate_stagger[4]={DT_STAG} &end"
                    ),
                    make_beam(6, t0=0.0),
                ),
                (
                    "track_pages_separately=1",
                    3,
                    (
                        "&sdds_beam input=beam.sdds, track_pages_separately=1, "
                        f"n_duplicates=1, duplicate_stagger[4]={DT_STAG} &end"
                    ),
                    [make_beam(6, t0=0.0), make_beam(6, t0=0.0), make_beam(6, t0=0.0)],
                ),
            ):
                rb = run(
                    {"line.lte": L_DRIFT, "run.ele": make_deck(n_steps, beam_cmd)},
                    mode=mode,
                    beams={"beam.sdds": beam_data},
                    outputs=("out.sdds",),
                )
                counts = []
                spans = []
                for pg in range(n_steps):
                    db = particles(rb["out.sdds"], pg)
                    counts.append(len(db["p"]))
                    spans.append(float(db["t"].max() - db["t"].min()))
                exp_bug_spans = [DT_STAG, 2.0 * beta_c * DT_STAG, 3.0 * (beta_c**2) * DT_STAG]
                print(
                    f"{mode} fault (b) {label}: "
                    f"observed counts={counts} spans={[f'{s:.4g}' for s in spans]} s, "
                    f"expected counts=[12, 12, 12] spans=['1e-09', '1e-09', '1e-09'] s "
                    f"(compounding law {[f'{s:.4g}' for s in exp_bug_spans]} s)"
                )
                defect |= counts == [12, 18, 24] and all(
                    math.isclose(o, e, rel_tol=1e-4) for o, e in zip(spans, exp_bug_spans, strict=True)
                )

            # Fault (c): reuse_bunch=1 with default save_initial_coordinates=1 overruns beam->original.
            for n0 in (6, 7):
                try:
                    run(
                        {
                            "line.lte": L_DRIFT,
                            "run.ele": make_deck(
                                2,
                                (
                                    "&sdds_beam input=beam.sdds, reuse_bunch=1, "
                                    f"n_duplicates=1, duplicate_stagger[4]={DT_STAG} &end"
                                ),
                            ),
                        },
                        mode=mode,
                        beams={"beam.sdds": make_beam(n0)},
                        outputs=("out.sdds",),
                    )
                except RunFailure as exc:
                    if mode == "serial":
                        if n0 == 6:
                            matched = f"beam->original[{n0}] is NULL (new_sdds_beam.4)" in exc.log
                            kind = "NULL-pointer error (new_sdds_beam.4)" if matched else f"exit {exc.status}"
                        else:
                            matched = "SIGSEGV" in exc.log or "Segmentation fault" in exc.log or exc.status < 0
                            kind = "SIGSEGV" if matched else f"exit {exc.status}"
                    else:
                        matched = "abort" in exc.log.lower() or "SIGSEGV" in exc.log or exc.status != 0
                        kind = "MPI_ABORT" if matched else f"exit {exc.status}"
                    print(
                        f"{mode} fault (c) reuse_bunch=1 n0={n0}: "
                        f"observed=exit {exc.status} ({kind}), "
                        f"expected=exit 0 tracking {2 * n0} particles per step"
                    )
                    defect |= matched
                else:
                    print(f"{mode} fault (c) reuse_bunch=1 n0={n0}: observed=exit 0 (unexpected)")

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">beam->original overrun under reuse_bunch=1 and n_duplicates>0</small> | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Found<br><small class="bb-scope">raw (t, p) copy into (s, delta), in-place mutation of n_duplicates and duplicate_stagger, and odd-n0 SIGSEGV</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial, Valgrind and 2-to-3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 2-to-3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

