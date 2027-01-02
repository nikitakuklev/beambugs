---
title: "IO-20: sdds_beam discards input particle spins with reuse_bunch=1 and on duplicated particles"
hide:
  - toc
---

# IO-20 — sdds_beam discards input particle spins with reuse_bunch=1 and on duplicated particles

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/elegant.c:1076–1079](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L1076-L1079)<br>[src/track.h:85–99](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track.h#L85-L99)<br>[src/sdds_beam.c:977–990](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L977-L990)<br>[src/sdds_beam.c:1127–1138](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L1127-L1138)<br>[src/sdds_beam.c:159–167](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L159-L167)<br>[src/sdds_beam.c:239–244](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L239-L244)<br>[src/sdds_beam.c:443–451](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L443-L451)<br>[src/sdds_beam.c:736–737](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L736-L737)<br>[src/sdds_beam.c:598–599](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L598-L599)<br>[src/sdds_beam.c:488–491](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L488-L491)<br>[src/sdds_beam.c:509–519](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/sdds_beam.c#L509-L519)<br>[doc/elegant.tex:7573–7574](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7573-L7574)<br>[doc/elegant.tex:7722–7725](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7722-L7725)<br>[doc/elegant.tex:7747–7757](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7747-L7757) |

When `spin_tracking = 1` and `sdds_beam` loads particle spins (`spx`, `spy`, `spz`) from an SDDS file, setting `reuse_bunch = 1` with the default `save_initial_coordinates = 1` zeroes every particle's spin vector on the first and all subsequent steps, reducing spin magnitude |s| from 1 to 0. Setting `n_duplicates > 0` likewise leaves every duplicated particle with zero spin while preserving the original particles' spins. Through a field-free drift, spin components are conserved and remain equal to the input values. Default single-use loading, `reuse_bunch = 1` with `save_initial_coordinates = 0`, and `bunched_beam` spin generation preserve every spin vector in both serial and parallel runs.

Run `python IO-20.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-20.py"

    [Download IO-20.py](IO-20.py)

    ```python
    """IO-20: sdds_beam discards input particle spins with reuse_bunch=1 and on duplicated particles

    When `spin_tracking = 1` and `sdds_beam` loads particle spins (`spx`, `spy`, `spz`) from an SDDS file, setting `reuse_bunch = 1` with the default `save_initial_coordinates = 1` zeroes every particle's spin vector on the first and all subsequent steps, reducing spin magnitude |s| from 1 to 0. Setting `n_duplicates > 0` likewise leaves every duplicated particle with zero spin while preserving the original particles' spins. Through a field-free drift, spin components are conserved and remain equal to the input values. Default single-use loading, `reuse_bunch = 1` with `save_initial_coordinates = 0`, and `bunched_beam` spin generation preserve every spin vector in both serial and parallel runs.

    The script tracks six particles with distinct unit spin vectors through a 0.5 m exact drift with spin_tracking = 1 using sdds_beam in serial and, with --mpi, three-rank Pelegant. It checks reuse_bunch = 1 over two steps and n_duplicates = 2 (both with default save_initial_coordinates = 1 and save_initial_coordinates = 0) against the exact drift invariant s_out = s_in. Default sdds_beam, reuse_bunch = 1 with save_initial_coordinates = 0, and bunched_beam are the controls.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0
    DRIFT_L = 0.5
    # Six distinct unit spin vectors (exact rational components, |s| = 1).
    SPINS = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.6, 0.8, 0.0],
            [0.0, 0.6, -0.8],
            [0.36, -0.48, 0.8],
        ],
        dtype=float,
    )
    X0 = np.array([1e-4, 2e-4, 3e-4, 4e-4, 5e-4, 6e-4], dtype=float)
    PIDS = np.arange(1, len(X0) + 1, dtype=np.int32)
    LATTICE = f"D: EDRIFT, L={DRIFT_L}\nBL: LINE=(D)\n"
    ATOL = 1e-14


    def make_beam() -> dict[str, np.ndarray]:
        n = len(X0)
        return {
            "x": X0.copy(),
            "xp": np.zeros(n),
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": PIDS.copy(),
            "spx": SPINS[:, 0].copy(),
            "spy": SPINS[:, 1].copy(),
            "spz": SPINS[:, 2].copy(),
        }


    def make_deck(n_steps: int, beam_cmd: str) -> str:
        return (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0}, "
            "output=out.sdds, spin_tracking=1, random_number_seed=12345 &end\n"
            f"&run_control n_steps={n_steps} &end\n"
            f"{beam_cmd}\n"
            "&track soft_failure=0 &end\n"
        )


    def spin_matrix(data: dict[str, np.ndarray]) -> np.ndarray:
        for col in ("spx", "spy", "spz"):
            if col not in data:
                raise RuntimeError(f"Output missing spin column {col}")
        return np.column_stack([data["spx"], data["spy"], data["spz"]])


    def main() -> None:
        defect = False
        cases = (
            ("default (control)", 1, "&sdds_beam input=beam.sdds &end", 1, True),
            (
                "reuse_bunch=1, save_initial_coordinates=0 (control)",
                2,
                "&sdds_beam input=beam.sdds, reuse_bunch=1, save_initial_coordinates=0 &end",
                1,
                True,
            ),
            (
                "reuse_bunch=1 (default save_initial_coordinates=1)",
                2,
                "&sdds_beam input=beam.sdds, reuse_bunch=1 &end",
                1,
                False,
            ),
            (
                "n_duplicates=2",
                1,
                "&sdds_beam input=beam.sdds, n_duplicates=2, duplicate_stagger[0]=1e-5 &end",
                3,
                False,
            ),
            (
                "n_duplicates=2, save_initial_coordinates=0",
                1,
                (
                    "&sdds_beam input=beam.sdds, n_duplicates=2, save_initial_coordinates=0, "
                    "duplicate_stagger[0]=1e-5 &end"
                ),
                3,
                False,
            ),
        )

        for mode in modes():
            # bunched_beam control: uniform unit spin preserved across steps.
            b_spin = np.array([0.6, 0.8, 0.0])
            b_cmd = (
                "&bunched_beam n_particles_per_bunch=6, one_random_bunch=1, "
                "emit_x=1e-9, emit_y=1e-9, beta_x=1, beta_y=1, "
                "spin[0]=0.6, 0.8, 0.0 &end"
            )
            res = run(
                {"line.lte": LATTICE, "run.ele": make_deck(2, b_cmd)},
                mode=mode,
                outputs=("out.sdds",),
            )
            out = res["out.sdds"]
            if out.n_pages != 2:
                raise RuntimeError(f"{mode} bunched_beam control: expected 2 pages, got {out.n_pages}")
            for page in range(2):
                data = particles(out, page=page)
                obs = spin_matrix(data)
                exp = np.broadcast_to(b_spin, obs.shape)
                max_err = float(np.max(np.abs(obs - exp)))
                if max_err > ATOL:
                    raise RuntimeError(
                        f"{mode} bunched_beam control step {page + 1} failed: max_err={max_err}"
                    )
            print(
                f"{mode} bunched_beam spin (control): steps=2 max_spin_err={max_err:.3g} "
                "expected=0 (field-free drift preserves spin)"
            )

            for label, n_steps, beam_cmd, mult, control in cases:
                res = run(
                    {"line.lte": LATTICE, "run.ele": make_deck(n_steps, beam_cmd)},
                    mode=mode,
                    beams={"beam.sdds": make_beam()},
                    outputs=("out.sdds",),
                )
                out = res["out.sdds"]
                if out.n_pages != n_steps:
                    raise RuntimeError(f"{mode} {label}: expected {n_steps} pages, got {out.n_pages}")
                exp_spins = np.vstack([SPINS] * mult)
                exp_pids = np.concatenate([PIDS + k * len(X0) for k in range(mult)])
                exp_x = np.concatenate([X0 + (1e-5 * k if mult > 1 else 0.0) for k in range(mult)])

                for page in range(n_steps):
                    data = particles(out, page=page)
                    if not np.array_equal(data["particleID"], exp_pids):
                        raise RuntimeError(f"{mode} {label} step {page + 1}: unexpected particleIDs")
                    if not np.allclose(data["x"], exp_x, rtol=0, atol=1e-15):
                        raise RuntimeError(f"{mode} {label} step {page + 1}: drift x mismatch")
                    obs = spin_matrix(data)
                    norms = np.linalg.norm(obs, axis=1)
                    orig_norms = norms[: len(X0)]
                    dup_norms = norms[len(X0) :]
                    max_err = float(np.max(np.abs(obs - exp_spins)))
                    ok = max_err <= ATOL
                    extra = (
                        f" orig_|s|=[{orig_norms.min():.4g},{orig_norms.max():.4g}]"
                        f" dup_|s|=[{dup_norms.min():.4g},{dup_norms.max():.4g}]"
                        if mult > 1
                        else f" |s|=[{norms.min():.4g},{norms.max():.4g}]"
                    )
                    print(
                        f"{mode} {label} step {page + 1}: observed{extra} max_spin_err={max_err:.4g} "
                        "expected=|s|=1 max_spin_err=0 (field-free drift preserves input spins)"
                    )
                    if control and not ok:
                        raise RuntimeError(f"{mode} {label} step {page + 1}: control failed")
                    if not control:
                        defect |= not ok

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

