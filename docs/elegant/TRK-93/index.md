---
title: "TRK-93: The multipole-file cache matches on file name only, so a file used as both steering and systematic data crashes or applies the wrong transformation"
hide:
  - toc
---

# TRK-93 — The multipole-file cache matches on file name only, so a file used as both steering and systematic data crashes or applies the wrong transformation

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [cache lookup and store, src/multipole.c:81–105](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L81-L105)<br>[cache hit return, src/multipole.c:124–127](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L124-L127)<br>[role-dependent processing, src/multipole.c:223–283](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L223-L283)<br>[steering array write, src/multipole.c:1848–1861](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1848-L1861)<br>[multipole table formats, doc/kquad.tex:16–56](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L16-L56) |

The multipole-file cache matches stored datasets on file name alone, ignoring whether the file was loaded as steering data or as systematic multipole data. When one `KQUAD` loads a file for `SYSTEMATIC_MULTIPOLES` and a downstream `KQUAD` loads the same file name for `STEERING_MULTIPOLES`, the cached record lacks allocated steering arrays and tracking aborts with `SIGSEGV`. In the reverse order, tracking finishes cleanly, but the downstream systematic element inherits steering-transformed skew entries (−1)^(n/2) times the normal column instead of the file's `skew` column, shifting the exit horizontal slope x′ of a 500.0 mₑc electron at (4.000, 3.000) mm by 20.08 µrad. Byte-identical separate files and independent Lorentz integration establish the expected tracking.

Run `python TRK-93.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-93.py"

    [Download TRK-93.py](TRK-93.py)

    ```python
    """TRK-93: The multipole-file cache matches on file name only, so a file used as both steering and systematic data crashes or applies the wrong transformation

    The multipole-file cache matches stored datasets on file name alone, ignoring whether the file was loaded as steering data or as systematic multipole data. When one `KQUAD` loads a file for `SYSTEMATIC_MULTIPOLES` and a downstream `KQUAD` loads the same file name for `STEERING_MULTIPOLES`, the cached record lacks allocated steering arrays and tracking aborts with `SIGSEGV`. In the reverse order, tracking finishes cleanly, but the downstream systematic element inherits steering-transformed skew entries (−1)^(n/2) times the normal column instead of the file's `skew` column, shifting the exit horizontal slope x′ of a 500.0 mₑc electron at (4.000, 3.000) mm by 20.08 µrad. Byte-identical separate files and independent Lorentz integration establish the expected tracking.

    The script tracks six electrons through two `KQUAD` magnets using one inline multipole file with even orders 2 and 4 and distinct `normal` and `skew` columns, comparing shared file names against byte-identical separate files and independent SciPy DOP853 Lorentz integration. It tests both element orderings: systematic before steering (catching the crash when it occurs) and steering before systematic (comparing the exit slopes against both the separate-file control and a table whose skew column is explicitly replaced by steering-transformed values).
    """

    from __future__ import annotations

    import sys
    from math import factorial

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict
    from scipy.integrate import solve_ivp

    P0 = 500.0  # reference momentum, units of m_e c
    LENGTH = 0.25  # m
    K1 = 1.2  # m^-2
    HKICK = 1.0e-3  # rad
    VKICK = -8.0e-4  # rad
    RADIUS = 0.025  # m
    ORDERS = (2, 4)
    NORMAL = (0.04, -0.02)
    SKEW = (0.03, 0.025)
    N_PART = 6
    TOL = 1e-11


    def make_beam() -> dict[str, np.ndarray]:
        return {
            "x": np.array([4e-3, -3e-3, 5e-3, -4e-3, 2e-3, 0.0]),
            "xp": np.array([0.0, 2e-4, -1e-4, 1e-4, -2e-4, 0.0]),
            "y": np.array([3e-3, -4e-3, 2e-3, -2e-3, 3e-3, 0.0]),
            "yp": np.array([0.0, -1e-4, 2e-4, -2e-4, 1e-4, 0.0]),
            "t": np.zeros(N_PART),
            "p": np.full(N_PART, P0),
            "particleID": np.arange(1, N_PART + 1),
        }


    def mult_table(orders, normal, skew) -> str:
        rows = "".join(
            f"{n} {a!r} {b!r}\n" for n, a, b in zip(orders, normal, skew, strict=True)
        )
        return (
            "SDDS1\n"
            '&parameter name=referenceRadius, type=double, units="m" &end\n'
            "&column name=order, type=long &end\n"
            "&column name=normal, type=double &end\n"
            "&column name=skew, type=double &end\n"
            "&data mode=ascii &end\n"
            f"{RADIUS!r}\n{len(orders)}\n{rows}"
        )


    def integrate_kquad(
        state: np.ndarray,
        ratio: np.ndarray,
        *,
        sys_ab: tuple[tuple[float, ...], tuple[float, ...]] | None = None,
        steer_a: tuple[float, ...] | None = None,
    ) -> np.ndarray:
        """Independent DOP853 Lorentz integration of one KQUAD with optional systematic or steering table."""
        sys_kj = []
        if sys_ab is not None:
            for n, an, bn in zip(ORDERS, sys_ab[0], sys_ab[1], strict=True):
                scale = factorial(n) / RADIUS**n * (K1 * RADIUS)
                sys_kj.append((n, an * scale, bn * scale))
        steer_kj = []
        if steer_a is not None:
            for n, an in zip(ORDERS, steer_a, strict=True):
                bn = an * (-1) ** (n // 2)
                scale = -factorial(n) / RADIUS**n / LENGTH
                steer_kj.append((n, an * scale * HKICK, bn * scale * VKICK))

        def rhs(_, flat):
            x, y, qx, qy = flat.reshape(4, N_PART)
            z = x + 1j * y
            field = K1 * z - (HKICK - 1j * VKICK) / LENGTH
            for n, kn, jn in sys_kj:
                field += (kn - 1j * jn) * z**n / factorial(n)
            for n, kn, jn in steer_kj:
                field += (kn - 1j * jn) * z**n / factorial(n)
            qs = np.sqrt(ratio**2 - qx**2 - qy**2)
            return np.stack((qx / qs, qy / qs, -field.real, field.imag)).ravel()

        sol = solve_ivp(rhs, (0.0, LENGTH), state.ravel(), method="DOP853", rtol=3e-13, atol=1e-16)
        if not sol.success:
            raise RuntimeError(f"DOP853 integration failed: {sol.message}")
        return sol.y[:, -1].reshape(4, N_PART)


    def oracle_pair(
        beam: dict[str, np.ndarray],
        order_kind: str,
        sys_skew: tuple[float, ...] = SKEW,
    ) -> np.ndarray:
        """Integrate Q1 then Q2 for order_kind in ('sys_then_steer', 'steer_then_sys')."""
        ratio = beam["p"] / P0
        qs0 = ratio / np.sqrt(1.0 + beam["xp"] ** 2 + beam["yp"] ** 2)
        state = np.stack((beam["x"], beam["y"], qs0 * beam["xp"], qs0 * beam["yp"]))
        if order_kind == "sys_then_steer":
            state = integrate_kquad(state, ratio, sys_ab=(NORMAL, sys_skew))
            state = integrate_kquad(state, ratio, steer_a=NORMAL)
        else:
            state = integrate_kquad(state, ratio, steer_a=NORMAL)
            state = integrate_kquad(state, ratio, sys_ab=(NORMAL, sys_skew))
        x, y, qx, qy = state
        qs = np.sqrt(ratio**2 - qx**2 - qy**2)
        return np.column_stack((x, qx / qs, y, qy / qs))


    def coords_array(data: dict[str, np.ndarray]) -> np.ndarray:
        return np.column_stack([data[k] for k in ("x", "xp", "y", "yp")])


    def run_pair(
        mode: str,
        beam: dict[str, np.ndarray],
        order_kind: str,
        file1: str,
        file2: str,
        extra_files: dict[str, str],
    ):
        base = (
            f"L={LENGTH},K1={K1},HKICK={HKICK},VKICK={VKICK},"
            "N_SLICES=32,INTEGRATION_ORDER=6"
        )
        if order_kind == "sys_then_steer":
            lte = (
                f'Q1: KQUAD,{base},SYSTEMATIC_MULTIPOLES="{file1}"\n'
                f'Q2: KQUAD,{base},STEERING_MULTIPOLES="{file2}"\n'
                "BL: LINE=(Q1,Q2)\n"
            )
        else:
            lte = (
                f'Q1: KQUAD,{base},STEERING_MULTIPOLES="{file1}"\n'
                f'Q2: KQUAD,{base},SYSTEMATIC_MULTIPOLES="{file2}"\n'
                "BL: LINE=(Q1,Q2)\n"
            )
        ele = (
            f"&run_setup lattice=lattice.lte, use_beamline=BL, p_central={P0}, output=out.sdds &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        files = {"lattice.lte": lte, "run.ele": ele, **extra_files}
        return coords_array(particles(run(files, mode, {"beam.sdds": beam})["out.sdds"], page=0))


    def main() -> None:
        beam = make_beam()
        table_text = mult_table(ORDERS, NORMAL, SKEW)
        transformed_skew = tuple(a * (-1) ** (n // 2) for n, a in zip(ORDERS, NORMAL, strict=True))
        transformed_text = mult_table(ORDERS, NORMAL, transformed_skew)

        oracle_a = oracle_pair(beam, "sys_then_steer")
        oracle_b = oracle_pair(beam, "steer_then_sys")
        oracle_b_corrupted = oracle_pair(beam, "steer_then_sys", sys_skew=transformed_skew)
        failures: list[bool] = []

        for mode in modes():
            # Case A: systematic first, then steering with identical copy (control) vs same filename.
            ctrl_a = run_pair(
                mode,
                beam,
                "sys_then_steer",
                "shared.sdds",
                "copy.sdds",
                {"shared.sdds": table_text, "copy.sdds": table_text},
            )
            ctrl_a_err = float(np.max(np.abs(ctrl_a - oracle_a)))
            if ctrl_a_err > TOL:
                sys.exit(f"{mode}: sys->steer separate-file control disagreed with DOP853: {ctrl_a_err:.4g}")

            try:
                obs_a = run_pair(
                    mode,
                    beam,
                    "sys_then_steer",
                    "shared.sdds",
                    "shared.sdds",
                    {"shared.sdds": table_text},
                )
                diff_a = float(np.max(np.abs(obs_a - ctrl_a)))
                defect_a = diff_a > TOL
                print(
                    f"{mode} systematic->steering shared file: exited 0, "
                    f"max_diff_vs_copy={diff_a:.4g} (expected 0; control vs DOP853={ctrl_a_err:.4g})"
                )
            except RunFailure as err:
                if "SIGSEGV" in err.log or err.status in (-11, 139):
                    sig = "SIGSEGV"
                elif "MPI_ABORT" in err.log:
                    sig = "MPI_ABORT (worker SIGSEGV)"
                else:
                    sig = f"rc={err.status}"
                defect_a = True
                print(
                    f"{mode} systematic->steering shared file: CRASHED ({sig}, status={err.status}); "
                    f"separate-copy control succeeded: ray 0 xp={ctrl_a[0, 1]:.10g} "
                    f"(DOP853={oracle_a[0, 1]:.10g}, max_err={ctrl_a_err:.4g})"
                )
            failures.append(defect_a)

            # Case B: steering first, then systematic with identical copy (control) vs same filename.
            ctrl_b = run_pair(
                mode,
                beam,
                "steer_then_sys",
                "shared.sdds",
                "copy.sdds",
                {"shared.sdds": table_text, "copy.sdds": table_text},
            )
            ctrl_b_err = float(np.max(np.abs(ctrl_b - oracle_b)))
            if ctrl_b_err > TOL:
                sys.exit(f"{mode}: steer->sys separate-file control disagreed with DOP853: {ctrl_b_err:.4g}")

            obs_b = run_pair(
                mode,
                beam,
                "steer_then_sys",
                "shared.sdds",
                "shared.sdds",
                {"shared.sdds": table_text},
            )
            diff_b = float(np.max(np.abs(obs_b - ctrl_b)))
            defect_b = diff_b > TOL
            failures.append(defect_b)

            extra = ""
            if defect_b:
                mech = run_pair(
                    mode,
                    beam,
                    "steer_then_sys",
                    "shared.sdds",
                    "transformed.sdds",
                    {"shared.sdds": table_text, "transformed.sdds": transformed_text},
                )
                mech_diff = float(np.max(np.abs(obs_b - mech)))
                oracle_mech_diff = float(np.max(np.abs(obs_b - oracle_b_corrupted)))
                extra = (
                    f"; vs explicit bn=an*(-1)^(n/2) file={mech_diff:.4g}, "
                    f"vs corrupted DOP853={oracle_mech_diff:.4g}"
                )
            print(
                f"{mode} steering->systematic shared file (ray 0): "
                f"xp={obs_b[0, 1]:.10g} expected={ctrl_b[0, 1]:.10g} "
                f"yp={obs_b[0, 3]:.10g} expected={ctrl_b[0, 3]:.10g} "
                f"(DOP853 xp={oracle_b[0, 1]:.10g}, yp={oracle_b[0, 3]:.10g}); "
                f"max_diff={diff_b:.4g}{extra}"
            )

        verdict(any(failures))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

