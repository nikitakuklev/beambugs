---
title: "TRK-101: CSRCSBEND reports every interior aperture loss within one slice length of the bend entrance"
hide:
  - toc
---

# TRK-101 — CSRCSBEND reports every interior aperture loss within one slice length of the bend entrance

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [per-slice integration call, src/csbend.c:3417–3418](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3417-L3418)<br>[missing slice offset, src/csbend.c:3448–3449](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3448-L3449)<br>[GPU slice start, src/csbend.c:3375–3386](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3375-L3386)<br>[parity note, src/gpu/PARITY-VALIDATION.md:1230–1232](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/PARITY-VALIDATION.md#L1230-L1232)<br>[losses specification, doc/elegant.tex:7485–7491](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7485-L7491) |

Inside a symplectic `CSRCSBEND`, tracking calls the bend integrator one slice at a time and records each interior aperture loss at the bend entrance plus only that slice's offset, omitting prior slices. Every interior loss thus appears within one slice length Δs = L/N of the entrance, where L is bend length and N is `N_SLICES`. For a 2.000 m, 0.2000 rad bend at s = 1.000 m with a 6.000 mm half-aperture and N = 64 (Δs = 0.03125 m), four rays crossing at 1.300, 1.500, 1.751, and 2.156 m are all recorded at 1.031 m; at N = 256 the first moves to 1.008 m. `CSBEND` places each loss at the slice boundary past the exact crossing.

Run `python TRK-101.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-101.py"

    [Download TRK-101.py](TRK-101.py)

    ```python
    """TRK-101: CSRCSBEND reports every interior aperture loss within one slice length of the bend entrance

    Inside a symplectic `CSRCSBEND`, tracking calls the bend integrator one slice at a time and
    records each interior aperture loss at the bend entrance plus only that slice's offset, omitting
    prior slices. Every interior loss thus appears within one slice length Δs = L/N of the entrance,
    where L is bend length and N is `N_SLICES`. For a 2.000 m, 0.2000 rad bend at s = 1.000 m with a
    6.000 mm half-aperture and N = 64 (Δs = 0.03125 m), four rays crossing at 1.300, 1.500, 1.751, and
    2.156 m are all recorded at 1.031 m; at N = 256 the first moves to 1.008 m. `CSBEND` places each
    loss at the slice boundary past the exact crossing.

    The script tracks on-momentum rays launched through a 1.0 m drift and 6 mm `MAXAMP` into a 2.0 m,
    0.2 rad `CSRCSBEND` (`CSR=0`) in serial Elegant (and 3-rank Pelegant with `--mpi`), across
    `N_SLICES` = 16, 64, and 256 and across four rays with distinct interior crossings. Reported loss
    positions `s` are compared against exact uniform-field circular-orbit wall intersections and the
    identical `CSBEND` control.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0
    DRIFT_L = 1.0
    BEND_L = 2.0
    ANGLE = 0.2
    RHO = BEND_L / ANGLE
    X_MAX = 0.006
    # Four rays entering on axis (x0 = 0) with slopes that cross X_MAX = 6 mm at distinct
    # interior positions (~1.30, 1.50, 1.75, 2.20 m) along the 2 m bend starting at s = 1 m.
    XP_RAYS = np.array([0.020, 0.012, 0.008, 0.0052])


    def exact_crossing_s(xp0: float) -> float:
        """Exact arc position s where an on-momentum ray (x0=0, xp0) crosses X_MAX in a uniform bend.

        In the entrance (X, Z) frame with reference circle center (-rho, 0) and unit radial vector
        e_r(phi) = (cos phi, sin phi), the particle circle of radius rho has center offset
        d = (rho(1 - cos alpha0), rho sin alpha0) from (-rho, 0), where tan(alpha0) = xp0.
        The radial offset at reference angle phi is x(phi) = d.e_r + sqrt(rho^2 - |d|^2 + (d.e_r)^2) - rho.
        """
        alpha0 = math.atan(xp0)
        dx = RHO * (1.0 - math.cos(alpha0))
        dz = RHO * math.sin(alpha0)
        d2 = dx * dx + dz * dz

        def x_at(phi: float) -> float:
            dr = dx * math.cos(phi) + dz * math.sin(phi)
            return dr + math.sqrt(RHO * RHO - d2 + dr * dr) - RHO

        lo, hi = 0.0, ANGLE
        if x_at(hi) <= X_MAX:
            raise ValueError(f"ray xp0={xp0} does not cross X_MAX={X_MAX} within bend")
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if x_at(mid) < X_MAX:
                lo = mid
            else:
                hi = mid
        return DRIFT_L + RHO * 0.5 * (lo + hi)


    def run_losses(mode: str, element: str, n_slices: int, xps: np.ndarray) -> np.ndarray:
        """Track rays with initial slopes `xps` and return reported loss `s` ordered by particleID."""
        n = len(xps)
        # Launch at x0 = -DRIFT_L * xp0 so every ray drifts freely through the upstream drift and
        # reaches the MAXAMP and bend entrance (s = DRIFT_L) on axis (x = 0) with slope xp0.
        beam = {
            "x": -DRIFT_L * xps,
            "xp": xps,
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": np.arange(1, n + 1),
        }
        csr_opt = ",CSR=0,BINS=32" if element == "CSRCSBEND" else ""
        lte = (
            f"D: DRIF,L={DRIFT_L!r}\n"
            f"A: MAXAMP,X_MAX={X_MAX!r},Y_MAX=0.05\n"
            f"B: {element},L={BEND_L!r},ANGLE={ANGLE!r},N_SLICES={n_slices},INTEGRATION_ORDER=4,"
            f"EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,SYNCH_RAD=0,ISR=0{csr_opt}\n"
            "BL: LINE=(D,A,B)\n"
        )
        ele = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},"
            "output=out.sdds,losses=lost.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele},
            mode,
            {"beam.sdds": beam},
            outputs=("out.sdds", "lost.sdds"),
        )
        lost = particles(res["lost.sdds"])
        if not np.array_equal(lost["particleID"], beam["particleID"]):
            sys.exit(f"{mode} {element} N_SLICES={n_slices}: not all rays were lost")
        return np.asarray(lost["s"], dtype=float)


    def main() -> None:
        defect = False
        exact_s = np.array([exact_crossing_s(float(xp)) for xp in XP_RAYS])
        print(
            f"drift={DRIFT_L} m, MAXAMP X_MAX={X_MAX * 1e3:g} mm, bend L={BEND_L} m ANGLE={ANGLE} rad "
            f"(rho={RHO:g} m); exact crossings s={np.round(exact_s, 6).tolist()} m"
        )
        for mode in modes():
            # Slice-refinement check on the first ray (crossing at ~1.300 m).
            ray1 = np.full(4, XP_RAYS[0])
            s1_exact = exact_s[0]
            for n_slices in (16, 64, 256):
                ds = BEND_L / n_slices
                s_cs = run_losses(mode, "CSBEND", n_slices, ray1)[0]
                s_csr = run_losses(mode, "CSRCSBEND", n_slices, ray1)[0]
                # A slice-end aperture check detects the crossing at the first slice boundary >= s_exact.
                s_slice_exp = DRIFT_L + math.ceil((s1_exact - DRIFT_L) / ds) * ds
                if abs(s_cs - s_slice_exp) > 1e-12:
                    sys.exit(
                        f"{mode} CSBEND control N_SLICES={n_slices}: s={s_cs} != expected {s_slice_exp}"
                    )
                print(
                    f"{mode} N_SLICES={n_slices:3d} (ds={ds:.5f} m) xp0={XP_RAYS[0]:g}: "
                    f"CSRCSBEND s={s_csr:.5f} m, CSBEND control s={s_cs:.5f} m, "
                    f"exact crossing={s1_exact:.5f} m (expected slice boundary={s_slice_exp:.5f} m)"
                )
                defect |= abs(s_csr - s_slice_exp) > ds + 1e-12

            # Multi-ray check at N_SLICES=64: four distinct crossings all collapse to DRIFT_L + ds.
            n_slices = 64
            ds = BEND_L / n_slices
            s_cs_all = run_losses(mode, "CSBEND", n_slices, XP_RAYS)
            s_csr_all = run_losses(mode, "CSRCSBEND", n_slices, XP_RAYS)
            s_exp_all = np.array([DRIFT_L + math.ceil((s - DRIFT_L) / ds) * ds for s in exact_s])
            if not np.allclose(s_cs_all, s_exp_all, rtol=0.0, atol=1e-12):
                sys.exit(f"{mode} CSBEND multi-ray control failed: {s_cs_all} vs {s_exp_all}")
            print(
                f"{mode} N_SLICES={n_slices} four rays: "
                f"CSRCSBEND s={np.round(s_csr_all, 5).tolist()} m, "
                f"CSBEND control s={np.round(s_cs_all, 5).tolist()} m, "
                f"expected={np.round(s_exp_all, 5).tolist()} m"
            )
            defect |= bool(np.any(np.abs(s_csr_all - s_exp_all) > ds + 1e-12))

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

