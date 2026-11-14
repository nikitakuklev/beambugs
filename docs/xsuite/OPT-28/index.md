---
title: "OPT-28: 4D periodic Twiss rejects stable fixed-qs segment maps on the longitudinal determinant"
hide:
  - toc
---

# OPT-28 — 4D periodic Twiss rejects stable fixed-qs segment maps on the longitudinal determinant

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on xtrack release [v0.119.0](https://github.com/xsuite/xtrack/tree/v0.119.0) (`81c4ad1`) |
| Source | [Twiss input preparation, twiss_defaults_and_input_preparation.py:412–413](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/twiss/twiss_defaults_and_input_preparation.py#L412-L413)<br>[fixed-qs branch of `longitudinal_motion`, linesegmentmap.h:197–224](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/beam_elements/elements_src/linesegmentmap.h#L197-L224)<br>[`get_linear_normal_form`, linear_normal_form.py:97–118](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/linear_normal_form.py#L97-L118)<br>[periodic solution, periodic_solution.py:159–166](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/twiss/periodic_solution.py#L159-L166) |

Periodic `twiss(method='4d')` raises a determinant-tolerance error for a ring modelled by one stable `LineSegmentMap` in `linear_fixed_qs` mode once its synchrotron tune Qs exceeds 0.01007 at the default tolerance. The 4D calculation suppresses energy changes, which leaves a longitudinal block of determinant cos(2πQs), and the periodic solver checks the determinant of the full 6×6 matrix although it restricts the stability test to the transverse block. The transverse map is symplectic, and its Courant–Snyder solution follows from the prescribed tunes and beta functions. A 240.0 m, 3.000 GeV/c positron ring model with Qs = 0.01200 fails with a 0.2841% determinant deficit against the 0.2000% tolerance. Open 4D and ordinary 6D Twiss return the expected optics.

Run `python OPT-28.py`.

??? example "Reproducer: OPT-28.py"

    [Download OPT-28.py](OPT-28.py)

    ```python
    """OPT-28: 4D periodic Twiss rejects stable fixed-qs segment maps on the longitudinal determinant

    Periodic `twiss(method='4d')` raises a determinant-tolerance error for a ring modelled by one stable `LineSegmentMap` in `linear_fixed_qs` mode once its synchrotron tune Qs exceeds 0.01007 at the default tolerance. The 4D calculation suppresses energy changes, which leaves a longitudinal block of determinant cos(2πQs), and the periodic solver checks the determinant of the full 6×6 matrix although it restricts the stability test to the transverse block. The transverse map is symplectic, and its Courant–Snyder solution follows from the prescribed tunes and beta functions. A 240.0 m, 3.000 GeV/c positron ring model with Qs = 0.01200 fails with a 0.2841% determinant deficit against the 0.2000% tolerance. Open 4D and ordinary 6D Twiss return the expected optics.

    Setup: Run on Linux so the script can list the loaded prebuilt libraries through /proc/self/maps.

    The script represents one uncoupled ring by one, two and four fixed-qs segments and obtains the energy-suppressed one-turn matrix from symmetric finite differences of tracked particles. It compares the transverse block with the analytic Courant–Snyder rotation and its invariant ellipse, and the full determinant with cos(2πQs/n)ⁿ. Periodic 4D Twiss is called with the computed and with a supplied matrix; open 4D, ordinary 6D, disabled validation and a bracket of the analytic threshold are controls.
    """

    import importlib
    import json
    import math
    import os
    import platform
    from pathlib import Path

    for _name in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[_name] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import xobjects as xo
    import xtrack as xt

    xo.settings.allow_kernel_compilation = False
    CTX = xo.ContextCpu(omp_num_threads=0)
    QX, QY, QS = 0.24, 0.37, 0.012
    BX, BY, AX, AY = 11.0, 17.0, -0.7, 0.4
    CIRCUMFERENCE, ALPHA_C, P0C = 240.0, 0.001, 3e9
    REF = xt.Particles(_context=CTX, p0c=P0C, mass0=xt.ELECTRON_MASS_EV)
    BETA0 = float(REF.beta0[0])
    # Smooth-ring longitudinal beta: bets = eta*C/(2*pi*Qs), eta = alpha_c - 1/gamma0^2.
    BETS = (ALPHA_C - 1 / float(REF.gamma0[0]) ** 2) * CIRCUMFERENCE / (2 * np.pi * QS)


    def courant_snyder(q, beta, alpha):
        # A = S R(2*pi*q) S^-1 with S = [[sqrt(b),0],[-a/sqrt(b),1/sqrt(b)]]; det A = 1
        # and A^T G A = G for the invariant ellipse metric G = S^-T S^-1.
        s = np.array([[math.sqrt(beta), 0], [-alpha / math.sqrt(beta), 1 / math.sqrt(beta)]])
        c, sn = math.cos(2 * math.pi * q), math.sin(2 * math.pi * q)
        inv = np.linalg.inv(s)
        return s @ np.array([[c, sn], [-sn, c]]) @ inv, inv.T @ inv


    MX, GX = courant_snyder(QX, BX, AX)
    MY, GY = courant_snyder(QY, BY, AY)


    def build(n, qs=QS):
        line = xt.Line(elements=[xt.LineSegmentMap(
            length=CIRCUMFERENCE / n, qx=QX / n, qy=QY / n, betx=BX, bety=BY,
            alfx=AX, alfy=AY, qs=qs / n, bets=BETS) for _ in range(n)])
        line.particle_ref = REF.copy()
        line.build_tracker(_context=CTX)
        return line


    def energy_suppressed_matrix(line, h=1e-7):
        # Symmetric differences in canonical (x, px, y, py, zeta, ptau/beta0), with the
        # same RF-energy suppression that 4D Twiss enables.
        pts = np.concatenate([np.eye(6) * h, -np.eye(6) * h], axis=1)
        p = xt.Particles(_context=CTX, p0c=P0C, mass0=xt.ELECTRON_MASS_EV, x=pts[0], px=pts[1],
                         y=pts[2], py=pts[3], zeta=pts[4], ptau=BETA0 * pts[5])
        with xt.line._preserve_track_flags(line):
            line.tracker.track_flags.XS_FLAG_KILL_CAVITY_KICK = True
            line.track(p)
        assert np.all(p.state == 1)
        out = np.stack([p.x, p.px, p.y, p.py, p.zeta, p.ptau / p.beta0])
        return (out[:, :6] - out[:, 6:]) / (2 * h)


    def twiss_4d(line, **kwargs):
        try:
            tw = line.twiss(method="4d", chrom=False, **kwargs)
        except ValueError as exc:
            if "determinant of M" not in str(exc):
                raise
            return None, str(exc).splitlines()[0]
        q = (float(tw.mux[-1] - tw.mux[0]), float(tw.muy[-1] - tw.muy[0]))
        ok = (abs(q[0] - QX) < 2e-12 and abs(q[1] - QY) < 2e-12
              and np.max(np.abs(tw.betx - BX)) < 3e-10 and np.max(np.abs(tw.bety - BY)) < 3e-10
              and np.max(np.abs(tw.alfx - AX)) < 3e-10 and np.max(np.abs(tw.alfy - AY)) < 3e-10)
        return ok, f"mu=({q[0]:.10g},{q[1]:.10g}) betx={float(tw.betx[0]):.10g} bety={float(tw.bety[0]):.10g}"


    def main():
        print(f"RUNTIME python={platform.python_version()} context=ContextCpu(serial) double "
              "deterministic compilation=forbidden")
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}")

        defect = False
        for n in (1, 2, 4):
            line = build(n)
            tol = line.matrix_stability_tol
            m = energy_suppressed_matrix(line)
            trans_err = max(np.max(np.abs(m[:2, :2] - MX)), np.max(np.abs(m[2:4, 2:4] - MY)),
                            np.max(np.abs(m[:4, 4:])), np.max(np.abs(m[4:, :4])))
            inv_err = max(np.max(np.abs(m[:2, :2].T @ GX @ m[:2, :2] - GX)),
                          np.max(np.abs(m[2:4, 2:4].T @ GY @ m[2:4, 2:4] - GY)))
            det6, det4 = float(np.linalg.det(m)), float(np.linalg.det(m[:4, :4]))
            # Fixed-energy longitudinal block per segment: [[cos(mu_s), -bets sin(mu_s)], [0, 1]].
            det_expected = math.cos(2 * math.pi * QS / n) ** n
            assert trans_err < 2e-12 and inv_err < 2e-12 and abs(det6 - det_expected) < 2e-12
            print(f"MATRIX segments={n}: transverse_error={trans_err:.3g} invariant_error={inv_err:.3g} "
                  f"det4={det4:.16g} det6={det6:.10g} expected_det6={det_expected:.10g} "
                  f"deficit={100 * (1 - det6):.4f}% tolerance={100 * tol:.4f}% "
                  "derivation=Courant-Snyder rotation; det6=cos(2*pi*Qs/n)^n")
            expect_reject = abs(det6 - 1) > tol
            for label, kwargs in (("computed", {}), ("supplied_R_matrix", {"R_matrix": m})):
                ok, text = twiss_4d(line, **kwargs)
                print(f"PERIODIC_4D segments={n} {label}: observed={'optics ' + text if ok else text} "
                      f"expected=mu=({QX},{QY}) betx={BX} bety={BY} "
                      "derivation=stable symplectic transverse block")
                if expect_reject:
                    defect |= ok is None
                else:
                    assert ok
            saved, line.matrix_stability_tol = line.matrix_stability_tol, None
            ok, text = twiss_4d(line)
            line.matrix_stability_tol = saved
            print(f"CONTROL validation_disabled segments={n}: observed={text} expected_optics=True")
            assert ok
            tw6 = line.twiss(method="6d", chrom=False)
            assert abs(tw6.qx - QX) < 2e-12 and abs(tw6.qy - QY) < 2e-12 and abs(tw6.qs - QS) < 2e-12
            print(f"CONTROL ordinary_6d segments={n}: observed=(qx,qy,qs)=({tw6.qx:.10g},"
                  f"{tw6.qy:.10g},{tw6.qs:.10g}) expected=({QX},{QY},{QS})")

        line = build(1)
        tw = line.twiss(method="4d", chrom=False, betx=BX, bety=BY, alfx=AX, alfy=AY)
        mu = (float(tw.mux[-1] - tw.mux[0]), float(tw.muy[-1] - tw.muy[0]))
        assert abs(mu[0] - QX) < 2e-12 and abs(mu[1] - QY) < 2e-12
        assert np.max(np.abs(tw.betx - BX)) < 2e-11 and np.max(np.abs(tw.bety - BY)) < 2e-11
        print(f"CONTROL open_4d segments=1: observed=mu=({mu[0]:.10g},{mu[1]:.10g}) "
              f"betx_end={float(tw.betx[-1]):.10g} expected=mu=({QX},{QY}) betx={BX}")

        # One segment fails when 1 - cos(2*pi*Qs) > tol, i.e. Qs > acos(1 - tol)/(2*pi).
        threshold = math.acos(1 - line.matrix_stability_tol) / (2 * math.pi)
        for factor in (0.99, 1.01):
            ok, text = twiss_4d(build(1, qs=threshold * factor))
            print(f"THRESHOLD qs={threshold * factor:.6g} (threshold {threshold:.6g}): observed={text} "
                  f"rejected={ok is None} expected_rejected_by_full_determinant={factor > 1} "
                  "expected_transverse_optics=True")
            assert (ok is None) == (factor > 1)

        libraries = sorted({row.split()[-1] for row in Path("/proc/self/maps").read_text().splitlines()
                            if "/xsuite/lib/" in row and ".so" in row})
        print("KERNEL_LIBRARIES", json.dumps(libraries))
        print("DEFECT REPRODUCED" if defect else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-29</span> | xtrack 0.118.2 (`ad5e808cdc5b`), installed wheels, prebuilt kernels (compilation forbidden), CPU, serial |
| Confirmed<br><small class="bb-scope">periodic 4D fixed-qs segment maps, including nonzero dispersion</small> | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), Xsuite 0.69.0 head set, serial prebuilt kernels (compilation forbidden), CPU, double; also installed Xtrack 0.118.2 |

