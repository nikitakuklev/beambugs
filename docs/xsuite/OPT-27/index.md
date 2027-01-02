---
title: "OPT-27: Explicit scalar-open reverse Twiss negates transverse phase advances"
hide:
  - toc
---

# OPT-27 — Explicit scalar-open reverse Twiss negates transverse phase advances

| | |
|---|---|
| Code | [Xsuite](../index.md) · Optics and matching |
| Priority | P2 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on xtrack release [v0.122.0](https://github.com/xsuite/xtrack/tree/v0.122.0) (`0f32421`) |
| Source | [TwissInit._finish_initialization](https://github.com/xsuite/xtrack/blob/c311462c6cf2332232b94a57a5a1edd47fe7ae49/xtrack/twiss/twiss_init.py#L194-L202)<br>[_build_twiss_init_from_inputs](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/twiss/twiss_init.py#L627-L659)<br>[Twiss input contract](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/twiss/twiss.py#L130-L172) |

Open Twiss with explicit `reverse=True` and scalar initial optics returns negative phase advances when the line's reverse default is unset or false, negating transverse phases, longitudinal phase `muzeta` in 6D, and chromaticities `dqx`/`dqy` with `chrom=True` (table-derived initialization with `chrom=True` also flips `dqx` and yields second-order chromaticity `ddqx` = −1.24 × 10⁹). Analytic cell matrices, envelope integration, and native particle backtracking establish positive phase advances in the reverse frame. An 80.00 m eight-cell focusing channel gives −0.7759 instead of +0.7759 turns in both planes (−200.0% error) and negates `dqx`/`dqy` (+0.1793 instead of −0.1793), while beta functions agree. Forward Twiss, periodic Twiss, and reversal via the line default give the expected results.

Run `python OPT-27.py`.

??? example "Reproducer: OPT-27.py"

    [Download OPT-27.py](OPT-27.py)

    ```python
    """OPT-27: Explicit scalar-open reverse Twiss negates transverse phase advances

    Open Twiss with explicit `reverse=True` and scalar initial optics returns negative phase advances when the line's reverse default is unset or false, negating transverse phases, longitudinal phase `muzeta` in 6D, and chromaticities `dqx`/`dqy` with `chrom=True` (table-derived initialization with `chrom=True` also flips `dqx` and yields second-order chromaticity `ddqx` = −1.24 × 10⁹). Analytic cell matrices, envelope integration, and native particle backtracking establish positive phase advances in the reverse frame. An 80.00 m eight-cell focusing channel gives −0.7759 instead of +0.7759 turns in both planes (−200.0% error) and negates `dqx`/`dqy` (+0.1793 instead of −0.1793), while beta functions agree. Forward Twiss, periodic Twiss, and reversal via the line default give the expected results.

    Setup: Run on Linux so the script can verify loaded prebuilt libraries through /proc/self/maps.

    The script builds a drift and an eight-cell focusing channel inline. It compares drift phases against the analytic Courant–Snyder solution and converged quadrature, and channel phases against the cell trace. Controls exercise forward, periodic, table-derived and reverse-default initialization.
    """

    import importlib
    import os
    import platform
    import sys
    from pathlib import Path

    for _name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[_name] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_FORCE_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import xobjects as xo
    import xtrack as xt

    xo.settings.allow_kernel_compilation = False
    xo.settings.force_kernel_compilation = False
    CTX = xo.ContextCpu(omp_num_threads=0)
    OPTICS = dict(betx=0.7, alfx=-0.8, bety=6.0, alfy=0.6)
    ATOL = 3e-13


    def identity():
        print(f"Python {platform.python_version()}; {platform.platform()}", file=sys.stderr)
        for name in ("xsuite", "xtrack", "xobjects", "xpart", "xfields", "xdeps", "xcoll"):
            module = importlib.import_module(name)
            print(f"PACKAGE {name} {module.__version__} {module.__file__}", file=sys.stderr)
        print(
            "CPU serial; double; radiation off; deterministic; no RNG; compilation forbidden",
            file=sys.stderr,
        )


    def report_kernels():
        libraries = sorted(
            {
                row.split()[-1]
                for row in Path("/proc/self/maps").read_text().splitlines()
                if "/xsuite/lib/" in row and ".so" in row
            }
        )
        assert libraries, "No prebuilt Xsuite kernel library loaded"
        print(f"KERNEL_LIBRARIES {libraries}", file=sys.stderr)


    def drift_line():
        line = xt.Line(
            elements=[xt.Marker(), xt.Drift(length=0.76), xt.Marker()],
            element_names=["a", "drift", "b"],
        )
        line.particle_ref = xt.Particles(_context=CTX, p0c=1.7e9)
        line.build_tracker(_context=CTX)
        return line


    def phase_pair(tw):
        return np.array([tw.mux[-1] - tw.mux[0], tw.muy[-1] - tw.muy[0]])


    def formatted(values):
        return "(" + ",".join(f"{value:+#.4g}" for value in values) + ")"


    def check_drift(label, tw, *, control=False):
        length = tw.s[-1] - tw.s[0]
        np.testing.assert_allclose(length, 0.76, rtol=0, atol=1e-15)
        expected = []
        envelope_error = 0.0
        quadrature_error = 0.0
        for plane in ("x", "y"):
            beta = tw["bet" + plane][0]
            alpha = tw["alf" + plane][0]
            assert beta > 0
            gamma = (1 + alpha**2) / beta
            distance = tw.s - tw.s[0]
            beta_expected = beta - 2 * alpha * distance + gamma * distance**2
            alpha_expected = alpha - gamma * distance
            np.testing.assert_allclose(tw["bet" + plane], beta_expected, rtol=0, atol=ATOL)
            np.testing.assert_allclose(tw["alf" + plane], alpha_expected, rtol=0, atol=ATOL)
            envelope_error = max(
                envelope_error, float(np.max(np.abs(tw["bet" + plane] - beta_expected)))
            )
            # D(L)=[[1,L],[0,1]]. In the uncoupled CS convention the phase is
            # atan2(M12, M11*beta0-M12*alpha0), in radians. L>0 fixes its branch.
            phase = np.arctan2(length, beta - alpha * length) / (2 * np.pi)
            expected.append(phase)
            integrals = []
            for order in (32, 64):
                nodes, weights = np.polynomial.legendre.leggauss(order)
                s = (nodes + 1) * length / 2
                beta_s = beta - 2 * alpha * s + gamma * s**2
                integrals.append(length / 2 * np.sum(weights / beta_s) / (2 * np.pi))
            np.testing.assert_allclose(integrals, phase, rtol=0, atol=1e-14)
            quadrature_error = max(quadrature_error, float(np.max(np.abs(np.array(integrals) - phase))))
        observed = phase_pair(tw)
        mismatch = not np.allclose(observed, expected, rtol=0, atol=ATOL)
        if control:
            np.testing.assert_allclose(observed, expected, rtol=0, atol=ATOL)
        print(
            f"{label}: ds={length:#.4g} m; observed={formatted(observed)} turns; "
            f"expected={formatted(expected)} turns from atan2(L,beta0-alpha0*L)/(2*pi) "
            f"and integral(ds/beta)/(2*pi); beta_error={envelope_error:#.4g} m; "
            f"quadrature_error={quadrature_error:#.4g} turns; {'FAIL' if mismatch else 'PASS'}"
        )
        return mismatch


    def channel_line():
        # Each 10 m cell has thin integrated quadrupoles +/-0.12 m^-1 and
        # two 5 m drifts. These are ordinary uncoupled focusing-channel scales.
        elements = [xt.Marker()]
        names = ["a"]
        for index in range(8):
            elements.extend(
                [
                    xt.Multipole(knl=[0, 0.12]),
                    xt.Drift(length=5),
                    xt.Multipole(knl=[0, -0.12]),
                    xt.Drift(length=5),
                ]
            )
            names.extend(f"{kind}{index}" for kind in ("qf", "df", "qd", "dd"))
        elements.append(xt.Marker())
        names.append("b")
        line = xt.Line(elements=elements, element_names=names)
        line.particle_ref = xt.Particles(_context=CTX, p0c=450e9)
        line.build_tracker(_context=CTX)
        return line


    def check_channel(label, tw, *, control=False):
        # D Q(-k) D Q(k) has Tr(M)/2 = 1-(k*L)^2/2. Its stable
        # phase is acos(Tr(M)/2); sum eight cells, preserving the integer part.
        expected = np.full(2, 8 * np.arccos(1 - (0.12 * 5) ** 2 / 2) / (2 * np.pi))
        observed = phase_pair(tw)
        mismatch = not np.allclose(observed, expected, rtol=0, atol=ATOL)
        if control:
            np.testing.assert_allclose(observed, expected, rtol=0, atol=ATOL)
        print(
            f"{label}: ds={tw.s[-1] - tw.s[0]:#.4g} m; observed={formatted(observed)} turns; "
            f"expected={formatted(expected)} turns from 8*acos(1-(k*L)^2/2)/(2*pi); "
            f"beta_range=({min(tw.betx.min(), tw.bety.min()):#.4g},"
            f"{max(tw.betx.max(), tw.bety.max()):#.4g}) m; "
            f"relative_error={formatted((observed - expected) / expected)}; "
            f"{'FAIL' if mismatch else 'PASS'}"
        )
        return mismatch


    def main():
        identity()
        line = drift_line()
        kwargs = dict(method="4d", chrom=False, **OPTICS)
        forward = line.twiss(**kwargs)
        check_drift("DRIFT_FORWARD", forward, control=True)
        reversed_table = forward.reverse()
        check_drift("DRIFT_TABLE_REVERSE", reversed_table, control=True)
        bad = line.twiss(reverse=True, **kwargs)
        for name, value in OPTICS.items():
            np.testing.assert_allclose(bad[name][0], value, rtol=0, atol=ATOL)
        defects = [check_drift("DRIFT_EXPLICIT_REVERSE", bad)]
        deferred = line.twiss(method="4d", chrom=False, reverse=True, init=xt.TwissInit(**OPTICS))
        defects.append(check_drift("DRIFT_DEFERRED_INIT", deferred))
        end_init = line.twiss(reverse=True, init_at="a", **kwargs)
        defects.append(check_drift("DRIFT_INIT_AT_END", end_init))
        six_d = line.twiss(method="6d", chrom=False, reverse=True, **OPTICS)
        defects.append(check_drift("DRIFT_OPEN_6D", six_d))
        from_table = line.twiss(
            method="4d",
            chrom=False,
            reverse=True,
            init=reversed_table.get_twiss_init("b"),
        )
        check_drift("DRIFT_TABLE_INIT", from_table, control=True)
        line.twiss_default["reverse"] = True
        check_drift("DRIFT_REVERSE_DEFAULT", line.twiss(**kwargs), control=True)
        check_drift("DRIFT_DEFAULT_AND_ARGUMENT", line.twiss(reverse=True, **kwargs), control=True)

        channel = channel_line()
        periodic = channel.twiss(method="4d", chrom=False, reverse=True)
        check_channel("FODO_PERIODIC_REVERSE", periodic, control=True)
        # Derive the scalar initial ellipse directly from the reversed cell map,
        # Q(k) D Q(-k) D. Its two planes have equal phase but different beta/alpha.
        drift = np.array([[1.0, 5.0], [0.0, 1.0]])
        scalar = {}
        for plane, strength in (("x", 0.12), ("y", -0.12)):
            qf = np.array([[1.0, 0.0], [-strength, 1.0]])
            qd = np.array([[1.0, 0.0], [strength, 1.0]])
            matrix = qf @ drift @ qd @ drift
            sine = np.sin(np.arccos(np.trace(matrix) / 2))
            scalar["bet" + plane] = matrix[0, 1] / sine
            scalar["alf" + plane] = (matrix[0, 0] - matrix[1, 1]) / (2 * sine)
        open_channel = channel.twiss(method="4d", chrom=False, reverse=True, **scalar)
        for name in scalar:
            np.testing.assert_allclose(open_channel[name], periodic[name], rtol=0, atol=2e-11)
        defects.append(check_channel("FODO_SCALAR_EXPLICIT_REVERSE", open_channel))
        channel.twiss_default["reverse"] = True
        check_channel(
            "FODO_SCALAR_REVERSE_DEFAULT",
            channel.twiss(method="4d", chrom=False, **scalar),
            control=True,
        )
        report_kernels()
        print("DEFECT REPRODUCED" if any(defects) else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 / xsuite 0.69.0 main set (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), source worktrees, prebuilt serial CPU kernels, double, compilation forbidden |
| Confirmed<br><small class="bb-scope">uncoupled scalar-open reverse transverse phases with unset/false default</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xtrack 0.119.0 / xsuite 0.69.0 main set (`81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f`), source worktrees, prebuilt serial CPU kernels, double, compilation forbidden |

