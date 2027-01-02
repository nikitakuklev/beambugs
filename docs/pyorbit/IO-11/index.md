---
title: "IO-11: Envelope.to_bunch and Gaussian Envelope.sample apply the covariance Cholesky factor twice"
hide:
  - toc
---

# IO-11 — `Envelope.to_bunch` and Gaussian `Envelope.sample` apply the covariance Cholesky factor twice

| | |
|---|---|
| Code | [PyORBIT](../index.md) · Particles and I/O |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on PyORBIT commit [`db37736`](https://github.com/PyORBIT-Collaboration/PyORBIT3/commit/db377365e58e), committed 2026-12-29 |
| Source | [`utils.py#L14-L19`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/utils.py#L14-L19)<br>[`utils.py#L22-L35`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/utils.py#L22-L35)<br>[`utils.py#L38-L49`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/utils.py#L38-L49)<br>[`envelope.py#L121-L137`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/py/orbit/envelope/envelope.py#L121-L137)<br>[`utils.py#L19-L24`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/examples/Envelope/utils.py#L19-L24)<br>[`utils.py#L54-L55`](https://github.com/PyORBIT-Collaboration/PyORBIT3/blob/db377365e58eb076a1651251aa1631cb5b87276e/examples/Envelope/utils.py#L54-L55) |

`sample_distribution` in `orbit.envelope.utils`, called by `Envelope.sample(..., dist="gauss")` and by `Envelope.to_bunch` (whose default is `"gauss"`), draws samples from a multivariate normal distribution with the full covariance matrix C and then multiplies them by the Cholesky factor L of C (where LLᵀ = C). The sampled coordinates therefore follow covariance LCLᵀ instead of C. For a diagonal 6D proton beam with 1.000 mm rms horizontal size and 0.1000 MeV rms energy spread, `Envelope.to_bunch(200000)` produces 1.002 µm and 9.986 eV; for a correlated beam with x–x′ correlation 0.6000, the correlation shifts to 0.8610. The `"kv"` and `"waterbag"` distributions draw unit-variance inputs before multiplying by L and reproduce C.

Run `python IO-11.py`.

??? example "Reproducer: IO-11.py"

    [Download IO-11.py](IO-11.py)

    ```python
    """IO-11: `Envelope.to_bunch` and Gaussian `Envelope.sample` apply the covariance Cholesky factor twice

    `sample_distribution` in `orbit.envelope.utils`, called by `Envelope.sample(..., dist="gauss")` and
    by `Envelope.to_bunch` (whose default is `"gauss"`), draws samples from a multivariate normal
    distribution with the full covariance matrix C and then multiplies them by the Cholesky factor L of
    C (where LLᵀ = C). The sampled coordinates therefore follow covariance LCLᵀ instead of C. For a
    diagonal 6D proton beam with 1.000 mm rms horizontal size and 0.1000 MeV rms energy spread,
    `Envelope.to_bunch(200000)` produces 1.002 µm and 9.986 eV; for a correlated beam with x–x′
    correlation 0.6000, the correlation shifts to 0.8610. The `"kv"` and `"waterbag"` distributions draw
    unit-variance inputs before multiplying by L and reproduce C.

    The script constructs diagonal and correlated 6D proton envelopes and samples 200,000 particles with
    fixed NumPy RNG seeds through `sample_distribution`, `Envelope.sample` and `Envelope.to_bunch`. It
    compares the sampled covariances against both the target covariance C and the double-Cholesky
    prediction LCLᵀ. The `"kv"` and `"waterbag"` distributions on the same envelopes serve as controls.
    """

    import math
    import os

    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_v, "1")

    import numpy as np
    from orbit.envelope import Envelope
    from orbit.envelope.envelope import get_bunch_covariance
    from orbit.envelope.utils import sample_distribution
    from orbit.utils.consts import mass_proton

    SEED = 20270102
    N_SAMPLES = 200_000
    KIN_ENERGY = 1.0  # GeV


    def make_covariances() -> list[tuple[str, np.ndarray]]:
        # Typical 6D beam rms scales: x 1 mm, x' 1 mrad, y 2 mm, y' 0.5 mrad, z 5 mm, dE 0.1 MeV.
        sigma = np.array([1.0e-3, 1.0e-3, 2.0e-3, 5.0e-4, 5.0e-3, 1.0e-4])
        cov_diag = np.diag(sigma**2)

        cov_corr = cov_diag.copy()
        for i, j, rho in (
            (0, 1, 0.6),
            (2, 3, -0.5),
            (0, 2, 0.3),
            (0, 5, 0.5),
            (4, 5, 0.4),
        ):
            cov_corr[i, j] = cov_corr[j, i] = rho * sigma[i] * sigma[j]
        return [("diagonal", cov_diag), ("correlated", cov_corr)]


    def normalized_max_error(observed: np.ndarray, reference: np.ndarray) -> float:
        scale = np.sqrt(np.outer(np.diag(reference), np.diag(reference)))
        return float(np.max(np.abs(observed - reference) / scale))


    def corr_xxp(cov: np.ndarray) -> float:
        return float(cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1]))


    reproduced = True

    for label, cov_target in make_covariances():
        # If X ~ N(0, C) and Y = X L^T with L L^T = C, then Cov(Y) = L Cov(X) L^T = L C L^T.
        chol = np.linalg.cholesky(cov_target)
        cov_double = chol @ cov_target @ chol.T
        env = Envelope(
            cov_matrix=cov_target.copy(),
            kin_energy=KIN_ENERGY,
            mass=mass_proton,
            intensity=1.0e11,
        )

        # Check direct sample_distribution, Envelope.sample and Envelope.to_bunch for gauss.
        np.random.seed(SEED)
        pts_util = sample_distribution(N_SAMPLES, cov_target, "gauss")
        cov_util = np.cov(pts_util, rowvar=False, ddof=0)

        np.random.seed(SEED)
        pts_sample = env.sample(N_SAMPLES, dist="gauss")
        cov_sample = np.cov(pts_sample, rowvar=False, ddof=0)

        np.random.seed(SEED)
        bunch = env.to_bunch(N_SAMPLES)  # default dist="gauss"
        cov_bunch = get_bunch_covariance(bunch)

        err_target = normalized_max_error(cov_bunch, cov_target)
        err_double = normalized_max_error(cov_bunch, cov_double)
        err_sample_vs_bunch = float(np.max(np.abs(cov_sample - cov_bunch)))
        err_util_vs_sample = float(np.max(np.abs(cov_util - cov_sample)))

        rms_x_obs = math.sqrt(cov_bunch[0, 0])
        rms_x_exp = math.sqrt(cov_target[0, 0])
        rms_x_bug = math.sqrt(cov_double[0, 0])
        rms_de_obs = math.sqrt(cov_bunch[5, 5])
        rms_de_exp = math.sqrt(cov_target[5, 5])
        rms_de_bug = math.sqrt(cov_double[5, 5])

        print(
            f"{label}, to_bunch(default='gauss'): rms_x observed {rms_x_obs:.4e} m, "
            f"expected {rms_x_exp:.4e} m (LCL^T predicts {rms_x_bug:.4e} m); "
            f"rms_dE observed {rms_de_obs:.4e} GeV, expected {rms_de_exp:.4e} GeV "
            f"(LCL^T predicts {rms_de_bug:.4e} GeV); "
            f"rho(x,x') observed {corr_xxp(cov_bunch):.4f}, expected {corr_xxp(cov_target):.4f} "
            f"(LCL^T predicts {corr_xxp(cov_double):.4f})"
        )
        print(
            f"{label}, gauss covariance normalized max error: vs C {err_target:.4f}, "
            f"vs LCL^T {err_double:.4f}; max|cov(sample)-cov(to_bunch)| {err_sample_vs_bunch:.2e}, "
            f"max|cov(util)-cov(sample)| {err_util_vs_sample:.2e}"
        )

        reproduced &= err_target > 0.99 and err_double < 0.02 and err_sample_vs_bunch < 1.0e-15
        reproduced &= err_util_vs_sample == 0.0

        # Controls: kv and waterbag draw unit-variance points before multiplying by L^T.
        for dist in ("kv", "waterbag"):
            np.random.seed(SEED)
            pts_ctl = env.sample(N_SAMPLES, dist=dist)
            cov_ctl_sample = np.cov(pts_ctl, rowvar=False, ddof=0)

            np.random.seed(SEED)
            bunch_ctl = env.to_bunch(N_SAMPLES, dist=dist)
            cov_ctl_bunch = get_bunch_covariance(bunch_ctl)

            err_ctl = normalized_max_error(cov_ctl_bunch, cov_target)
            err_ctl_sample = normalized_max_error(cov_ctl_sample, cov_target)
            print(
                f"{label}, {dist} (control): rms_x observed {math.sqrt(cov_ctl_bunch[0, 0]):.4e} m "
                f"(expected {rms_x_exp:.4e} m); rho(x,x') observed {corr_xxp(cov_ctl_bunch):.4f} "
                f"(expected {corr_xxp(cov_target):.4f}); normalized max error vs C "
                f"to_bunch {err_ctl:.4f}, sample {err_ctl_sample:.4f}"
            )
            reproduced &= err_ctl < 0.02 and err_ctl_sample < 0.02

    print("DEFECT REPRODUCED" if reproduced else "NOT REPRODUCED")

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | main (`db377365e58e`), source, serial, CPU, double |

