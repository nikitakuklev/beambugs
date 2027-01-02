---
title: "TRK-24: Zero-length SoftQuadrupole, SoftSolenoid, RFCavity and ChrSoftQuadrupole return NaN"
hide:
  - toc
---

# TRK-24 — Zero-length `SoftQuadrupole`, `SoftSolenoid`, `RFCavity` and `ChrSoftQuadrupole` return NaN

| | |
|---|---|
| Code | [ImpactX](../index.md) · Tracking |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on ImpactX commit [`fe79b1e`](https://github.com/BLAST-ImpactX/impactx/commit/fe79b1e321ad), committed 2026-12-30 |
| Source | [`SoftQuad.H#L303-L325`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftQuad.H#L303-L325)<br>[`SoftSol.H#L315-L336`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L315-L336)<br>[`RFCavity.H#L300-L321`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/RFCavity.H#L300-L321)<br>[`ChrSoftQuad.H#L610-L640`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L610-L640)<br>[`SoftQuad.H#L485-L505`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftQuad.H#L485-L505)<br>[`SoftSol.H#L585-L606`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/SoftSol.H#L585-L606)<br>[`RFCavity.H#L550-L578`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/RFCavity.H#L550-L578)<br>[`ChrSoftQuad.H#L828-L838`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/elements/ChrSoftQuad.H#L828-L838)<br>[`elements.cpp#L519-L524`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/src/python/elements.cpp#L519-L524)<br>[`test_element_serialization.py#L912-L950`](https://github.com/BLAST-ImpactX/impactx/blob/fe79b1e321ad7f16de403fc63214c38d7a09dc1e/tests/python/test_element_serialization.py#L912-L950) |

Tracking through a zero-length `SoftQuadrupole`, `SoftSolenoid`, `RFCavity` or `ChrSoftQuadrupole` with two or more Fourier coefficients returns NaN coordinates without raising an error. Each field-profile evaluator divides by the element length |ds|, producing 0/0 when ds = 0; `ChrSoftQuadrupole` rejects `ds = 0` in its constructor but accepts it through the `ds` property, which then breaks `from_dicts()`. A zero-length segment over an empty path interval must act as the identity map, and `from_dicts()` must reconstruct any valid element. For 16 electrons at 100 MeV with a two-term profile, all 16 particles become nonfinite (64/96 coordinates in `SoftQuadrupole` and `SoftSolenoid`, 96/96 plus reference energy in `RFCavity`, 80/96 in `ChrSoftQuadrupole`). Hard-edge thick elements and single-term constant profiles act as the exact identity.

Run `python TRK-24.py`.

??? example "Reproducer: TRK-24.py"

    [Download TRK-24.py](TRK-24.py)

    ```python
    """TRK-24: Zero-length `SoftQuadrupole`, `SoftSolenoid`, `RFCavity` and `ChrSoftQuadrupole` return NaN

    Tracking through a zero-length `SoftQuadrupole`, `SoftSolenoid`, `RFCavity` or `ChrSoftQuadrupole` with two or more Fourier coefficients returns NaN coordinates without raising an error. Each field-profile evaluator divides by the element length |ds|, producing 0/0 when ds = 0; `ChrSoftQuadrupole` rejects `ds = 0` in its constructor but accepts it through the `ds` property, which then breaks `from_dicts()`. A zero-length segment over an empty path interval must act as the identity map, and `from_dicts()` must reconstruct any valid element. For 16 electrons at 100 MeV with a two-term profile, all 16 particles become nonfinite (64/96 coordinates in `SoftQuadrupole` and `SoftSolenoid`, 96/96 plus reference energy in `RFCavity`, 80/96 in `ChrSoftQuadrupole`). Hard-edge thick elements and single-term constant profiles act as the exact identity.

    The script runs each element in a fresh child process with 16 deterministic 100 MeV electrons and checks construction, `from_dicts()` round-trip serialization, and tracking against the 6D identity map. It exercises two-term and single-term profiles for `SoftQuadrupole`, `SoftSolenoid`, `RFCavity` and `ChrSoftQuadrupole` (both via constructor and via the `ds` property setter), together with zero-length hard-edge controls (`Drift`, `Quad`, `ChrQuad`, `ExactQuad`, `Sol`).
    """

    import os

    for _var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NPROC",
        "PJRT_NPROC",
    ):
        os.environ[_var] = "1"
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

    import json
    import math
    import platform
    import subprocess
    import sys

    import numpy as np

    NPART = 16
    KIN_MEV = 100.0
    COLS = (
        "position_x",
        "position_y",
        "position_t",
        "momentum_x",
        "momentum_y",
        "momentum_t",
    )


    def initial_beam():
        """Deterministic 16-particle beam with nonzero offsets in all six coordinates."""
        x = np.linspace(-1.0e-3, 1.0e-3, NPART)
        y = np.linspace(-0.5e-3, 0.5e-3, NPART)
        t = np.linspace(-2.0e-3, 2.0e-3, NPART)
        px = np.linspace(-1.0e-4, 1.0e-4, NPART)
        py = np.linspace(1.0e-4, -1.0e-4, NPART)
        pt = np.linspace(-5.0e-4, 5.0e-4, NPART)
        return x, y, t, px, py, pt


    def child(kind, ncoef, via_prop):
        import impactx
        from impactx import Config, ImpactX, elements

        config = Config.to_dict()
        if any(config[k] for k in ("have_mpi", "have_gpu", "have_omp")):
            raise RuntimeError("This reproducer requires a serial CPU build")
        if config["precision"] != "DOUBLE" or config["precision_particles"] != "DOUBLE":
            raise RuntimeError("This reproducer requires double precision")

        sim = ImpactX()
        try:
            sim.tiny_profiler = False
            sim.memory_profiler = False
            sim.verbose = 0
            sim.diagnostics = False
            sim.slice_step_diagnostics = False
            sim.particle_shape = 2
            sim.space_charge = False
            sim.csr = False
            sim.isr = False
            sim.spin = False
            sim.init_grids()

            ref = sim.beam.ref
            ref.set_species("electron").set_kin_energy_MeV(KIN_MEV)
            ref_pt_in = float(ref.pt)
            x, y, t, px, py, pt = initial_beam()
            sim.beam.add_n_particles(
                x.copy(),
                y.copy(),
                t.copy(),
                px.copy(),
                py.copy(),
                pt.copy(),
                ref.qm_ratio_SI,
                w=np.ones(NPART),
            )

            cos_c = [2.0] if ncoef == 1 else [1.0, 0.5]
            sin_c = [0.0] if ncoef == 1 else [0.0, 0.0]
            ds_init = 0.5 if via_prop else 0.0

            ctor_err = None
            el = None
            try:
                if kind == "SoftQuadrupole":
                    el = elements.SoftQuadrupole(
                        ds=ds_init, gscale=2.0, cos_coefficients=cos_c, sin_coefficients=sin_c
                    )
                elif kind == "SoftSolenoid":
                    el = elements.SoftSolenoid(
                        ds=ds_init, bscale=2.0, cos_coefficients=cos_c, sin_coefficients=sin_c
                    )
                elif kind == "RFCavity":
                    el = elements.RFCavity(
                        ds=ds_init,
                        escale=1.0,
                        freq=1.3e9,
                        phase=20.0,
                        cos_coefficients=cos_c,
                        sin_coefficients=sin_c,
                    )
                elif kind == "ChrSoftQuadrupole":
                    chr_soft_quad = getattr(elements, kind)
                    el = chr_soft_quad(
                        ds=ds_init, gscale=2.0, cos_coefficients=cos_c, sin_coefficients=sin_c
                    )
                elif kind == "Drift":
                    el = elements.Drift(ds=0.0)
                elif kind == "Quad":
                    el = elements.Quad(ds=0.0, k=2.0)
                elif kind == "ChrQuad":
                    el = elements.ChrQuad(ds=0.0, k=2.0)
                elif kind == "ExactQuad":
                    el = elements.ExactQuad(ds=0.0, k=2.0)
                elif kind == "Sol":
                    el = elements.Sol(ds=0.0, ks=2.0)
                else:
                    raise ValueError(f"Unknown element: {kind}")
            except (ValueError, RuntimeError) as exc:
                ctor_err = f"{type(exc).__name__}: {exc}"

            if ctor_err is not None or el is None:
                out = {
                    "impactx_file": impactx.__file__,
                    "version": impactx.__version__,
                    "config": config,
                    "ctor_err": ctor_err,
                }
                print("RESULT " + json.dumps(out), flush=True)
                return

            if via_prop:
                el.ds = 0.0

            rt_err = None
            try:
                rebuilt = elements.KnownElementsList()
                rebuilt.from_dicts([el.to_dict()])
            except (ValueError, RuntimeError) as exc:
                rt_err = f"{type(exc).__name__}: {exc}"

            sim.lattice.append(el)
            sim.track_particles()

            df = sim.beam.to_df()
            arr = df[list(COLS)].to_numpy()
            init = np.column_stack([x, y, t, px, py, pt])
            nonfin_entries = int(np.sum(~np.isfinite(arr)))
            nonfin_particles = int(np.sum(np.any(~np.isfinite(arr), axis=1)))
            by_col = {c: int(np.sum(~np.isfinite(arr[:, i]))) for i, c in enumerate(COLS)}
            max_diff = float(np.max(np.abs(arr - init))) if nonfin_entries == 0 else None
            ref_pt_out = float(ref.pt)
            ref_pt_finite = bool(math.isfinite(ref_pt_out))
            ref_pt_diff = abs(ref_pt_out - ref_pt_in) if ref_pt_finite else None

            out = {
                "impactx_file": impactx.__file__,
                "version": impactx.__version__,
                "config": config,
                "ctor_err": None,
                "rt_err": rt_err,
                "nonfin_entries": nonfin_entries,
                "total_entries": int(arr.size),
                "nonfin_particles": nonfin_particles,
                "by_col": by_col,
                "max_diff": max_diff,
                "ref_pt_finite": ref_pt_finite,
                "ref_pt_diff": ref_pt_diff,
            }
            print("RESULT " + json.dumps(out), flush=True)
        finally:
            sim.finalize()


    def run_case(kind, ncoef, via_prop):
        proc = subprocess.run(
            [
                sys.executable,
                os.path.abspath(__file__),
                "--child",
                kind,
                str(ncoef),
                "1" if via_prop else "0",
            ],
            check=False,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"Child failed ({kind}, ncoef={ncoef}, prop={via_prop}): "
                f"rc={proc.returncode}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
        if len(lines) != 1:
            raise RuntimeError(
                f"Missing RESULT line ({kind}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        return json.loads(lines[0][len("RESULT ") :])


    def main():
        cases = [
            # Soft elements with two-term Fourier profile (ncoef=2)
            ("SoftQuadrupole", 2, False),
            ("SoftSolenoid", 2, False),
            ("RFCavity", 2, False),
            ("ChrSoftQuadrupole", 2, False),
            ("ChrSoftQuadrupole", 2, True),
            # Single-term constant profile controls (ncoef=1)
            ("SoftQuadrupole", 1, False),
            ("SoftSolenoid", 1, False),
            ("RFCavity", 1, False),
            ("ChrSoftQuadrupole", 1, True),
            # Hard-edge zero-length thick-element controls
            ("Drift", 1, False),
            ("Quad", 1, False),
            ("ChrQuad", 1, False),
            ("ExactQuad", 1, False),
            ("Sol", 1, False),
        ]

        results = {}
        env_printed = False
        for kind, ncoef, via_prop in cases:
            res = run_case(kind, ncoef, via_prop)
            if not env_printed:
                print(
                    f"Python {platform.python_version()} numpy={np.__version__} "
                    f"impactx={res['version']} module={res['impactx_file']} "
                    f"config={json.dumps(res['config'], sort_keys=True)}"
                )
                env_printed = True
            results[(kind, ncoef, via_prop)] = res
            tag = f"{kind} ncoef={ncoef} via_prop={via_prop}"
            if res["ctor_err"] is not None:
                print(
                    f"{tag}: ctor={res['ctor_err']!r}; "
                    f"expected=consistent zero-length contract (reject everywhere or identity)"
                )
            else:
                rt = "ok" if res["rt_err"] is None else res["rt_err"]
                print(
                    f"{tag}: nonfinite_particles={res['nonfin_particles']}/{NPART} "
                    f"nonfinite_coords={res['nonfin_entries']}/{res['total_entries']} "
                    f"ref_pt_finite={res['ref_pt_finite']} max_diff={res['max_diff']} "
                    f"from_dicts={rt!r}; expected=0 nonfinite, max_diff=0, from_dicts='ok' "
                    f"(identity map over empty interval ds=0)"
                )

        # Verify hard-edge controls and single-term profiles track as exact identity
        for kind in ("Drift", "Quad", "ChrQuad", "ExactQuad", "Sol"):
            r = results[(kind, 1, False)]
            assert r["ctor_err"] is None and r["rt_err"] is None
            assert r["nonfin_entries"] == 0 and r["max_diff"] == 0.0 and r["ref_pt_diff"] == 0.0

        for kind in ("SoftQuadrupole", "SoftSolenoid", "RFCavity"):
            r1 = results[(kind, 1, False)]
            assert r1["ctor_err"] is None and r1["rt_err"] is None
            assert r1["nonfin_entries"] == 0 and r1["max_diff"] == 0.0

        chr_nc1 = results[("ChrSoftQuadrupole", 1, True)]
        assert chr_nc1["nonfin_entries"] == 0 and chr_nc1["max_diff"] == 0.0

        # Check defect criteria
        sq = results[("SoftQuadrupole", 2, False)]
        ss = results[("SoftSolenoid", 2, False)]
        rf = results[("RFCavity", 2, False)]
        csq_ctor = results[("ChrSoftQuadrupole", 2, False)]
        csq_prop = results[("ChrSoftQuadrupole", 2, True)]

        nan_reproduced = (
            sq["ctor_err"] is None
            and sq["nonfin_particles"] == NPART
            and sq["nonfin_entries"] == 4 * NPART
            and ss["ctor_err"] is None
            and ss["nonfin_particles"] == NPART
            and ss["nonfin_entries"] == 4 * NPART
            and rf["ctor_err"] is None
            and rf["nonfin_particles"] == NPART
            and rf["nonfin_entries"] == 6 * NPART
            and not rf["ref_pt_finite"]
            and csq_ctor["ctor_err"] is not None
            and "ds must be nonzero" in csq_ctor["ctor_err"]
            and csq_prop["ctor_err"] is None
            and csq_prop["nonfin_particles"] == NPART
            and csq_prop["nonfin_entries"] == 5 * NPART
            and csq_prop["rt_err"] is not None
            and "ds must be nonzero" in csq_prop["rt_err"]
            and chr_nc1["rt_err"] is not None
            and "ds must be nonzero" in chr_nc1["rt_err"]
        )
        print("DEFECT REPRODUCED" if nan_reproduced else "NOT REPRODUCED")


    if __name__ == "__main__":
        if len(sys.argv) == 5 and sys.argv[1] == "--child":
            child(sys.argv[2], int(sys.argv[3]), sys.argv[4] == "1")
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> | xhigh | <span class="bb-nowrap">2027-01-02</span> | development (`fe79b1e321ad`), source, CPU NOACC double, FFT, openPMD, no MPI/SIMD |

