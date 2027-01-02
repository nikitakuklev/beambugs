---
title: "IO-28: CCBEND and LGBEND CENTROID_OUTPUT_FILE writes Cdelta as a sum, adds CCBEND reference-ray pages, and writes zero pages with optimization off"
hide:
  - toc
---

# IO-28 — CCBEND and LGBEND CENTROID_OUTPUT_FILE writes Cdelta as a sum, adds CCBEND reference-ray pages, and writes zero pages with optimization off

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`ccbendWriteCentroidOutput`, src/ccbend.c:142–155](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L142-L155)<br>[`lgbendWriteCentroidOutput`, src/lgbend.c:120–134](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L120-L134)<br>[reference-ray call, src/ccbend.c:349–352](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L349-L352)<br>[centroid sum gate, src/ccbend.c:112–118](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L112-L118)<br>[src/lgbend.c:183](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L183)<br>[src/lgbend.c:86–92](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L86-L92)<br>[src/ccbend.c:259](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L259)<br>[src/lgbend.c:149](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L149)<br>[`ccbend_param`, src/track_data.c:3861](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3861)<br>[`lgbend_param`, src/track_data.c:4062](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4062)<br>[Centroid output, doc/lgbend.tex:58–62](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/lgbend.tex#L58-L62) |

Setting `CENTROID_OUTPUT_FILE` on `CCBEND` or `LGBEND` triggers three silent output faults in serial Elegant and Pelegant (`LGBEND` documents this output as serial-only). Normalization divides only the first five centroid columns by particle count N, writing `Cdelta` as the sum N⟨δ⟩ of relative momentum offset δ rather than ⟨δ⟩: 0.1000 and 10.00 instead of 0.01000 for 10 and 1000 particles (0.05500 instead of 0.005500 for a 10-particle ramp), whereas single-particle beams and the `run_setup` centroid file give ⟨δ⟩. Whenever `CCBEND` optimizes during tracking, its reference-ray pass adds a duplicate-`Step`/`Pass` page (2 pages for 1 pass, 8 for 4 ramped passes); `LGBEND` and pre-optimized non-ramped `CCBEND` runs add none. Disabling optimization (`OPTIMIZE_FSE=0`, plus `OPTIMIZE_DX=0` on `CCBEND`) writes zero pages.

Run `python IO-28.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-28.py"

    [Download IO-28.py](IO-28.py)

    ```python
    """IO-28: CCBEND and LGBEND CENTROID_OUTPUT_FILE writes Cdelta as a sum, adds CCBEND reference-ray pages, and writes zero pages with optimization off

    Setting `CENTROID_OUTPUT_FILE` on `CCBEND` or `LGBEND` triggers three silent output faults in serial Elegant and Pelegant (`LGBEND` documents this output as serial-only). Normalization divides only the first five centroid columns by particle count N, writing `Cdelta` as the sum N⟨δ⟩ of relative momentum offset δ rather than ⟨δ⟩: 0.1000 and 10.00 instead of 0.01000 for 10 and 1000 particles (0.05500 instead of 0.005500 for a 10-particle ramp), whereas single-particle beams and the `run_setup` centroid file give ⟨δ⟩. Whenever `CCBEND` optimizes during tracking, its reference-ray pass adds a duplicate-`Step`/`Pass` page (2 pages for 1 pass, 8 for 4 ramped passes); `LGBEND` and pre-optimized non-ramped `CCBEND` runs add none. Disabling optimization (`OPTIMIZE_FSE=0`, plus `OPTIMIZE_DX=0` on `CCBEND`) writes zero pages.

    The script tracks deterministic off-momentum beams (N = 1, 10 uniform, 10 linear ramp, and 1000 uniform) through a four-segment `LGBEND` and a `CCBEND`, comparing `CENTROID_OUTPUT_FILE` against exact input means ⟨δ⟩, the `run_setup` centroid file, and single-particle and `Z`-coordinate normalization controls. It checks `CCBEND` page counts for default tracking, after `twiss_output`, and across four `ramp_elements` passes against `LGBEND` page-count controls, and checks zero-page output when optimization is disabled, in serial and, with `--mpi`, three-rank Pelegant.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, run, verdict

    P0 = 1000.0
    DELTA_UNIFORM = 0.01
    DELTA_RAMP = np.linspace(0.001, 0.010, 10)  # exact mean 0.0055

    LGBEND_CONFIG = """\
    SDDS1
    &description contents="Four-segment LGBEND configuration", &end
    &column name=ParameterName, type=string, &end
    &column name=ParameterValue, type=double, &end
    &data mode=ascii, &end
    ! page number 1
    8
    LONGIT_L 0.25
    K1 0.05
    K2 0.20
    ANGLE 0.001
    ENTRY_X 0
    ENTRY_ANGLE 0.002
    EXIT_X 0
    EXIT_ANGLE 0.001
    ! page number 2
    6
    LONGIT_L 0.25
    K1 -0.05
    K2 -0.20
    ANGLE 0.001
    EXIT_X 0
    EXIT_ANGLE 0
    ! page number 3
    6
    LONGIT_L 0.25
    K1 0.04
    K2 0.15
    ANGLE 0.001
    EXIT_X 0
    EXIT_ANGLE -0.001
    ! page number 4
    6
    LONGIT_L 0.25
    K1 -0.04
    K2 -0.15
    ANGLE 0.001
    EXIT_X 0
    EXIT_ANGLE -0.002
    """

    CCBEND_BASE = 'CCBEND, L=0.5, ANGLE=0.1, N_SLICES=4, CENTROID_OUTPUT_FILE="%s.bcen"'
    LGBEND_BASE = 'LGBEND, CONFIGURATION="lgbend.config", N_SLICES=4, CENTROID_OUTPUT_FILE="%s.bcen"'


    def make_beam(deltas: np.ndarray) -> dict[str, np.ndarray]:
        n = len(deltas)
        return {
            "x": np.full(n, 1e-3),
            "xp": np.zeros(n),
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": P0 * (1.0 + deltas),
            "particleID": np.arange(1, n + 1, dtype=np.int32),
        }


    def make_lattice(elem_def: str) -> str:
        return f"D: DRIF, L=0.1\nB: {elem_def}\nBL: LINE=(D, B)\n"


    def make_deck(n_passes: int = 1, extra: str = "") -> str:
        return (
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0}, rootname=run, "
            'default_order=1, centroid="cen.sdds", random_number_seed=12345 &end\n'
            f"&run_control n_steps=1, n_passes={n_passes} &end\n"
            f"{extra}"
            '&sdds_beam input="beam.sdds", input_type="elegant", reuse_bunch=1 &end\n'
            "&track soft_failure=0 &end\n"
        )


    def cen_cdelta(cen_sdds) -> float:
        names = np.asarray(cen_sdds[0, "ElementName"])
        (idx,) = np.flatnonzero(names == "B")
        return float(np.asarray(cen_sdds[0, "Cdelta"], dtype=float)[idx])


    def page_summary(bcen_sdds, page: int) -> tuple[int, int, list[int], float, float]:
        step = int(bcen_sdds.parameter_dict["Step"].data[page])
        ipass = int(bcen_sdds.parameter_dict["Pass"].data[page])
        npart = sorted({int(v) for v in np.asarray(bcen_sdds[page, "Particles"])})
        cd = np.asarray(bcen_sdds[page, "Cdelta"], dtype=float)
        z = np.asarray(bcen_sdds[page, "Z"], dtype=float)
        if not np.allclose(cd, cd[0], rtol=1e-12, atol=1e-15):
            raise RuntimeError(f"Non-constant Cdelta across slices on page {page}: {cd}")
        return step, ipass, npart, float(cd[0]), float(z[-1])


    def run_case(
        mode: str,
        elem_def: str,
        deltas: np.ndarray,
        *,
        n_passes: int = 1,
        extra: str = "",
    ) -> dict:
        files = {
            "line.lte": make_lattice(elem_def),
            "run.ele": make_deck(n_passes=n_passes, extra=extra),
        }
        if "LGBEND" in elem_def:
            files["lgbend.config"] = LGBEND_CONFIG
        return run(
            files,
            mode=mode,
            beams={"beam.sdds": make_beam(deltas)},
            outputs=("run.bcen", "cen.sdds"),
        )


    def main() -> None:
        defect = False
        twiss_cmd = '&twiss_output filename="twiss.sdds", matched=0, beta_x=1, beta_y=1 &end\n'
        ramp_cmd = (
            "&ramp_elements name=B, item=K1, start_pass=0, end_pass=3, "
            "start_value=0, end_value=3, differential=0, multiplicative=0 &end\n"
        )

        # Serial single-particle controls: sum == mean when N = 1, and Z[-1] anchors centroid[4] scaling.
        z_ref: dict[str, float] = {}
        for elem_name, elem_def, extra in (
            ("LGBEND", LGBEND_BASE, ""),
            ("CCBEND", CCBEND_BASE, twiss_cmd),
        ):
            res = run_case("serial", elem_def, np.array([DELTA_UNIFORM]), extra=extra)
            bcen = res["run.bcen"]
            if bcen.n_pages != 1:
                raise RuntimeError(f"serial {elem_name} N=1 control: expected 1 page, got {bcen.n_pages}")
            _, _, npart, cd, z_end = page_summary(bcen, 0)
            cen_cd = cen_cdelta(res["cen.sdds"])
            if npart != [1]:
                raise RuntimeError(f"serial {elem_name} N=1 control: unexpected Particles={npart}")
            np.testing.assert_allclose([cd, cen_cd], [DELTA_UNIFORM, DELTA_UNIFORM], rtol=1e-12, atol=1e-15)
            z_ref[elem_name] = z_end
            print(
                f"serial {elem_name} control (N=1, delta=0.01): pages=1, Particles={npart}, "
                f"Cdelta={cd:.6g} (cen.sdds={cen_cd:.6g}, expected={DELTA_UNIFORM:.6g}), Z_end={z_end:.6g} m"
            )

        for mode in modes():
            spurious_particles = 1 if mode == "serial" else 2

            # Lead with LGBEND (documented as serial-only for CENTROID_OUTPUT_FILE, tested in both modes).
            for label, deltas in (
                ("N=10 uniform", np.full(10, DELTA_UNIFORM)),
                ("N=10 ramp", DELTA_RAMP),
                ("N=1000 uniform", np.full(1000, DELTA_UNIFORM)),
            ):
                n = len(deltas)
                mean_d = float(np.mean(deltas))
                sum_d = float(np.sum(deltas))
                res = run_case(mode, LGBEND_BASE, deltas)
                bcen = res["run.bcen"]
                if bcen.n_pages != 1:
                    raise RuntimeError(f"{mode} LGBEND {label}: expected 1 page, got {bcen.n_pages}")
                _, _, npart, cd, z_end = page_summary(bcen, 0)
                cen_cd = cen_cdelta(res["cen.sdds"])
                np.testing.assert_allclose(cen_cd, mean_d, rtol=1e-12, atol=1e-15)
                z_rtol = 1e-12 if label != "N=10 ramp" else 1e-6
                np.testing.assert_allclose(z_end, z_ref["LGBEND"], rtol=z_rtol, atol=1e-12)
                print(
                    f"{mode} LGBEND {label}: pages={bcen.n_pages} (expected 1), Particles={npart}, "
                    f"Cdelta={cd:.6g} (expected mean={mean_d:.6g}, cen.sdds={cen_cd:.6g}; sum N*mean={sum_d:.6g})"
                )
                defect |= npart == [n] and math.isclose(cd, sum_d, rel_tol=1e-12)

            # LGBEND multi-pass control (no spurious pages).
            res_lg4 = run_case(mode, LGBEND_BASE, np.full(10, DELTA_UNIFORM), n_passes=4)
            if res_lg4["run.bcen"].n_pages != 4:
                raise RuntimeError(f"{mode} LGBEND 4-pass control: expected 4 pages, got {res_lg4['run.bcen'].n_pages}")
            print(f"{mode} LGBEND 4-pass page control: pages={res_lg4['run.bcen'].n_pages} (expected 4)")

            # LGBEND optimizer off -> header-only 0-page file.
            res_lg0 = run_case(mode, LGBEND_BASE + ", OPTIMIZE_FSE=0", np.full(10, DELTA_UNIFORM))
            lg0_pages = res_lg0["run.bcen"].n_pages
            lg0_cen = cen_cdelta(res_lg0["cen.sdds"])
            np.testing.assert_allclose(lg0_cen, DELTA_UNIFORM, rtol=1e-12, atol=1e-15)
            print(
                f"{mode} LGBEND OPTIMIZE_FSE=0: pages={lg0_pages} (expected 1; cen.sdds Cdelta={lg0_cen:.6g})"
            )
            defect |= lg0_pages == 0

            # CCBEND Symptom 1 (Cdelta = N*mean) + Symptom 2 (spurious reference-ray page on default 1-pass).
            for label, deltas in (
                ("N=10 uniform", np.full(10, DELTA_UNIFORM)),
                ("N=10 ramp", DELTA_RAMP),
                ("N=1000 uniform", np.full(1000, DELTA_UNIFORM)),
            ):
                n = len(deltas)
                mean_d = float(np.mean(deltas))
                sum_d = float(np.sum(deltas))
                res = run_case(mode, CCBEND_BASE, deltas)
                bcen = res["run.bcen"]
                cen_cd = cen_cdelta(res["cen.sdds"])
                np.testing.assert_allclose(cen_cd, mean_d, rtol=1e-12, atol=1e-15)
                p0 = page_summary(bcen, 0)
                z_rtol = 1e-12 if label != "N=10 ramp" else 1e-5
                if bcen.n_pages >= 2:
                    p1 = page_summary(bcen, 1)
                    np.testing.assert_allclose(p1[4], z_ref["CCBEND"], rtol=z_rtol, atol=1e-12)
                    print(
                        f"{mode} CCBEND default {label}: pages={bcen.n_pages} (expected 1); "
                        f"page0 Step/Pass={p0[0]}/{p0[1]} Particles={p0[2]} Cdelta={p0[3]:.6g}; "
                        f"page1 Step/Pass={p1[0]}/{p1[1]} Particles={p1[2]} Cdelta={p1[3]:.6g} "
                        f"(expected mean={mean_d:.6g}, cen.sdds={cen_cd:.6g}; sum N*mean={sum_d:.6g})"
                    )
                    defect |= (
                        bcen.n_pages == 2
                        and p0[0] == p1[0]
                        and p0[1] == p1[1]
                        and p0[2] == [spurious_particles]
                        and p0[3] == 0.0
                        and p1[2] == [n]
                        and math.isclose(p1[3], sum_d, rel_tol=1e-12)
                    )
                else:
                    np.testing.assert_allclose(p0[4], z_ref["CCBEND"], rtol=1e-9, atol=1e-12)
                    print(
                        f"{mode} CCBEND default {label}: pages={bcen.n_pages} (expected 1); "
                        f"page0 Step/Pass={p0[0]}/{p0[1]} Particles={p0[2]} Cdelta={p0[3]:.6g} "
                        f"(expected mean={mean_d:.6g}, cen.sdds={cen_cd:.6g}; sum N*mean={sum_d:.6g})"
                    )
                    defect |= p0[2] == [n] and math.isclose(p0[3], sum_d, rel_tol=1e-12)

            # CCBEND after twiss_output (pre-optimized -> 1 page, no spurious page, but Cdelta still sum).
            res_tw = run_case(mode, CCBEND_BASE, np.full(10, DELTA_UNIFORM), extra=twiss_cmd)
            tw_bcen = res_tw["run.bcen"]
            tw_p0 = page_summary(tw_bcen, 0)
            if tw_bcen.n_pages != 1 or tw_p0[2] != [10]:
                raise RuntimeError(f"{mode} CCBEND after twiss_output: unexpected pages={tw_bcen.n_pages}, p0={tw_p0}")
            print(
                f"{mode} CCBEND after twiss_output: pages={tw_bcen.n_pages} (expected 1, no spurious page), "
                f"Particles={tw_p0[2]}, Cdelta={tw_p0[3]:.6g} (expected mean=0.01)"
            )
            defect |= math.isclose(tw_p0[3], 10.0 * DELTA_UNIFORM, rel_tol=1e-12)

            # CCBEND ramped K1 over 4 passes: without twiss_output (8 pages) and with twiss_output (7 pages).
            for label, extra, exp_bug_pages in (
                ("4-pass ramp K1", ramp_cmd, 8),
                ("4-pass ramp K1 after twiss_output", twiss_cmd + ramp_cmd, 7),
            ):
                res_r = run_case(mode, CCBEND_BASE, np.full(10, DELTA_UNIFORM), n_passes=4, extra=extra)
                r_bcen = res_r["run.bcen"]
                spurious_passes = [
                    page_summary(r_bcen, pg)[1]
                    for pg in range(r_bcen.n_pages)
                    if page_summary(r_bcen, pg)[2] == [spurious_particles]
                ]
                print(
                    f"{mode} CCBEND {label}: pages={r_bcen.n_pages} (expected 4), "
                    f"spurious pages={len(spurious_passes)} on passes {spurious_passes} "
                    f"(Particles=[{spurious_particles}])"
                )
                defect |= r_bcen.n_pages == exp_bug_pages and len(spurious_passes) == exp_bug_pages - 4

            # CCBEND optimizer off -> header-only 0-page file (both plain and after twiss_output).
            for label, extra in (("plain", ""), ("after twiss_output", twiss_cmd)):
                res_cc0 = run_case(
                    mode,
                    CCBEND_BASE + ", OPTIMIZE_FSE=0, OPTIMIZE_DX=0",
                    np.full(10, DELTA_UNIFORM),
                    extra=extra,
                )
                cc0_pages = res_cc0["run.bcen"].n_pages
                cc0_cen = cen_cdelta(res_cc0["cen.sdds"])
                np.testing.assert_allclose(cc0_cen, DELTA_UNIFORM, rtol=1e-12, atol=1e-15)
                print(
                    f"{mode} CCBEND OPTIMIZE_FSE=0,OPTIMIZE_DX=0 ({label}): "
                    f"pages={cc0_pages} (expected 1; cen.sdds Cdelta={cc0_cen:.6g})"
                )
                defect |= cc0_pages == 0

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">Cdelta sum and CCBEND reference-ray pages</small> | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Found<br><small class="bb-scope">optimizer-off zero-page symptom and confirmation of Cdelta sum and CCBEND reference-ray pages</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

