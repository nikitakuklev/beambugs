---
title: "TRK-89: Loading or varying VOLT or L of a divided RFCA applies the whole-cavity value to every piece"
hide:
  - toc
---

# TRK-89 — Loading or varying VOLT or L of a divided RFCA applies the whole-cavity value to every piece

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`RFCA` entity description, src/track_data.c:4177](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4177)<br>[`copy_element` division, src/mad_parse.c:588–598](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L588-L598)<br>[`rfca_param`, src/track_data.c:597–599](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L597-L599)<br>[`load_parameters` division scaling, src/load_parameters.c:667–668](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/load_parameters.c#L667-L668)<br>[`assert_parameter_values` guard, src/vary.c:792–794](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/vary.c#L792-L794)<br>[`divide_elements` manual, doc/elegant.tex:3192–3225](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3192-L3225)<br>[`vary_element` manual, doc/elegant.tex:8982–9010](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8982-L9010) |

`RFCA` parameters `VOLT` and `L` lack the `PARAM_DIVISION_RELATED` flag although element division divides both by the piece count `N`. Consequently, `load_parameters` writes the full undivided value to every piece, and `vary_element` bypasses its division guard and silently assigns the full value to every piece. For a 0.8000 m, 1.000 MV, 10.00 MHz crest traveling-wave `RFCA` in four pieces at 100.0 MeV/c, loading or varying nominal `VOLT = 1.000 MV` gives 4.000 MeV gain instead of 1.000 MeV, and loading or varying `L = 0.8000 m` gives 3.200 m tracked path length instead of 0.8000 m. Baseline divided `RFCA`, `load_parameters` on divided `EDRIFT` `L` and `CSBEND` `ANGLE`, and `vary_element` rejection on divided `EDRIFT` `L` preserve the expected totals.

Run `python TRK-89.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-89.py"

    [Download TRK-89.py](TRK-89.py)

    ```python
    """TRK-89: Loading or varying VOLT or L of a divided RFCA applies the whole-cavity value to every piece

    `RFCA` parameters `VOLT` and `L` lack the `PARAM_DIVISION_RELATED` flag although element division divides both by the piece count `N`. Consequently, `load_parameters` writes the full undivided value to every piece, and `vary_element` bypasses its division guard and silently assigns the full value to every piece. For a 0.8000 m, 1.000 MV, 10.00 MHz crest traveling-wave `RFCA` in four pieces at 100.0 MeV/c, loading or varying nominal `VOLT = 1.000 MV` gives 4.000 MeV gain instead of 1.000 MeV, and loading or varying `L = 0.8000 m` gives 3.200 m tracked path length instead of 0.8000 m. Baseline divided `RFCA`, `load_parameters` on divided `EDRIFT` `L` and `CSBEND` `ANGLE`, and `vary_element` rejection on divided `EDRIFT` `L` preserve the expected totals.

    The script splits a 0.8 m, 1 MV, 10 MHz crest traveling-wave RFCA into four pieces with divide_elements (and with element_divisions = 4). It applies load_parameters and vary_element at the nominal whole-cavity VOLT and L and checks the resulting energy gain and cavity length against the undivided cavity. Baseline divided RFCA and divided EDRIFT and CSBEND elements under load_parameters and vary_element serve as controls.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import RunFailure, modes, particles, run, verdict

    P_MEV = 100.0
    ME_MEV = 0.51099906
    P0 = P_MEV / ME_MEV
    DIVS = 4
    XP = np.array([0.0, 1e-4, 2e-4, 5e-4, 1e-3, -1e-3], dtype=float)
    PIDS = np.arange(1, len(XP) + 1, dtype=np.int32)


    def make_beam() -> dict[str, np.ndarray]:
        n = len(XP)
        return {
            "x": np.zeros(n),
            "xp": XP.copy(),
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": PIDS.copy(),
        }


    def param_table(elem: str, param: str, value: float) -> str:
        return (
            "SDDS1\n"
            "&column name=ElementName, type=string &end\n"
            "&column name=ElementParameter, type=string &end\n"
            "&column name=ParameterValue, type=double &end\n"
            "&data mode=ascii &end\n"
            f"1\n{elem} {param} {value:.17g}\n"
        )


    def run_line(
        mode: str,
        lattice: str,
        pre_setup: str,
        mid_setup: str,
        post_control: str,
        *,
        setup_extra: str = "",
        extra_files: dict[str, str] | None = None,
    ) -> tuple[float, float, float, float, float]:
        """Return (Twiss s, arcsin(etaxp), exit x of +1 mrad ray, axial path c*beta*t, gain MeV)."""
        n_idx = ", n_indices=1" if "&vary_element" in post_control else ""
        deck = (
            f"{pre_setup}\n"
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central_mev={P_MEV}, "
            f"output=out.sdds, random_number_seed=12345{setup_extra} &end\n"
            f"{mid_setup}\n"
            "&twiss_output filename=twi.sdds, matched=0, beta_x=1, beta_y=1, output_at_each_step=1 &end\n"
            f"&run_control n_steps=1{n_idx} &end\n"
            f"{post_control}\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        files = {"line.lte": lattice, "run.ele": deck}
        if extra_files:
            files.update(extra_files)
        res = run(files, mode=mode, beams={"beam.sdds": make_beam()}, outputs=("out.sdds", "twi.sdds"))
        twi = res["twi.sdds"]
        s_tot = float(twi[0, "s"][-1])
        bend_angle = math.asin(float(twi[0, "etaxp"][-1]))
        out = particles(res["out.sdds"])
        if not np.array_equal(out["particleID"], PIDS):
            raise RuntimeError("Unexpected output particleIDs")
        x_ray5 = float(out["x"][4])
        p_out = float(out["p"][0])
        gain_mev = (math.sqrt(p_out**2 + 1.0) - math.sqrt(P0**2 + 1.0)) * ME_MEV
        beta_out = p_out / math.sqrt(p_out**2 + 1.0)
        path_m = float(out["t"][0]) * 299792458.0 * beta_out
        return s_tot, bend_angle, x_ray5, path_m, gain_mev


    def main() -> None:
        defect = False
        lat_rf = (
            "C: RFCA, L=0.8, VOLT=1e6, FREQ=10e6, PHASE=90, STANDING_WAVE=0, "
            "END1_FOCUS=0, END2_FOCUS=0, CHANGE_P0=0\nBL: LINE=(C)\n"
        )
        lat_drift = "D: EDRIFT, L=0.8\nBL: LINE=(D)\n"
        lat_bend = (
            "B: CSBEND, L=0.8, ANGLE=0.04, N_SLICES=16, INTEGRATION_ORDER=6, "
            "EDGE1_EFFECTS=0, EDGE2_EFFECTS=0, SYNCH_RAD=0, ISR=0\nBL: LINE=(B)\n"
        )
        div_c = f"&divide_elements name=C, divisions={DIVS} &end"
        div_d = f"&divide_elements name=D, divisions={DIVS} &end"
        div_b = f"&divide_elements name=B, divisions={DIVS} &end"

        for mode in modes():
            # Controls: baseline divided RFCA, load_parameters on divided EDRIFT L and CSBEND ANGLE,
            # and vary_element rejection on divided EDRIFT L.
            s_base, _, x_base, p_base, g_base = run_line(mode, lat_rf, div_c, "", "")
            print(
                f"{mode} RFCA divided baseline (control): gain={g_base:.6f} MeV path={p_base:.6f} m "
                f"(Twiss s={s_base:.6f} m) expected=1.000000 MeV, 0.800000 m (undivided cavity)"
            )
            if not (
                math.isclose(g_base, 1.0, rel_tol=1e-4)
                and math.isclose(p_base, 0.8, rel_tol=1e-4)
                and math.isclose(s_base, 0.8, rel_tol=1e-12)
            ):
                raise RuntimeError(f"Control failed: {mode} RFCA baseline")

            s_d, _, x_d, _, _ = run_line(
                mode,
                lat_drift,
                div_d,
                '&load_parameters filename="lp.sdds", change_defined_values=1 &end',
                "",
                extra_files={"lp.sdds": param_table("D", "L", 0.8)},
            )
            l_d = x_d / 1e-3
            print(
                f"{mode} EDRIFT load_parameters L=0.8 (control): tracked_L={l_d:.6f} m s={s_d:.6f} m "
                "expected=0.800000 m (PARAM_DIVISION_RELATED divides by 4)"
            )
            if not (math.isclose(l_d, 0.8, rel_tol=1e-12) and math.isclose(s_d, 0.8, rel_tol=1e-12)):
                raise RuntimeError(f"Control failed: {mode} EDRIFT load_parameters")

            _, ang_b, _, _, _ = run_line(
                mode,
                lat_bend,
                div_b,
                '&load_parameters filename="lp.sdds", change_defined_values=1 &end',
                "",
                extra_files={"lp.sdds": param_table("B", "ANGLE", 0.04)},
            )
            print(
                f"{mode} CSBEND load_parameters ANGLE=0.04 (control): angle={ang_b:.6f} rad "
                "expected=0.040000 rad (PARAM_DIVISION_RELATED divides by 4)"
            )
            if not math.isclose(ang_b, 0.04, rel_tol=1e-10):
                raise RuntimeError(f"Control failed: {mode} CSBEND load_parameters")

            try:
                run_line(
                    mode,
                    lat_drift,
                    div_d,
                    "",
                    "&vary_element name=D, item=L, initial=0.8, final=0.8, index_number=0, index_limit=1 &end",
                )
                raise RuntimeError(f"Control failed: {mode} EDRIFT vary_element L did not reject")
            except RunFailure as exc:
                if "division-related parameter" not in exc.log:
                    raise RuntimeError(f"Unexpected EDRIFT vary_element error: {exc.log[-400:]}") from exc
                print(
                    f"{mode} EDRIFT vary_element L=0.8 (control): rejected with division-related-parameter error "
                    "expected=rejected (vary.c PARAM_DIVISION_RELATED guard)"
                )

            # Defect cases: load_parameters on divided RFCA VOLT and L (divide_elements and element_divisions).
            for label, pre, extra_s, param, val, exp_gain, exp_l in (
                ("RFCA divide_elements + load_parameters VOLT=1e6", div_c, "", "VOLT", 1e6, 1.0, 0.8),
                (
                    "RFCA element_divisions=4 + load_parameters VOLT=1e6",
                    "",
                    f", element_divisions={DIVS}",
                    "VOLT",
                    1e6,
                    1.0,
                    0.8,
                ),
                ("RFCA divide_elements + load_parameters L=0.8", div_c, "", "L", 0.8, 1.0, 0.8),
            ):
                s_tot, _, x_ray, path_m, gain = run_line(
                    mode,
                    lat_rf,
                    pre,
                    '&load_parameters filename="lp.sdds", change_defined_values=1 &end',
                    "",
                    setup_extra=extra_s,
                    extra_files={"lp.sdds": param_table("C", param, val)},
                )
                print(
                    f"{mode} {label}: gain={gain:.6f} MeV path={path_m:.6f} m (Twiss s={s_tot:.6f} m) "
                    f"x_ray/x_base={x_ray / x_base:.4f} expected={exp_gain:.6f} MeV, {exp_l:.6f} m "
                    "(whole-cavity parameter)"
                )
                ok = (
                    math.isclose(gain, exp_gain, rel_tol=1e-4)
                    and math.isclose(path_m, exp_l, rel_tol=1e-4)
                    and math.isclose(s_tot, exp_l, rel_tol=1e-6)
                )
                defect |= not ok

            # Defect cases: vary_element on divided RFCA VOLT and L (either rejection or correct division is clean).
            for param, val in (("VOLT", 1e6), ("L", 0.8)):
                try:
                    s_tot, _, x_ray, path_m, gain = run_line(
                        mode,
                        lat_rf,
                        div_c,
                        "",
                        f"&vary_element name=C, item={param}, initial={val:.17g}, final={val:.17g}, "
                        "index_number=0, index_limit=1 &end",
                    )
                    print(
                        f"{mode} RFCA divide_elements + vary_element {param}={val:g}: "
                        f"gain={gain:.6f} MeV path={path_m:.6f} m (Twiss s={s_tot:.6f} m) "
                        f"x_ray/x_base={x_ray / x_base:.4f} "
                        "expected=rejected or 1.000000 MeV, 0.800000 m (PARAM_DIVISION_RELATED contract)"
                    )
                    ok = math.isclose(gain, 1.0, rel_tol=1e-4) and math.isclose(path_m, 0.8, rel_tol=1e-4)
                    defect |= not ok
                except RunFailure as exc:
                    if "division-related parameter" not in exc.log:
                        raise
                    print(
                        f"{mode} RFCA divide_elements + vary_element {param}={val:g}: "
                        "rejected with division-related-parameter error (fixed)"
                    )

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

