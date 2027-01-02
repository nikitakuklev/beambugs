---
title: "IO-26: alter_elements and error_element apply the undivided value of length-like parameters to every piece of a divided element"
hide:
  - toc
---

# IO-26 — alter_elements and error_element apply the undivided value of length-like parameters to every piece of a divided element

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/mad_parse.c:567–568](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L567-L568)<br>[src/mad_parse.c:585–636](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L585-L636)<br>[src/alter.c:342–349](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/alter.c#L342-L349)<br>[src/alter.c:391–433](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/alter.c#L391-L433)<br>[src/vary.c:354–361](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/vary.c#L354-L361)<br>[src/vary.c:719–728](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/vary.c#L719-L728)<br>[src/vary.c:949–962](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/vary.c#L949-L962)<br>[src/load_parameters.c:667–668](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/load_parameters.c#L667-L668)<br>[src/vary.c:792–794](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/vary.c#L792-L794)<br>[doc/elegant.tex:3193–3227](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3193-L3227)<br>[doc/elegant.tex:971–1057](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L971-L1057)<br>[doc/elegant.tex:3336–3430](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3336-L3430) |

When an element is split into N pieces with `divide_elements` or `element_divisions`, `alter_elements` writes the full parameter value to every piece, and `error_element` resets every piece from its undivided backup record before adding any undivided perturbation. For a 0.8000 m `EDRIFT` in four pieces, setting length L = 0.8000 m with `alter_elements` or attaching a zero-amplitude `error_element` on L increases the tracked drift length to 3.200 m; an additive ±0.04000 m error shifts it by ±0.1600 m around 3.200 m. The same fourfold multiplication occurs for `CSBEND` `ANGLE` (0.1600 vs 0.04000 rad) and `RFCA` `VOLT` (4.000 vs 1.000 MeV). Baseline divided lines, `load_parameters` on `EDRIFT` L, and multiplicative `alter_elements` preserve the totals.

Run `python IO-26.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-26.py"

    [Download IO-26.py](IO-26.py)

    ```python
    """IO-26: alter_elements and error_element apply the undivided value of length-like parameters to every piece of a divided element

    When an element is split into N pieces with `divide_elements` or `element_divisions`, `alter_elements` writes the full parameter value to every piece, and `error_element` resets every piece from its undivided backup record before adding any undivided perturbation. For a 0.8000 m `EDRIFT` in four pieces, setting length L = 0.8000 m with `alter_elements` or attaching a zero-amplitude `error_element` on L increases the tracked drift length to 3.200 m; an additive ±0.04000 m error shifts it by ±0.1600 m around 3.200 m. The same fourfold multiplication occurs for `CSBEND` `ANGLE` (0.1600 vs 0.04000 rad) and `RFCA` `VOLT` (4.000 vs 1.000 MeV). Baseline divided lines, `load_parameters` on `EDRIFT` L, and multiplicative `alter_elements` preserve the totals.

    The script splits a 0.8 m EDRIFT, a 0.04 rad CSBEND, and a 1 MV traveling-wave RFCA into four pieces in serial and, with --mpi, three-rank Pelegant. It tests alter_elements (absolute and differential) and error_element (zero amplitude and ±0.04 m) against the divided baseline and analytic kinematics for total path length, bend angle, and energy gain. Baseline divided runs, load_parameters on EDRIFT L, and multiplicative alter_elements are the controls.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_MEV = 100.0
    ME_MEV = 0.51099906
    P0 = P_MEV / ME_MEV
    XP = np.array([0.0, 1e-4, 2e-4, 5e-4, 1e-3, -1e-3], dtype=float)
    PIDS = np.arange(1, len(XP) + 1, dtype=np.int32)
    DIVS = 4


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


    def load_param_table(elem: str, param: str, value: float) -> str:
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
    ) -> tuple[float, float, float, float]:
        """Return (step-1 Twiss s, step-1 arcsin(etaxp), exit x of ray 5, energy gain MeV of ray 1)."""
        deck = (
            f"{pre_setup}\n"
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central_mev={P_MEV}, "
            f"output=out.sdds, random_number_seed=12345{setup_extra} &end\n"
            f"{mid_setup}\n"
            "&twiss_output filename=twi.sdds, matched=0, beta_x=1, beta_y=1, output_at_each_step=1 &end\n"
            "&run_control n_steps=1 &end\n"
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
        x_ray5 = float(out["x"][4])  # xp = 1e-3
        p_out = float(out["p"][0])
        gain_mev = (math.sqrt(p_out**2 + 1.0) - math.sqrt(P0**2 + 1.0)) * ME_MEV
        return s_tot, bend_angle, x_ray5, gain_mev


    def main() -> None:
        defect = False
        lat_drift = "D: EDRIFT, L=0.8\nBL: LINE=(D)\n"
        lat_bend = (
            "B: CSBEND, L=0.8, ANGLE=0.04, N_SLICES=16, INTEGRATION_ORDER=6, "
            "EDGE1_EFFECTS=0, EDGE2_EFFECTS=0, SYNCH_RAD=0, ISR=0\nBL: LINE=(B)\n"
        )
        lat_rf = (
            "C: RFCA, L=0.8, VOLT=1e6, FREQ=10e6, PHASE=90, STANDING_WAVE=0, "
            "END1_FOCUS=0, END2_FOCUS=0, CHANGE_P0=0\nBL: LINE=(C)\n"
        )
        div_d = f"&divide_elements name=D, divisions={DIVS} &end"
        div_b = f"&divide_elements name=B, divisions={DIVS} &end"
        div_c = f"&divide_elements name=C, divisions={DIVS} &end"

        for mode in modes():
            # 1. EDRIFT length cases: (label, pre_setup, mid_setup, post_control, setup_extra, extra_files, exp_lens, control)
            drift_cases = (
                ("EDRIFT divided baseline (control)", div_d, "", "", "", None, (0.8,), True),
                (
                    "EDRIFT load_parameters L=0.8 (control)",
                    div_d,
                    '&load_parameters filename="lp.sdds", change_defined_values=1 &end',
                    "",
                    "",
                    {"lp.sdds": load_param_table("D", "L", 0.8)},
                    (0.8,),
                    True,
                ),
                (
                    "EDRIFT alter_elements multiplicative=1 value=1.25 (control)",
                    div_d,
                    "&alter_elements name=D, item=L, value=1.25, multiplicative=1 &end",
                    "",
                    "",
                    None,
                    (1.0,),
                    True,
                ),
                (
                    "EDRIFT alter_elements value=0.8",
                    div_d,
                    "&alter_elements name=D, item=L, value=0.8 &end",
                    "",
                    "",
                    None,
                    (0.8,),
                    False,
                ),
                (
                    "EDRIFT element_divisions=4 + alter_elements value=0.8",
                    "",
                    "&alter_elements name=D, item=L, value=0.8 &end",
                    "",
                    f", element_divisions={DIVS}",
                    None,
                    (0.8,),
                    False,
                ),
                (
                    "EDRIFT alter_elements differential=1 value=0.2",
                    div_d,
                    "&alter_elements name=D, item=L, value=0.2, differential=1 &end",
                    "",
                    "",
                    None,
                    (1.0,),
                    False,
                ),
                (
                    "EDRIFT error_element amplitude=0",
                    div_d,
                    "",
                    "&error_control &end\n&error_element name=D, item=L, amplitude=0 &end",
                    "",
                    None,
                    (0.8,),
                    False,
                ),
                (
                    "EDRIFT error_element plus_or_minus amplitude=0.04",
                    div_d,
                    "",
                    (
                        "&error_control &end\n"
                        '&error_element name=D, item=L, type="plus_or_minus", amplitude=0.04, bind=1 &end'
                    ),
                    "",
                    None,
                    (0.76, 0.84),
                    False,
                ),
            )
            for label, pre, mid, post, extra_s, extra_f, exp_lens, control in drift_cases:
                s_tot, _, x5, _ = run_line(
                    mode, lat_drift, pre, mid, post, setup_extra=extra_s, extra_files=extra_f
                )
                # In a field-free drift, exit x = L_total * x' (exact for x' = 1e-3, y' = 0).
                l_tracked = x5 / 1e-3
                ok = any(
                    math.isclose(l_tracked, exp_l, rel_tol=1e-12, abs_tol=1e-14)
                    for exp_l in exp_lens
                )
                exp_str = " or ".join(f"{v:g}" for v in exp_lens)
                print(
                    f"{mode} {label}: observed tracked_L={l_tracked:.8g} m (Twiss s={s_tot:.8g} m) "
                    f"expected={exp_str} m (x_exit / x')"
                )
                if control and not ok:
                    raise RuntimeError(f"{mode} {label}: control failed")
                if not control:
                    defect |= not ok

            # 2. CSBEND ANGLE cases.
            bend_cases = (
                ("CSBEND divided baseline (control)", "", "", True),
                ("CSBEND alter_elements ANGLE=0.04", "&alter_elements name=B, item=ANGLE, value=0.04 &end", "", False),
                (
                    "CSBEND error_element ANGLE amplitude=0",
                    "",
                    "&error_control &end\n&error_element name=B, item=ANGLE, amplitude=0 &end",
                    False,
                ),
            )
            for label, mid, post, control in bend_cases:
                s_tot, angle, _, _ = run_line(mode, lat_bend, div_b, mid, post)
                ok = math.isclose(angle, 0.04, rel_tol=1e-10, abs_tol=1e-14)
                print(
                    f"{mode} {label}: observed total_angle={angle:.8g} rad (Twiss s={s_tot:.8g} m) "
                    "expected=0.04 rad (arcsin(etaxp))"
                )
                if control and not ok:
                    raise RuntimeError(f"{mode} {label}: control failed")
                if not control:
                    defect |= not ok

            # 3. RFCA VOLT cases.
            rf_cases = (
                ("RFCA divided baseline (control)", "", "", True),
                ("RFCA alter_elements VOLT=1e6", "&alter_elements name=C, item=VOLT, value=1e6 &end", "", False),
                (
                    "RFCA error_element VOLT amplitude=0",
                    "",
                    "&error_control &end\n&error_element name=C, item=VOLT, amplitude=0 &end",
                    False,
                ),
            )
            for label, mid, post, control in rf_cases:
                _, _, _, gain = run_line(mode, lat_rf, div_c, mid, post)
                ok = math.isclose(gain, 1.0, rel_tol=1e-4)
                print(
                    f"{mode} {label}: observed energy_gain={gain:.8g} MeV "
                    "expected=1 MeV (on-crest traveling-wave cavity)"
                )
                if control and not ok:
                    raise RuntimeError(f"{mode} {label}: control failed")
                if not control:
                    defect |= not ok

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

