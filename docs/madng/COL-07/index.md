---
title: "COL-07: aper_n1 silently skips invalid negative and inconsistent aperture parameters"
hide:
  - toc
---

# COL-07 — `aper_n1` silently skips invalid negative and inconsistent aperture parameters

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [pipe, src/madl_aper_n1.mad:96–136](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper_n1.mad#L96-L136)<br>[rectellipse, src/madl_aper_n1.mad:52–53](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper_n1.mad#L52-L53)<br>[halo construction, src/madl_aper_n1.mad:313](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper_n1.mad#L313)<br>[slice loop of aper_n1, src/madl_aper_n1.mad:367–375](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper_n1.mad#L367-L375)<br>[aper_n1 error contract, refman/source/mad_cmd_apern1.rst:77](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_apern1.rst#L77)<br>[built-in help, src/help/madh_aper_n1.mad:94–99](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/help/madh_aper_n1.mad#L94-L99)<br>[aper_n1 table and supported kinds, refman/source/mad_cmd_apern1.rst:82–93](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_apern1.rst#L82-L93)<br>[aperture shape definitions, refman/source/mad_gen_elements.rst:918–949](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L918-L949) |

The `aper_n1` command documents that invalid aperture parameters raise an error. Its pipe-polygon builder returns `nil` for negative extents, negative corner parameters, or `racetrack` and `octagon` corner sizes larger than the half-widths, so the slice loop skips the element without a message or row. With a 10 GeV proton beam (emittances 10⁻⁸ m, initial βₓ = βᵧ = 1 m), a marker at s = 1 m with negative `rectangle` or `rectellipse` extents or oversized `racetrack` or `octagon` corners produces zero rows and `n1min` = 999999. Beside a 20 mm circle at s = 2 m, the invalid marker disappears and `aper_n1` reports `n1min` = 63.83 at the circle. Invalid `halo` parameters raise an error.

Run `python COL-07.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-07.py"

    [Download COL-07.py](COL-07.py)

    ```python
    """COL-07: `aper_n1` silently skips invalid negative and inconsistent aperture parameters

    The `aper_n1` command documents that invalid aperture parameters raise an error. Its pipe-polygon
    builder returns `nil` for negative extents, negative corner parameters, or `racetrack` and `octagon`
    corner sizes larger than the half-widths, so the slice loop skips the element without a message or
    row. With a 10 GeV proton beam (emittances 10⁻⁸ m, initial βₓ = βᵧ = 1 m), a marker at s = 1 m with
    negative `rectangle` or `rectellipse` extents or oversized `racetrack` or `octagon` corners produces
    zero rows and `n1min` = 999999. Beside a 20 mm circle at s = 2 m, the invalid marker disappears and
    `aper_n1` reports `n1min` = 63.83 at the circle. Invalid `halo` parameters raise an error.

    The script runs `aper_n1` without tolerances on a 3 m drift line with a marker at s = 1 m carrying
    invalid negative or inconsistent aperture parameters, alone and alongside a 20 mm circular marker at
    s = 2 m. Controls are valid apertures of the same shapes (matched to the analytic margin 6b/(7.3σᵧ)
    at βᵧ(1) = 2 m) and an invalid negative `halo` cut, which raises as documented.
    """

    from __future__ import annotations

    import math

    import _madng

    EMIT = 1e-8  # geometric emittances ex = ey [m]
    BETA0, S_PROBE = 1.0, 1.0  # initial beta [m], marker position [m]
    HALF_Y = 1.5e-3  # vertical half-width of the control apertures [m]
    HALO_PRIMARY, HALO_CUT = 6.0, 7.3  # default halo {6, 8.4, 7.3, 7.3}

    SCRIPT = f"""
    local beam, sequence, aper_n1, beta0 in MAD
    local marker in MAD.element
    local printf in MAD.utility

    local bm = beam {{particle='proton', energy=10, ex={EMIT!r}, ey={EMIT!r}}}
    local function run (key, ap, halo, second)
      local seq = sequence {{l=3, refer='entry',
        marker 'probe' {{at={S_PROBE!r}, aperture=ap}},
        marker 'wide'  {{at=2, aperture=second and {{kind='circle', 0.02}} or false}}}}
      local ok, t = pcall(aper_n1, {{sequence=seq, beam=bm, X0=beta0{{beta11={BETA0!r}, beta22={BETA0!r}}},
                                     cor=0, bbeat=1, dp=0, dparx=0, dpary=0, halo=halo}})
      if ok then
        printf("%s_err = 0\\n%s_rows = %d\\n%s_n1min = %.17g\\n", key, key, #t, key, t.n1min)
        print("minname:"..key, t.n1name)
      else
        printf("%s_err = 1\\n", key)
        print("err:"..key, tostring(t))
      end
    end

    run('rect_ok',  {{kind='rectangle',   2e-3, 1.5e-3}})
    run('two_ok',   {{kind='octagon',     2e-3, 1.5e-3, 5e-4, 5e-4}}, nil, true)
    run('halo_bad', {{kind='rectellipse', 2e-3, 1.5e-3, 2e-3, 1.5e-3}}, {{6, 8.4, -1, 7.3}})
    run('rect_neg', {{kind='rectangle',  -2e-3, 1.5e-3}})
    run('re_neg',   {{kind='rectellipse', 2e-3, 1.5e-3, -2e-3, 1.5e-3}})
    run('race_bad', {{kind='racetrack',   2e-3, 1.5e-3,  2.5e-3, 5e-4}})
    run('oct_bad',  {{kind='octagon',     2e-3, 1.5e-3,  2.5e-3, 5e-4}})
    run('two_bad',  {{kind='octagon',     2e-3, 1.5e-3,  2.5e-3, 5e-4}}, nil, true)
    """


    def main() -> None:
        print(_madng.mad_version())
        # Drift from waist β0 = 1 m at s = 0 to s = 1 m: β(s) = β0 + s²/β0 = 2 m.
        sigma_probe = math.sqrt(EMIT * (BETA0 + S_PROBE**2 / BETA0))
        # Default halo {6, 8.4, 7.3, 7.3} first hits y = HALF_Y at t = HALF_Y / (7.3 σy); n1 = 6 t.
        n1_expected = HALO_PRIMARY * HALF_Y / (HALO_CUT * sigma_probe)

        out = _madng.run_mad(SCRIPT)["stdout"]
        got = _madng.parse_kv(out)
        minnames = {
            ln.split()[0][8:]: (ln.split()[1] if len(ln.split()) > 1 else "")
            for ln in out.splitlines()
            if ln.startswith("minname:")
        }
        print(
            f"Beam size at probe σx = σy = {sigma_probe:.6g} m, expected control n1 = {n1_expected:.6g}"
        )
        print("Controls:")
        control_off = _madng.report(
            [
                (
                    "valid rectangle {2e-3, 1.5e-3}, error (1) or ok (0)",
                    got["rect_ok_err"],
                    0.0,
                    "valid aperture",
                ),
                (
                    "valid rectangle {2e-3, 1.5e-3}, n1min",
                    got["rect_ok_n1min"],
                    n1_expected,
                    "6b/(7.3 σy) at β = 2 m",
                ),
                (
                    "valid octagon + 20 mm circle, n1min",
                    got["two_ok_n1min"],
                    n1_expected,
                    "limited by probe",
                ),
                (
                    "invalid halo {6, 8.4, -1, 7.3}, error (1) or ok (0)",
                    got["halo_bad_err"],
                    1.0,
                    "raises on invalid halo",
                ),
            ],
            rtol=1e-12,
            atol=0,
        )
        print("Invalid aperture parameters (expected error = 1):")
        bad_cases = [
            ("rect_neg", "rectangle {-2e-3, 1.5e-3}"),
            ("re_neg", "rectellipse {2e-3, 1.5e-3, -2e-3, 1.5e-3}"),
            ("race_bad", "racetrack {2e-3, 1.5e-3, 2.5e-3, 5e-4}"),
            ("oct_bad", "octagon {2e-3, 1.5e-3, 2.5e-3, 5e-4}"),
            ("two_bad", "octagon {2e-3, 1.5e-3, 2.5e-3, 5e-4} + 20 mm circle"),
        ]
        rows = []
        for key, desc in bad_cases:
            extra = ""
            if got[f"{key}_err"] == 0:
                at = minnames.get(key, "")
                n1min = got[f"{key}_n1min"]
                n1_str = f"{int(n1min)}" if n1min == 999999.0 else f"{n1min:.4g}"
                extra = f" (skipped: {int(got[f'{key}_rows'])} rows, n1min={n1_str}"
                extra += f" at {at!r})" if at else ")"
            rows.append(
                (
                    f"{desc}, error (1) or ok (0){extra}",
                    got[f"{key}_err"],
                    1.0,
                    "manual: invalid aperture raises",
                )
            )
        defect_off = _madng.report(rows, rtol=0, atol=0)
        _madng.verdict(defect_off and not control_off)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

