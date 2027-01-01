---
title: "COL-06: radiate matches strings by substring instead of rejecting unknown values"
hide:
  - toc
---

# COL-06 — `radiate` matches strings by substring instead of rejecting unknown values

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [radiate boolean normalization, src/madl_track.mad:468](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L468)<br>[radiate parsing, src/madl_track.mad:613–642](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L613-L642)<br>[radiate attribute, refman/source/mad_cmd_track.rst:204–207](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L204-L207)<br>[mtable radiate header, refman/source/mad_cmd_track.rst:363–364](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L363-L364) |

The `track` command documents `radiate` as accepting booleans or the strings `'damping'`, `'average'`, `'quantum'` and `'photon'` with an optional trailing `'+'`, and states that any other string raises an error. Option parsing checks for unanchored substrings (`damp`, `aver`, `quan`, `phot` and `+`), so invalid strings containing those fragments silently activate radiation. For a 9 GeV positron in a 4 m, 0.08 rad sector bend, `'nodamp'` and `'damp_only'` silently enable damping with relative energy change Δpₜ = −1.642 × 10⁻⁵, `'noquantum'` enables quantum radiation, `'nophoton'` emits 12 tracked photons at seed 173, and `'+damping'` enables `'damping+'`. Strings without those fragments raise an error.

Run `python COL-06.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-06.py"

    [Download COL-06.py](COL-06.py)

    ```python
    """COL-06: `radiate` matches strings by substring instead of rejecting unknown values

    The `track` command documents `radiate` as accepting booleans or the strings `'damping'`,
    `'average'`, `'quantum'` and `'photon'` with an optional trailing `'+'`, and states that any other
    string raises an error. Option parsing checks for unanchored substrings (`damp`, `aver`, `quan`,
    `phot` and `+`), so invalid strings containing those fragments silently activate radiation. For a
    9 GeV positron in a 4 m, 0.08 rad sector bend, `'nodamp'` and `'damp_only'` silently enable damping
    with relative energy change Δpₜ = −1.642 × 10⁻⁵, `'noquantum'` enables quantum radiation,
    `'nophoton'` emits 12 tracked photons at seed 173, and `'+damping'` enables `'damping+'`. Strings
    without those fragments raise an error.

    The script runs `track` on a 4 m, 0.08 rad sector bend for a 9 GeV positron with valid control
    settings (`false`, `'damping'`, `'bogus'`) and invalid strings that contain documented mode
    substrings (`'nodamp'`, `'no_damping'`, `'damp_only'`, `'noquantum'`, `'nophoton'`, `'+damping'`).
    Expected outcomes follow the manual: valid strings succeed and match the Liénard loss, while every
    invalid string raises an error.
    """

    from __future__ import annotations

    import math

    import _madng

    # CODATA 2018 constants as in MAD-NG: elementary charge [C], permittivity [F/m], electron mass [GeV].
    QE, EPS0, M_E = 1.602176634e-19, 8.8541878128e-12, 0.51099895000e-3
    ENERGY, LENGTH, ANGLE, SEED = 9.0, 4.0, 0.08, 173

    SCRIPT = f"""
    local beam, sequence, track in MAD
    local sbend in MAD.element
    local printf in MAD.utility

    local bm = beam {{particle='positron', energy={ENERGY!r}}}
    local function run (key, mode)
      MAD.gmath.randseed({SEED!r})
      local seq = sequence {{l={LENGTH!r}, refer='entry',
                             sbend 'b' {{at=0, l={LENGTH!r}, angle={ANGLE!r}, fringe=0}}}}
      local ok, t, f = pcall(track, {{sequence=seq, beam=bm, X0={{{{x=0}}}},
                                      radiate=mode, nslice=3, aper=false, info=0}})
      if ok then
        printf("%s_err = 0\\n%s_pt = %.17g\\n%s_npar = %d\\n", key, key, f[1].pt, key, f.npar)
        print("mode:"..key, tostring(t.radiate))
      else
        printf("%s_err = 1\\n", key)
        print("err:"..key, tostring(t))
      end
    end

    run('off',       false)
    run('damping',   'damping')
    run('bogus',     'bogus')
    run('nodamp',    'nodamp')
    run('no_damp',   'no_damping')
    run('damp_only', 'damp_only')
    run('noquantum', 'noquantum')
    run('nophoton',  'nophoton')
    run('plus_pre',  '+damping')
    """


    def main() -> None:
        print(_madng.mad_version())
        pc = math.sqrt(ENERGY**2 - M_E**2)
        beta = pc / ENERGY
        gamma = ENERGY / M_E
        r_e = 1e-9 * QE / (4 * math.pi * EPS0 * M_E)
        dpt_larmor = -(2 / 3) * r_e * beta**2 * gamma**3 * (ANGLE**2) / LENGTH

        out = _madng.run_mad(SCRIPT)["stdout"]
        got = _madng.parse_kv(out)
        modes = {ln.split()[0][5:]: ln.split()[1] for ln in out.splitlines() if ln.startswith("mode:")}
        print("Controls:")
        # Constant-energy Liénard formula matches to ~1.4e-5 relative because pt drops across the 3 slices.
        control_off = _madng.report(
            [
                ("radiate=false, rejected (1) or accepted (0)", got["off_err"], 0.0, "valid boolean"),
                ("radiate=false, Δpt", got["off_pt"], 0.0, "no radiation"),
                (
                    "radiate='damping', rejected (1) or accepted (0)",
                    got["damping_err"],
                    0.0,
                    "valid mode",
                ),
                (
                    "radiate='damping', Δpt",
                    got["damping_pt"],
                    dpt_larmor,
                    "Liénard −(2/3) rₑ β² γ³ θ²/L",
                ),
                (
                    "radiate='bogus', rejected (1) or accepted (0)",
                    got["bogus_err"],
                    1.0,
                    "unknown string rejected",
                ),
            ],
            rtol=1e-4,
            atol=1e-16,
        )
        print("Invalid strings containing mode substrings (expected rejected = 1):")
        bad_cases = [
            ("nodamp", "'nodamp'"),
            ("no_damp", "'no_damping'"),
            ("damp_only", "'damp_only'"),
            ("noquantum", "'noquantum'"),
            ("nophoton", "'nophoton'"),
            ("plus_pre", "'+damping'"),
        ]
        rows = []
        for key, name in bad_cases:
            extra = ""
            if got[f"{key}_err"] == 0:
                extra = f" (accepted as {modes[key]!r}, Δpt={got[f'{key}_pt']:.4g}, npar={int(got[f'{key}_npar'])})"
            rows.append(
                (
                    f"radiate={name}, rejected (1) or accepted (0){extra}",
                    got[f"{key}_err"],
                    1.0,
                    "manual: any other string raises",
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
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

