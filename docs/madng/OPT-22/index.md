---
title: "OPT-22: twiss{trkopt} rejects the documented exact linear coupling functions c1001 and c1010"
hide:
  - toc
---

# OPT-22 — `twiss{trkopt}` rejects the documented exact linear coupling functions `c1001` and `c1010`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_twiss.mad#L867-L877`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L867-L877)<br>[`madl_twiss.mad#L959-L963`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L959-L963)<br>[`madl_gphys.mad#L1322`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1322)<br>[`madl_gphys.mad#L1042-L1051`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1042-L1051)<br>[`mad_cmd_twiss.rst#L144`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L144)<br>[`mad_mod_gphys.rst#L119`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L119) |

`twiss` saves the optical functions named in `trkopt` as columns of its table. The
manual lists `c1001` and `c1010`, the exact driving terms of the linear coupling difference and sum
resonances, but `twiss` stops with `invalid optical function name` when `c1001_` or `c1010_` is
requested. On a 3 m line with thin skew quadrupoles, the first-order terms `f1001_` and `f1010_` are
accepted and saved.

Run `python OPT-22.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-22.py"

    [Download OPT-22.py](OPT-22.py)

    ```python
    """OPT-22: `twiss{trkopt}` rejects the documented exact linear coupling functions `c1001` and `c1010`

    `twiss` saves the optical functions named in `trkopt` as columns of its table. The manual lists
    `c1001` and `c1010`, the exact driving terms of the linear coupling difference and sum resonances,
    but `twiss` stops with `invalid optical function name` when `c1001_` or `c1010_` is requested. On a
    3 m line with thin skew quadrupoles, the first-order terms `f1001_` and `f1010_` are accepted and
    saved.

    The script requests `f1001_`, `f1010_`, `c1001_` and `c1010_` in turn from `twiss` on a 3 m line
    with two thin skew quadrupoles, and records which calls complete. All four names are in the list of
    the manual, so all four calls should complete. As control, the function `optfun` computes the exact
    terms from the map at the end of the line, and must agree with the formula that the manual gives for
    them.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    SCRIPT = r"""
    local sequence, beam, beta0, twiss, gphys in MAD
    local multipole, marker in MAD.element
    local printf in MAD.utility
    local seq = sequence { l=3, refer='entry', beam=beam { particle='proton', energy=10 },
      multipole { at=0, ksl={0,.3} }, multipole { at=1, ksl={0,.4} }, marker 'm' { at=2 } }
    local function run (names)
      return twiss { sequence=seq, X0=beta0 { beta11=2, beta22=3 }, coupling=true, trkopt=names,
                     savemap=true, info=0 }
    end
    for _,name in ipairs{'f1001_', 'f1010_', 'c1001_', 'c1010_'} do
      local ok, err = pcall(run, {name})
      printf("%s_done = %d\n", name, ok and 1 or 0)
      if not ok then printf("error %s: %s\n", name, (tostring(err):gsub('\n.*', ''))) end
    end
    local tw = run()
    local map = tw.__map[#tw] ; map.status = 'Aset'
    printf("kpa = %.17g\n", tw.kpa[#tw])
    for _,k in ipairs{'1001', '1010'} do
      local f, c = tw['f'..k][#tw], gphys.optfun(map, 'c'..k..'_', { beta=seq.beam.beta })
      printf("f%s_re = %.17g\nf%s_im = %.17g\n", k, f.re, k, f.im)
      printf("c%s_re = %.17g\nc%s_im = %.17g\n", k, c.re, k, c.im)
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        out = _madng.run_mad(SCRIPT)["stdout"]
        o = _madng.parse_kv(out)
        kpa = o["kpa"]
        # Manual, trkopt: c = −conj(f) √κ asin(√(1−κ))/√(1−κ), with κ the column kpa.
        scale = math.sqrt(kpa) * math.asin(math.sqrt(1 - kpa)) / math.sqrt(1 - kpa)
        print(f"end of the line: kpa = {kpa:.6g}, c/−conj(f) = {scale:.6g}")
        print("Control cases:")
        controls: list[tuple[str, float, float, str]] = [
            (f"trkopt={{'{name}_'}}, completed", o[f"{name}__done"], 1, "documented name")
            for name in ("f1001", "f1010")
        ]
        for k in ("1001", "1010"):
            why = "formula of the manual from f and kpa"
            controls += [
                (f"optfun 'c{k}_', real part", o[f"c{k}_re"], -scale * o[f"f{k}_re"], why),
                (f"optfun 'c{k}_', imaginary part", o[f"c{k}_im"], scale * o[f"f{k}_im"], why),
            ]
        if _madng.report(controls, rtol=1e-12, atol=1e-14):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Exact linear coupling functions in twiss:")
        defect = _madng.report(
            [
                (f"trkopt={{'{name}_'}}, completed", o[f"{name}__done"], 1, "documented name")
                for name in ("c1001", "c1010")
            ],
            rtol=0,
            atol=0,
        )
        print("\n".join(line for line in out.splitlines() if line.startswith("error ")))
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also the 22 other names of the manual and the values of optfun</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

