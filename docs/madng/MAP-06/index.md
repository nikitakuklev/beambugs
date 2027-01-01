---
title: "MAP-06: tpsa:totable() without parameters overwrites variable coefficients with parametric terms"
hide:
  - toc
---

# MAP-06 — `tpsa:totable()` without parameters overwrites variable coefficients with parametric terms

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_gtpsa.mad#L537-L546`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gtpsa.mad#L537-L546)<br>[`madl_gtpsa.mad#L2178-L2180`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gtpsa.mad#L2178-L2180)<br>[`madl_gtpsa.mad#L548-L551`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gtpsa.mad#L548-L551)<br>[`mad_mod_diffalg.rst#L165`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_diffalg.rst#L165) |

Calling `totable()` without `true` on a real or complex TPSA with parameters truncates
every monomial key to the nv variable exponents (excluding parameters), so parametric terms overwrite
pure-variable coefficients. The iterator visits all nonzero monomials, appending duplicate keys to
the array part and overwriting the map entry with the last visited coefficient. For
f = 1 + 3x + 4xk₁ + 7xk₂ + 2px k₁² (two variables, two parameters), `t = f:totable()` repeats `"10"`
three times, sets `t["10"] = 7` instead of 3, and sets `t["01"] = 2` where px has coefficient 0;
`fromtable` then constructs a corrupted series. Calling `totable(true)` and non-parametric series
are unaffected.

Run `python MAP-06.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-06.py"

    [Download MAP-06.py](MAP-06.py)

    ```python
    """MAP-06: `tpsa:totable()` without parameters overwrites variable coefficients with parametric terms

    Calling `totable()` without `true` on a real or complex TPSA with parameters truncates every
    monomial key to the nv variable exponents (excluding parameters), so parametric terms overwrite
    pure-variable coefficients. The iterator visits all nonzero monomials, appending duplicate keys to
    the array part and overwriting the map entry with the last visited coefficient. For
    f = 1 + 3x + 4xk₁ + 7xk₂ + 2px k₁² (two variables, two parameters), `t = f:totable()` repeats `"10"`
    three times, sets `t["10"] = 7` instead of 3, and sets `t["01"] = 2` where px has coefficient 0;
    `fromtable` then constructs a corrupted series. Calling `totable(true)` and non-parametric series
    are unaffected.

    The script constructs f = 1 + 3x + 4xk₁ + 7xk₂ + 2px k₁² as both a `tpsa` and a `ctpsa` (two
    variables, two parameters), inspects the keys and values returned by `totable()`, and reconstructs
    the series via `fromtable`. Controls check `totable(true)` on the same parametric series and
    `totable()` on a non-parametric series.
    """

    import sys

    import _madng

    SCRIPT = r"""
    local gtpsad, tpsa in MAD
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end

    -- Parametric descriptor: 2 variables (x, px), 2 parameters (k1, k2)
    local d = gtpsad { nv=2, mo=3, np=2, po=2 }
    local x, px = tpsa(d):setvar(0, 1), tpsa(d):setvar(0, 2)
    local k1, k2 = tpsa(d):setprm(0, 1), tpsa(d):setprm(0, 2)
    local f = 1 + 3*x + 4*x*k1 + 7*x*k2 + 2*px*k1^2

    -- Control 1: totable(true) includes parameter exponents
    local tp = f:totable(true)
    out('tp_len', #tp)
    out('tp_0000', tp['0000'] or 0)
    out('tp_1000', tp['1000'] or 0)
    out('tp_1010', tp['1010'] or 0)
    out('tp_1001', tp['1001'] or 0)
    out('tp_0120', tp['0120'] or 0)
    out('tp_0100', tp['0100'] or 0)

    -- Control 2: non-parametric TPSA
    local d0 = gtpsad(2, 3)
    local x0 = tpsa(d0):setvar(0, 1)
    local f0 = 1 + 3*x0
    local t0 = f0:totable()
    out('t0_len', #t0)
    out('t0_00', t0['00'] or 0)
    out('t0_10', t0['10'] or 0)

    -- Defect: default totable() on parametric tpsa
    local t = f:totable()
    local dup10 = 0
    for i=1,#t do if t[i] == '10' then dup10 = dup10 + 1 end end
    out('t_len', #t)
    out('t_dup10', dup10)
    out('t_00', t['00'] or 0)
    out('t_10', t['10'] or 0)
    out('t_01', t['01'] or 0)
    local r = tpsa(d):fromtable(t)
    out('r_1000', r:get('1000'))
    out('r_0100', r:get('0100'))
    out('r_1001', r:get('1001'))

    -- Defect: same behaviour on ctpsa
    local cf = f:cplx()
    local ct = cf:totable()
    out('ct_10_re', (ct['10'] or 0i).re)
    out('ct_01_re', (ct['01'] or 0i).re)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        print("Control cases:")
        controls = _madng.report(
            [
                ("totable(true) entry count", o["tp_len"], 5.0, "5 distinct monomials"),
                ("totable(true)['1000']", o["tp_1000"], 3.0, "pure x coefficient"),
                ("totable(true)['1010']", o["tp_1010"], 4.0, "x k₁ coefficient"),
                ("totable(true)['1001']", o["tp_1001"], 7.0, "x k₂ coefficient"),
                ("totable(true)['0120']", o["tp_0120"], 2.0, "px k₁² coefficient"),
                ("totable(true)['0100']", o["tp_0100"], 0.0, "no pure px term"),
                ("non-parametric totable() count", o["t0_len"], 2.0, "1 + 3x has 2 terms"),
                ("non-parametric totable()['10']", o["t0_10"], 3.0, "pure x coefficient"),
            ],
            rtol=0,
            atol=1e-14,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print("Default totable() on parametric tpsa and ctpsa:")
        defect = _madng.report(
            [
                ("tpsa totable() count of '10' keys", o["t_dup10"], 1.0, "unique key per monomial"),
                ("tpsa totable()['10']", o["t_10"], 3.0, "pure x coefficient"),
                ("tpsa totable()['01']", o["t_01"], 0.0, "no pure px term"),
                ("fromtable(totable()) coef of x", o["r_1000"], 3.0, "pure x coefficient"),
                ("fromtable(totable()) coef of px", o["r_0100"], 0.0, "no pure px term"),
                ("ctpsa totable()['10'] real part", o["ct_10_re"], 3.0, "pure x coefficient"),
                ("ctpsa totable()['01'] real part", o["ct_01_re"], 0.0, "no pure px term"),
            ],
            rtol=0,
            atol=1e-14,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

