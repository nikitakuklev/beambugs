---
title: "MAP-05: fld2vec scales odd-dimension generating functions by pair-to-variable degree ratio"
hide:
  - toc
---

# MAP-05 — `fld2vec` scales odd-dimension generating functions by pair-to-variable degree ratio

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [`madl_damap.mad#L872-L888`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_damap.mad#L872-L888)<br>[`mad_tpsa_ops.c#L793-L819`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa_ops.c#L793-L819)<br>[`mad_tpsa_mops.c#L408-L435`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa_mops.c#L408-L435)<br>[`mad_ctpsa_mops.c#L19-L20`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_ctpsa_mops.c#L19-L20)<br>[`mad_tpsa.c#L352-L370`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa.c#L352-L370)<br>[`madl_gphys.mad#L1874`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1874)<br>[`madl_gphys.mad#L2329`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2329)<br>[`mad_mod_diffmap.rst#L254-L257`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_diffmap.rst#L254-L257)<br>[`mad_val_hamiltonian.rst#L116`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_hamiltonian.rst#L116) |

Calling `damap:fld2vec` or `cdamap:fld2vec` in odd variable dimension nv scales each
monomial of the recovered generating function by dₚ/dᵥ, the ratio of its degree dₚ in the nv − 1
paired variables to its total variable degree dᵥ. Both `vec2fld` and `fld2vec` exclude the trailing
unpaired variable from canonical pairing, while `mad_tpsa_fld2vec` divides by dᵥ via `sclord`,
excluding only parameters. For a 5D generating function h = 2x³pt + xy pt², `fld2vec(vec2fld(h))`
returns 1.5x³pt + 0.5xy pt² (ratios 0.75 and 0.5 instead of 1), breaking the `vec2fld` round trip.
Even-dimension maps (with or without parameters) and normal-form callers, which compensate the
ratio, are unaffected.

Run `python MAP-05.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-05.py"

    [Download MAP-05.py](MAP-05.py)

    ```python
    """MAP-05: `fld2vec` scales odd-dimension generating functions by pair-to-variable degree ratio

    Calling `damap:fld2vec` or `cdamap:fld2vec` in odd variable dimension nv scales each monomial of the
    recovered generating function by dₚ/dᵥ, the ratio of its degree dₚ in the nv − 1 paired variables to
    its total variable degree dᵥ. Both `vec2fld` and `fld2vec` exclude the trailing unpaired variable
    from canonical pairing, while `mad_tpsa_fld2vec` divides by dᵥ via `sclord`, excluding only
    parameters. For a 5D generating function h = 2x³pt + xy pt², `fld2vec(vec2fld(h))` returns
    1.5x³pt + 0.5xy pt² (ratios 0.75 and 0.5 instead of 1), breaking the `vec2fld` round trip.
    Even-dimension maps (with or without parameters) and normal-form callers, which compensate the
    ratio, are unaffected.

    The script applies `vec2fld` followed by `fld2vec` to generating functions on 5D, 3D, and 5D+1p real
    maps and a 5D complex map, comparing each recovered monomial against the input and measuring the
    `vec2fld` round-trip field residual. Controls check 6D, 4D+1p, and 6D+1p maps, which recover every
    monomial with ratio 1.
    """

    import sys

    import _madng

    SCRIPT = r"""
    local damap, cdamap in MAD
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, v) end

    local function field_rel_err (m, h)
      local G = m:vec2fld(h)
      local H = G:fld2vec()
      local G2 = m:vec2fld(H)
      local num, den = 0, 0
      for i=1,#G do num = num + (G2[i] - G[i]):norm() ; den = den + G[i]:norm() end
      return H, num / den
    end

    -- Controls: even variable dimension, with and without parameters
    local m6 = damap { nv=6, mo=4 }
    local h6, r6 = field_rel_err(m6, 2*m6.x^3*m6.pt + m6.x*m6.y*m6.pt^2)
    out('c6_a', h6:get('300001')) out('c6_b', h6:get('101002')) out('c6_res', r6)

    local m4p = damap { nv=4, np=1, mo=3, po=1 }
    local h4p, r4p = field_rel_err(m4p, m4p.x^2*m4p[5])
    out('c4p_a', h4p:get('20001')) out('c4p_res', r4p)

    local m6p = damap { nv=6, np=1, mo=4, po=1 }
    local h6p, r6p = field_rel_err(m6p, m6p.x^3*m6p.pt*m6p[7])
    out('c6p_a', h6p:get('3000011')) out('c6p_res', r6p)

    -- Odd variable dimension cases
    local m5 = damap { nv=5, mo=4 }
    local h5, r5 = field_rel_err(m5, 2*m5.x^3*m5.pt + m5.x*m5.y*m5.pt^2)
    out('d5_a', h5:get('30001')) out('d5_b', h5:get('10102')) out('d5_res', r5)

    local cm5 = cdamap { nv=5, mo=4 }
    local ch5 = cm5:vec2fld((2 + 1i)*cm5.x^3*cm5.pt):fld2vec()
    local ccoef = ch5:get('30001')
    out('cd5_re', ccoef.re) out('cd5_im', ccoef.im)

    local m3 = damap { nv=3, mo=4 }
    local h3, r3 = field_rel_err(m3, m3.x^2*m3.pt)
    out('d3_a', h3:get('201')) out('d3_res', r3)

    local m5p = damap { nv=5, np=1, mo=4, po=1 }
    local h5p, r5p = field_rel_err(m5p, m5p.x^2*m5p.pt*m5p[6])
    out('d5p_a', h5p:get('200011')) out('d5p_res', r5p)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        print("Control cases (even variable dimension):")
        controls = _madng.report(
            [
                ("6D coef of x³pt", o["c6_a"], 2.0, "even nv: dₚ/dᵥ = 1"),
                ("6D coef of xy pt²", o["c6_b"], 1.0, "even nv: dₚ/dᵥ = 1"),
                ("6D field round-trip residual", o["c6_res"], 0.0, "vec2fld(fld2vec(G)) = G"),
                ("4D+1p coef of x²k", o["c4p_a"], 1.0, "parameters excluded by sclord"),
                ("4D+1p field round-trip residual", o["c4p_res"], 0.0, "vec2fld(fld2vec(G)) = G"),
                ("6D+1p coef of x³pt k", o["c6p_a"], 1.0, "even nv with parameter"),
                ("6D+1p field round-trip residual", o["c6p_res"], 0.0, "vec2fld(fld2vec(G)) = G"),
            ],
            rtol=1e-13,
            atol=1e-13,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print("Odd-dimension cases:")
        defect = _madng.report(
            [
                ("5D coef of x³pt (dₚ=3, dᵥ=4)", o["d5_a"], 2.0, "input coef 2; scaled by 3/4"),
                ("5D coef of xy pt² (dₚ=2, dᵥ=4)", o["d5_b"], 1.0, "input coef 1; scaled by 2/4"),
                ("5D field round-trip residual", o["d5_res"], 0.0, "vec2fld(fld2vec(G)) = G"),
                ("5D cdamap Re(x³pt)", o["cd5_re"], 2.0, "input Re 2; scaled by 3/4"),
                ("5D cdamap Im(x³pt)", o["cd5_im"], 1.0, "input Im 1; scaled by 3/4"),
                ("3D coef of x²pt (dₚ=2, dᵥ=3)", o["d3_a"], 1.0, "input coef 1; scaled by 2/3"),
                ("3D field round-trip residual", o["d3_res"], 0.0, "vec2fld(fld2vec(G)) = G"),
                ("5D+1p coef of x²pt k (dₚ=2, dᵥ=3)", o["d5p_a"], 1.0, "input coef 1; scaled by 2/3"),
                ("5D+1p field round-trip residual", o["d5p_res"], 0.0, "vec2fld(fld2vec(G)) = G"),
            ],
            rtol=1e-13,
            atol=1e-13,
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

