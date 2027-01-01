---
title: "TRK-19: A zero-valued angle knob loses the damap in field-free and DKD bends"
hide:
  - toc
---

# TRK-19 — A zero-valued angle knob loses the damap in field-free and `DKD` bends

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_dynmap.mad#L672-L682`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L672-L682)<br>[`mad_dynmap.cpp#L558-L570`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L558-L570)<br>[`madl_dynmap.mad#L803-L808`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L803-L808)<br>[`mad_dynmap.cpp#L663-L667`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L663-L667)<br>[`madl_aper.mad#L111-L120`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_aper.mad#L111-L120)<br>[`mad_val_knobs.rst#L67`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_knobs.rst#L67)<br>[`mad_val_knobs.rst#L112`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_knobs.rst#L112) |

A damap carrying the `angle` of a bend as a parameter (a knob) is lost when the
nominal angle is zero and the body uses the curved drift, which happens for a field-free `sbend`
(`k0=0`) under either `TKT` or `DKD` in both the Lua and compiled maps. The curved drift divides by
the curvature, and `track` warns that the damap left the domain of `inv`. The derivative is finite:
a straight ray entering on axis through a field-free 1 m `sbend` gives horizontal exit derivative
∂x/∂angle = 0.5 m, matching the analytic limit l/2 (l the length). Nonzero angles and the default
`TKT` `sbend` survive and return the expected derivative.

Run `python TRK-19.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-19.py"

    [Download TRK-19.py](TRK-19.py)

    ```python
    """TRK-19: A zero-valued angle knob loses the damap in field-free and `DKD` bends

    A damap carrying the `angle` of a bend as a parameter (a knob) is lost when the nominal angle is
    zero and the body uses the curved drift, which happens for a field-free `sbend` (`k0=0`) under
    either `TKT` or `DKD` in both the Lua and compiled maps. The curved drift divides by the curvature,
    and `track` warns that the damap left the domain of `inv`. The derivative is finite: a straight ray
    entering on axis through a field-free 1 m `sbend` gives horizontal exit derivative ∂x/∂angle = 0.5
    m, matching the analytic limit l/2 (l the length). Nonzero angles and the default `TKT` `sbend`
    survive and return the expected derivative.

    The script tracks a first-order damap with one parameter added to the angle of a 1 m `sbend`, at
    angle 0 and 0.01 rad, under `TKT` and `DKD` in both the Lua and C++ maps. The expected ∂x/∂angle
    is that of a straight ray in the frame of the exit face for `k0=0`, and zero for the default bend
    whose field follows the angle. Nonzero angles and the default `TKT` `sbend` at zero angle are the
    control cases.
    """

    import math
    import sys

    import _madng

    A1 = 0.01  # nonzero angle of the control cases [rad]

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local sbend in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    local els = {
      sbend_def = \ -> { l=1, model='TKT' },
      sbend_tkt = \ -> { l=1, k0=0, model='TKT' },
      sbend_dkd = \ -> { l=1, k0=0, model='DKD' },
    }
    for name,mk in pairs(els) do
      for state,angle in pairs{ zero=0, finite=0.01 } do
        for flow,cmap in pairs{ lua=false, cpp=true } do
          local X0 = damap { nv=6, np=1, mo=1, po=1, pn={'da'} }
          local mag = sbend 'mag' (mk())
          mag.angle = angle + X0.da
          local _, m = track { sequence=sequence { refer='entry', mag }, beam=b, X0=X0, fringe=false,
                               cmap=cmap, save=false }
          local k = name..'_'..state..'_'..flow
          printf("%s_n = %d\n%s_dx = %.17g\n", k, m.npar, k, m[1].x:get'0000001')
        end
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        run = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(run["stdout"], finite=False)  # a lost damap holds NaN
        # Orbit through the element for an entry on the axis. Without dipole field the ray is straight
        # and meets the exit plane of a sector of length 1 m at x(a) = (1/cos a − 1)/a, so dx/da = 1/2 at
        # a = 0. The default sbend has k0 = a/l: the ray follows the arc and dx/da = 0.
        a = A1
        straight = (math.tan(a) / math.cos(a) * a - (1 / math.cos(a) - 1)) / a**2
        ray, arc = "straight ray, d/da (1/cos a − 1)/a", "the orbit is the arc"

        def show(name, state, label, expected, how, tol=1e-10):
            good = True
            for flow, text in (("lua", "Lua"), ("cpp", "C++")):
                n, dx = o[f"{name}_{state}_{flow}_n"], o[f"{name}_{state}_{flow}_dx"]
                ok = n == 1 and abs(dx - expected) <= tol
                good = good and ok
                seen = f"dx/da = {dx:.4g}" if n == 1 else f"damap lost, dx/da = {dx:g}"
                print(
                    f"{label}, {text}: observed {seen}, expected {expected:.4g} ({how}), {'agrees' if ok else 'off'}"
                )
            return good

        print("Control cases:")
        controls = [
            show("sbend_tkt", "finite", "sbend k0=0 TKT, a = 0.01", straight, ray),
            show("sbend_dkd", "finite", "sbend k0=0 DKD, a = 0.01", straight, ray),
            show("sbend_def", "zero", "default sbend TKT, a = 0", 0, arc),
        ]
        if not all(controls):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Field-free curved bodies at a = 0:")
        good = [
            show("sbend_tkt", "zero", "sbend k0=0 TKT", 0.5, ray),
            show("sbend_dkd", "zero", "sbend k0=0 DKD", 0.5, ray),
        ]
        warnings = [ln for ln in run["stderr"].splitlines() if "out of the domain" in ln]
        print(
            f"{len(warnings)} warnings, first: {warnings[0].split('track: ')[-1] if warnings else 'none'}"
        )
        _madng.verdict(not all(good))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">field-free `sbend`, `TKT`</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Found<br><small class="bb-scope">field-free `sbend`, `TKT` and `DKD`</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also `rbend`, powered `DKD` `sbend` and curved `sextupole`</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

