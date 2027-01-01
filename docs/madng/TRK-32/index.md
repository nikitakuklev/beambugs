---
title: "TRK-32: A body step of zero length set by a position knob loses the damap in bends"
hide:
  - toc
---

# TRK-32 — A body step of zero length set by a position knob loses the damap in bends

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L1079-L1116`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1079-L1116)<br>[`madl_dynmap.mad#L766-L768`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L766-L768)<br>[`mad_dynmap.cpp#L648-L650`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L648-L650)<br>[`mad_gen_elements.rst#L885`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L885)<br>[`tests/utests/track.mad#L769-L786`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/tests/utests/track.mad#L769-L786)<br>[`tests/utests/trackcross.mad#L1145-L1190`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/tests/utests/trackcross.mad#L1145-L1190)<br>[`mad_val_knobs.rst#L112`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_knobs.rst#L112) |

When a damap parameter (a knob) sets the relative position `sat` of a sub-element at
the entrance (`sat = 0`) or exit (`sat = 1`) of an `sbend` or `rbend`, the damap is lost. The body
step before or after the sub-element then has zero nominal length, and the bend map calls `invsqrt`
on a series with zero constant part, prompting a domain warning. Even for a field-free `marker` in
a 1 m, 0.1 rad bend, 0 of 1 damaps survive instead of returning the plain-bend map with zero
derivative ∂x/∂`sat` (x the horizontal coordinate). Fixed positions at 0 or 1 and knobs at interior
positions survive and give the expected map.

Run `python TRK-32.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-32.py"

    [Download TRK-32.py](TRK-32.py)

    ```python
    """TRK-32: A body step of zero length set by a position knob loses the damap in bends

    When a damap parameter (a knob) sets the relative position `sat` of a sub-element at the entrance
    (`sat = 0`) or exit (`sat = 1`) of an `sbend` or `rbend`, the damap is lost. The body step before
    or after the sub-element then has zero nominal length, and the bend map calls `invsqrt` on a series
    with zero constant part, prompting a domain warning. Even for a field-free `marker` in a 1 m, 0.1
    rad bend, 0 of 1 damaps survive instead of returning the plain-bend map with zero derivative
    ∂x/∂`sat` (x the horizontal coordinate). Fixed positions at 0 or 1 and knobs at interior positions
    survive and give the expected map.

    The script tracks order-1 damaps with one parameter p in the `sat` of a `marker` inside a 1 m, 0.1
    rad `sbend` and `rbend`, at `sat` = 0, 0.3 and 1, in both the Lua and C++ maps. Because a marker
    has no physics, the damap must survive with `x = 0`, `∂x/∂p = 0` and the focusing element R₂₁ of
    the plain bend. Fixed marker positions at 0 and 1 and knobs at the interior position 0.3 are the
    control cases.
    """

    import math
    import sys

    import _madng

    L, TH = 1.0, 0.1  # bend length [m] and angle [rad]

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local E = MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    local parents = {
      sbend = \... -> E.sbend { at=0, l=1, angle=0.1, fringe=0, ... },
      rbend = \... -> E.rbend { at=0, l=1, angle=0.1, fringe=0, ... },
    }
    local function run (key, parent, make)
      for _,flow in ipairs{ 'lua', 'cpp' } do
        local X = damap { nv=6, mo=1, np=1, po=1, pn={'p'} }
        local e = parents[parent](unpack(make(X.p)))
        local _, m = track { sequence=sequence { l=1, refer='entry', e }, beam=b, X0=X,
                             cmap=flow == 'cpp', save=false }
        local k = key..'_'..flow
        printf("%s_n = %d\n", k, m.npar)
        if m.npar == 1 then
          printf("%s_x = %.17g\n%s_dx = %.17g\n%s_R21 = %.17g\n",
                 k, m[1].x:get0(), k, m[1].x:get'0000001', k, m[1].px:get'1000000')
        end
      end
    end
    for _,parent in ipairs{ 'sbend', 'rbend' } do
      run(parent..'_plain', parent, \ -> {})
      for _,name in ipairs{ 'entry', 'inside', 'exit' } do
        local sat = ({ entry=0, inside=0.3, exit=1 })[name]
        run(parent..'_number_'..name, parent, \ -> { E.marker { sat=sat } })
        run(parent..'_knob_'..name  , parent, \p -> { E.marker { sat=sat+p } })
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        run = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(run["stdout"])
        where = {"entry": 0.0, "inside": 0.3, "exit": 1.0}
        # Closed-form horizontal focusing with fringe=0: R21 = −(θ/l) sin θ for sbend, 0 for rbend
        # (parallel pole faces cancel sector focusing).
        expected_r21 = {"sbend": -(TH / L) * math.sin(TH), "rbend": 0.0}
        for parent, ref in expected_r21.items():
            if abs(o[f"{parent}_plain_lua_R21"] - ref) > 1e-13:
                sys.exit(f"Plain {parent} R21 disagrees with closed form; the comparison is invalid.")

        def show(parent, how, name):
            a, good = where[name], True
            place = f"{a:g}{' + p' if how == 'knob' else ''}"
            ref_r21 = expected_r21[parent]
            for flow, text in (("lua", "Lua"), ("cpp", "C++")):
                key = f"{parent}_{how}_{name}_{flow}"
                alive = o[f"{key}_n"] == 1
                ok = (
                    alive
                    and abs(o[f"{key}_x"]) < 1e-14
                    and abs(o[f"{key}_dx"]) < 1e-14
                    and abs(o[f"{key}_R21"] - ref_r21) < 1e-13
                )
                seen = (
                    f"1 alive, ∂x/∂p = {o[f'{key}_dx']:.4g} m, R21 = {o[f'{key}_R21']:.4g} m⁻¹"
                    if alive
                    else "damap lost"
                )
                print(
                    f"{parent}, marker at {place}, {text}: observed {seen}, "
                    f"expected 1 alive, ∂x/∂p = 0 m, R21 = {ref_r21:.4g} m⁻¹ (closed form), "
                    f"{'agrees' if ok else 'off'}"
                )
                good = good and ok
            return good

        print("Control cases:")
        controls = []
        for parent in ("sbend", "rbend"):
            controls += [show(parent, "number", name) for name in ("entry", "exit")]
            controls.append(show(parent, "knob", "inside"))
        if not all(controls):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Body step of length 0 set by the knob:")
        good = [show(p, "knob", name) for p in ("sbend", "rbend") for name in ("entry", "exit")]
        lost = [line.split("track: ")[-1] for line in run["stderr"].splitlines() if "lost in" in line]
        print(f"{len(lost)} warnings, first: {lost[0] if lost else 'none'}")
        _madng.verdict(not all(good))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">marker at `sat` = 0 and 1, Lua maps</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also thin kickers, coinciding sub-elements and C++ maps</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

