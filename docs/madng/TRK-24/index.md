---
title: "TRK-24: Thick wire with current=0 drops the dpx and dpy kicks"
hide:
  - toc
---

# TRK-24 — Thick `wire` with `current=0` drops the `dpx` and `dpy` kicks

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L3386-L3390`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3386-L3390)<br>[`madl_etrck.mad#L3410-L3413`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3410-L3413)<br>[`madl_dynmap.mad#L1779-L1780`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1779-L1780)<br>[`mad_gen_elements.rst#L667-L668`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L667-L668)<br>[`mad_gen_elements.rst#L632-L633`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L632-L633)<br>[`tests/utests/track.mad#L1259-L1300`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/tests/utests/track.mad#L1259-L1300) |

A thick `wire` with zero current is dispatched as a pure drift, so the user kicks
`dpx` and `dpy` subtracted from the wire kick are silently dropped. For 450 GeV protons on axis
through a 1 m wire with `kckorbit=true`, `current=0` and `dpx = 10⁻⁴` rad, the exit horizontal
momentum `px` is 0 instead of −10⁻⁴, and the −5×10⁻⁵ m displacement from the uniform force is
missing. Both the thin wire at zero current and the same thick wire at 1 nA return `px = −10⁻⁴` and
`x = −5×10⁻⁵` m, matching the closed-form orbit of a uniform kick.

Run `python TRK-24.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-24.py"

    [Download TRK-24.py](TRK-24.py)

    ```python
    """TRK-24: Thick `wire` with `current=0` drops the `dpx` and `dpy` kicks

    A thick `wire` with zero current is dispatched as a pure drift, so the user kicks `dpx` and `dpy`
    subtracted from the wire kick are silently dropped. For 450 GeV protons on axis through a 1 m wire
    with `kckorbit=true`, `current=0` and `dpx = 10⁻⁴` rad, the exit horizontal momentum `px` is 0
    instead of −10⁻⁴, and the −5×10⁻⁵ m displacement from the uniform force is missing. Both the thin
    wire at zero current and the same thick wire at 1 nA return `px = −10⁻⁴` and `x = −5×10⁻⁵` m,
    matching the closed-form orbit of a uniform kick.

    The script tracks a 450 GeV proton on axis through a wire with `kckorbit=true`, `dpx = 10⁻⁴` and
    `dpy = −10⁻⁴`. Without wire field the kicks act as a uniform force, whose exit position and momenta
    are known in closed form. The thin wire at zero current and the thick wire at 1 nA are the control
    cases.
    """

    import math
    import sys

    import _madng

    L, D = 1.0, 1e-4  # length [m] of the thick wire and compensation kick dpx = −dpy [rad]

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local wire in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=450 }
    for lname,l in pairs{ thin=0, thick=1 } do for cname,current in pairs{ off=0, nano=1e-9 } do
      -- a wire of 1 m at x = 10 mm; its field at 1 nA is 14 orders below the kicks dpx, dpy
      local e = wire 'w' { at=0, l=l, current=current, l_int=1, l_phy=1, xma=0.01, kckorbit=true,
                           dpx=1e-4, dpy=-1e-4 }
      local _, m = track { sequence=sequence { l=l, refer='entry', e }, beam=b, X0={}, save=false }
      local key = lname..'_'..cname
      printf("%s_px = %.17g\n%s_py = %.17g\n%s_x = %.17g\n", key, m[1].px, key, m[1].py, key, m[1].x)
    end end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        def cases(key, label, length):
            # The wire subtracts dpx, dpy from its kick: px = −dpx and py = −dpy at the exit for a start
            # on the axis. Along a thick wire the force is uniform, px(u) = −dpx u for fraction u of the
            # length, and x = ∫ px(u)/pz(u) l du with pz² = 1 − 2 D² u², giving −(dpx/2D²)(1 − √(1 − 2D²)) l.
            x = -(D / (2 * D * D)) * (1 - math.sqrt(1 - 2 * D * D)) * length if length else 0.0
            return [
                (f"{label}, px", o[f"{key}_px"], -D, "−dpx"),
                (f"{label}, py", o[f"{key}_py"], D, "−dpy"),
                (f"{label}, x [m]", o[f"{key}_x"], x, "uniform force"),
            ]

        print("Control cases:")
        controls = cases("thin_off", "thin wire, 0 A", 0) + cases("thick_nano", "thick wire, 1 nA", L)
        if _madng.report(controls, rtol=0, atol=1e-10):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Thick wire of 1 m without current:")
        _madng.verdict(_madng.report(cases("thick_off", "thick wire, 0 A", L), rtol=0, atol=1e-10))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">forward particle orbit kick `dpx`</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also knob derivatives, backward tracking and both damap flows</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

