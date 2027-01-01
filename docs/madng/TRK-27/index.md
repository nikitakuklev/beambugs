---
title: "TRK-27: nocopy=true with a list of deltap adds O0 and the first momentum offset to every later object"
hide:
  - toc
---

# TRK-27 — `nocopy=true` with a list of `deltap` adds `O0` and the first momentum offset to every later object

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_track.mad#L709-L750`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L709-L750)<br>[`mad_cmd_track.rst#L98`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L98)<br>[`mad_cmd_track.rst#L108`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L108) |

When `track` receives a list of relative momentum deviations `deltap` and a particle
or damap with `nocopy=true` (tracked in place), the first momentum overwrites the object with its
shifted start coordinates. Every later momentum then copies that modified object, adding the
reference orbit `O0` a second time and keeping the first momentum offset alongside its own, with no
warning. For 7 GeV protons with `O0={x=2e-3}`, an object at `x=1e-3` m and
`deltap={0.01,-0.005,0}`, the on-momentum object starts at x = 5 mm with energy deviation `pt` =
9.911×10⁻³ instead of 3 mm and 0. Copied objects and separate single-momentum commands give the
expected coordinates.

Run `python TRK-27.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-27.py"

    [Download TRK-27.py](TRK-27.py)

    ```python
    """TRK-27: `nocopy=true` with a list of `deltap` adds `O0` and the first momentum offset to every later object

    When `track` receives a list of relative momentum deviations `deltap` and a particle or damap with
    `nocopy=true` (tracked in place), the first momentum overwrites the object with its shifted start
    coordinates. Every later momentum then copies that modified object, adding the reference orbit `O0`
    a second time and keeping the first momentum offset alongside its own, with no warning. For 7 GeV
    protons with `O0={x=2e-3}`, an object at `x=1e-3` m and `deltap={0.01,-0.005,0}`, the on-momentum
    object starts at x = 5 mm with energy deviation `pt` = 9.911×10⁻³ instead of 3 mm and 0. Copied
    objects and separate single-momentum commands give the expected coordinates.

    The script tracks a particle and a damap through a FODO cell at three momenta with an orbit `O0`,
    copied and in place, and records the objects at the first marker. The expected start is `X0` + `O0`
    with `pt` from the kinematics, and the expected end is that of a separate command for each momentum.
    The copied objects and the first momentum are the control cases.
    """

    import math
    import sys

    import _madng

    X, X_REF = 1e-3, 2e-3  # x of X0 and of O0 [m]
    DELTAP = (0.01, -0.005, 0.0)

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local marker, quadrupole in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=7 }
    printf("mass = %.17g\npc = %.17g\n", b.mass, b.pc)
    local function line () -- FODO cell of 10 m behind a marker
      return sequence { l=10, refer='entry', marker 'start' { at=0 }, quadrupole 'qf' { at=1, l=0.5, k1=0.3 },
                        quadrupole 'qd' { at=6, l=0.5, k1=-0.3 } }
    end
    local dps = { 0.01, -0.005, 0 }
    for kind,mk in pairs{ particle=\ -> {x=0, px=0, y=0, py=0, t=0, pt=0}, damap=\ -> damap {nv=6, mo=2} } do
      local val = \v -> type(v) == 'number' and v or v:get0()
      local function X0 (nocopy) local z = mk() ; z.x = z.x+1e-3 ; z.nocopy = nocopy ; return z end
      for how,nocopy in pairs{ copy=false, nocopy=true } do
        local key = kind..'_'..how
        local function start (e, m, lw, islc) -- objects as they leave the first marker
          if e.name ~= 'start' or islc ~= -2 then return end
          for i=1,m.npar do
            printf("%s_start%d_x = %.17g\n%s_start%d_pt = %.17g\n", key, i, val(m[i].x), key, i, val(m[i].pt))
          end
        end
        local _, m = track { sequence=line(), beam=b, X0=X0(nocopy), O0={x=2e-3}, deltap=dps,
                             atexit=start, save=false }
        for i=1,3 do printf("%s_end%d_x = %.17g\n", key, i, val(m[i].x)) end
      end
      for i,dp in ipairs(dps) do -- one command per momentum, in place
        local _, m = track { sequence=line(), beam=b, X0=X0(true), O0={x=2e-3}, deltap=dp, save=false }
        printf("%s_single%d_x = %.17g\n", kind, i, val(m[1].x))
      end
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        mp = o["mass"] / o["pc"]

        def cases(kind, how, i):
            # Start: x = 1 mm + 2 mm and pt = √((1+δ)² + (m/P₀c)²) − √(1 + (m/P₀c)²).
            # Exit: a separate command with this momentum alone.
            dp, key = DELTAP[i - 1], f"{kind}_{how}"
            label = f"{kind}, {'nocopy=true' if how == 'nocopy' else 'copied'}, deltap[{i}] = {dp:g}"
            pt = math.hypot(1 + dp, mp) - math.hypot(1, mp)
            return [
                (f"{label}, x at start [m]", o[f"{key}_start{i}_x"], X + X_REF, "X0 + O0"),
                (f"{label}, pt at start", o[f"{key}_start{i}_pt"], pt, "kinematics"),
                (
                    f"{label}, x at end [m]",
                    o[f"{key}_end{i}_x"],
                    o[f"{kind}_single{i}_x"],
                    "own command",
                ),
            ]

        print("Control cases:")
        controls = []
        for kind in ("particle", "damap"):
            for i in (1, 2, 3):
                controls += cases(kind, "copy", i)
            controls += cases(kind, "nocopy", 1)
        if _madng.report(controls, rtol=0, atol=1e-14):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Second and third momentum with nocopy=true:")
        defect = [c for kind in ("particle", "damap") for i in (2, 3) for c in cases(kind, "nocopy", i)]
        _madng.verdict(_madng.report(defect, rtol=0, atol=1e-14))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

