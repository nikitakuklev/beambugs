---
title: "TRK-09: A thick RF sub-element leaves the Lua sub-element flow clock shadowed for later elements"
hide:
  - toc
---

# TRK-09 — A thick RF sub-element leaves the Lua sub-element flow clock shadowed for later elements

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_track.mad#L888-L914`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L888-L914)<br>[`madl_etrck.mad#L1086-L1089`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1086-L1089)<br>[`madl_etrck.mad#L1106-L1108`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1106-L1108)<br>[`madl_dynmap.mad#L2245-L2263`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2245-L2263)<br>[`mad_phy_dynmap.rst#L21-L23`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L21-L23)<br>[`mad_gen_elements.rst#L885`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L885) |

In particle tracking with default settings (and damaps with `cmap=false`), a thick RF
sub-element fixes the time reference of thick sub-elements in later elements until the command ends.
After a cavity nested in a drift or magnet, even at zero voltage, a thick sub-element of a later
cavity adds l/β₀ to the longitudinal coordinate `t`; after one nested in a cavity, a thick
sub-element of a later magnet subtracts it (l its length, β₀ the reference velocity over c). For 1
GeV/c protons, a 1.5 m, 3 MV cavity holding a 0.45 m drift then changes the energy deviation `pt` by
−1.644×10⁻⁴ instead of 6.498×10⁻⁵, the value from direct integration. The same elements in reverse
order are correct.

Run `python TRK-09.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-09.py"

    [Download TRK-09.py](TRK-09.py)

    ```python
    """TRK-09: A thick RF sub-element leaves the Lua sub-element flow clock shadowed for later elements

    In particle tracking with default settings (and damaps with `cmap=false`), a thick RF sub-element
    fixes the time reference of thick sub-elements in later elements until the command ends. After a
    cavity nested in a drift or magnet, even at zero voltage, a thick sub-element of a later cavity adds
    l/β₀ to the longitudinal coordinate `t`; after one nested in a cavity, a thick sub-element of a
    later magnet subtracts it (l its length, β₀ the reference velocity over c). For 1 GeV/c protons, a
    1.5 m, 3 MV cavity holding a 0.45 m drift then changes the energy deviation `pt` by −1.644×10⁻⁴
    instead of 6.498×10⁻⁵, the value from direct integration. The same elements in reverse order are
    correct.

    The script tracks the 1 GeV/c reference proton through a drift that holds a zero-voltage 0.2 m
    cavity, then a 1.5 m, 3 MV cavity that holds a 0.45 m drift, and compares `t` and `pt` with a DOP853
    integration. A second line has a cavity that holds a cavity, then a quadrupole that holds a drift,
    where the reference particle must keep t = 0. The control cases replace the RF sub-element by a
    drift, or reverse the order of the two elements.
    """

    import math
    import sys

    import _madng
    from scipy.integrate import solve_ivp

    CLIGHT = 299792458.0
    # Second cavity: length [m], sub-element from S1 to S2 [m], frequency [MHz], lag [turns], voltage [GV].
    L, S1, S2, FREQ, LAG, VOLT = 1.5, 0.45, 0.9, 120.0, 0.1, 3e-3

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local drift, rfcavity, quadrupole in MAD.element
    local printf in MAD.utility
    local function out (k, v) printf("%s = %.17g\n", k, MAD.typeid.is_number(v) and v or v:get0()) end
    local b = beam { particle='proton', pc=1 }
    out('beta', b.beta)
    -- sub-element of the first element: a drift, or a cavity of the same length at zero voltage
    local subs = { drift = drift 'sub' { sat=0.25, l=0.2 }, rf = rfcavity 'sub' { sat=0.25, l=0.2, freq=200 } }
    local lines = {
      -- drift with the sub-element, then a powered cavity with a drift sub-element
      cavity = \a -> { drift 'one' { l=1, a },
                       rfcavity 'two' { l=1.5, volt=3, freq=120, lag=0.1, nslice=16,
                                        drift 'gap' { sat=0.3, l=0.45 } } },
      -- cavity at zero voltage with the sub-element, then a quadrupole with a drift sub-element
      quad   = \a -> { rfcavity 'one' { l=1, freq=120, a },
                       quadrupole 'two' { l=0.5, k1=0.3, drift 'gap' { sat=0.2, l=0.3 } } },
    }
    for name,mk in pairs(lines) do
      for sub,a in pairs(subs) do
        local e = mk(a)
        for order,s in pairs{ after = sequence { refer='entry', e[1], e[2] },
                              before = sequence { refer='entry', e[2], e[1] } } do
          for flow,mo in pairs{ particle=false, damap=1 } do
            local _, m = track { sequence=s, beam=b, X0={}, mapdef=mo, cmap=false, save=false }
            local k = name..'_'..sub..'_'..order..'_'..flow
            out(k..'_t', m[1].t) out(k..'_pt', m[1].pt)
          end
        end
      end
    end
    """


    def cavity(beta0: float, pc: float) -> tuple[float, float]:
        """Exit (t, pt) of the reference particle: field V/L outside the shielded [S1, S2].

        dpt/ds = (qV/(P₀c L)) sin(2π lag − ωt + ω(s − L/2)/β₀), dt/ds = 1/β₀ − (1/β₀ + pt)/pz.
        """
        w, k = 2 * math.pi * FREQ * 1e6 / CLIGHT, VOLT / (pc * L)

        def rhs(s, y):
            pz = math.sqrt(1 + 2 * y[1] / beta0 + y[1] ** 2)
            phase = 2 * math.pi * LAG - w * y[0] + w * (s - L / 2) / beta0
            return [
                1 / beta0 - (1 / beta0 + y[1]) / pz,
                0.0 if S1 <= s < S2 else k * math.sin(phase),
            ]

        y = [0.0, 0.0]
        for a, b in ((0, S1), (S1, S2), (S2, L)):
            y = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-13, atol=1e-16).y[:, -1]
        return float(y[0]), float(y[1])


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        t, pt = cavity(o["beta"], 1.0)
        ode, ref = "DOP853", "reference particle on axis"

        def cases(sub, order, label):
            rows = []
            for flow in ("particle", "damap"):
                k = f"_{sub}_{order}_{flow}_"
                if order == "after":
                    rows.append((f"3 MV cavity {label}, {flow}, t", o[f"cavity{k}t"], t, ode))
                rows.append((f"3 MV cavity {label}, {flow}, pt", o[f"cavity{k}pt"], pt, ode))
                rows.append((f"quadrupole {label}, {flow}, t", o[f"quad{k}t"], 0, ref))
            return rows

        print("Control cases:")
        controls = _madng.report(
            cases("drift", "after", "after a drift sub-element")
            + cases("rf", "before", "before an RF sub-element"),
            rtol=0,
            atol=1e-9,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Elements after a thick RF sub-element at zero voltage:")
        defect = _madng.report(cases("rf", "after", "after an RF sub-element"), rtol=0, atol=1e-9)
        print(f"0.45/beta0 = {0.45 / o['beta']:.4g} m, 0.3/beta0 = {0.3 / o['beta']:.4g} m")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

