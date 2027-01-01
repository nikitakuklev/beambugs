---
title: "TRK-30: The manual example of rkint.body uses a drift and never runs the custom Runge–Kutta scheme it installs"
hide:
  - toc
---

# TRK-30 — The manual example of `rkint.body` uses a `drift` and never runs the custom Runge–Kutta scheme it installs

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P5 |
| Failure | Documentation or example mismatch |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`mad_phy_integrators.rst#L205`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_integrators.rst#L205)<br>[`mad_phy_integrators.rst#L227-L233`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_integrators.rst#L227-L233)<br>[`madl_etrck.mad#L1358-L1374`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1358-L1374)<br>[`madh_rkint.mad#L49-L51`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/help/madh_rkint.mad#L49-L51) |

The reference manual shows how to integrate the body of an element with a user-supplied
derivative: its example builds a Runge–Kutta scheme with `rkint.body`, installs it in
`symint.DKD.rk4` and tracks a `drift` with it. A `drift` ignores `model` and `method`, so the scheme
never runs, and the printed agreement compares the built-in drift with itself. The derivative is
called 0 times instead of 4, and with a uniform force added to it the particle still leaves with
horizontal momentum `px` = 2×10⁻³ instead of 3×10⁻³. The same example with a zero-gradient
`quadrupole` as the body runs the scheme and gives the expected orbit.

Run `python TRK-30.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-30.py"

    [Download TRK-30.py](TRK-30.py)

    ```python
    """TRK-30: The manual example of `rkint.body` uses a `drift` and never runs the custom Runge–Kutta scheme it installs

    The reference manual shows how to integrate the body of an element with a user-supplied derivative:
    its example builds a Runge–Kutta scheme with `rkint.body`, installs it in `symint.DKD.rk4` and
    tracks a `drift` with it. A `drift` ignores `model` and `method`, so the scheme never runs, and the
    printed agreement compares the built-in drift with itself. The derivative is called 0 times instead of 4, and with a uniform force added to it the particle
    still leaves with horizontal momentum `px` = 2×10⁻³ instead of 3×10⁻³. The same example with a
    zero-gradient `quadrupole` as the body runs the scheme and gives the expected orbit.

    The script holds the example of the manual as printed, counts the calls of its derivative and adds a
    uniform transverse force to it, whose orbit is known in closed form. It runs the example with its
    `drift` and with a `quadrupole` without gradient as the body, which is the control case.
    """

    import math
    import sys

    import _madng

    FORCE = 1e-3  # change of px over the length of the element in the modified derivative

    # The example of rkint.body in the reference manual, chapter Integrators, as printed.
    MANUAL = r"""
    local rkint, symint, sequence, beam, track, vector in MAD
    local drift in MAD.element
    local printf in MAD.utility
    local sqrt in math
    local rhs = \s,z -> vector{z[2], -z[1]}              -- harmonic oscillator
    for _,p in ipairs{4, 6, 8} do
      local z = rkint.integrate(rhs, 0, math.pi/2, vector{1,0}, {order=p, nstep=10})
      printf("%d %.1e %.1e\n", p, z[1], z[2]+1)
    end                                    -- 4 7.9e-06 1.0e-06
                                           -- 6 -1.5e-08 -2.4e-09
                                           -- 8 2.0e-12 2.9e-13
    local function drift_rhs (e, u, z, b)                -- dz/du of a drift
      local px, py, pt, _b = z[2], z[4], z[6], 1/b.beta
      local pz = sqrt(1 + 2*_b*pt + pt^2 - px^2 - py^2)
      return e.l*vector{px/pz, 0, py/pz, 0, _b - (_b+pt)/pz, 0}
    end
    local previous = symint.DKD.rk4
    symint.DKD.rk4 = rkint.body(drift_rhs, {order=4})
    local seq = sequence { l=2, refer='entry', drift 'd' { at=0, l=2 } }
    local bm  = beam { particle='proton', energy=2 }
    local X0  = { x=1e-3, px=2e-3, y=-1e-3, py=1e-3, t=0, pt=1e-2 }
    local _, m1 = track { sequence=seq, beam=bm, X0=X0, model='DKD', method='rk4',
                          cmap=false, save=false }
    local _, m2 = track { sequence=seq, beam=bm, X0=X0, save=false }
    symint.DKD.rk4 = previous
    printf("%.12e %.12e\n", m1[1].x, m2[1].x)  -- 4.955277715742e-03 4.955277715742e-03
    """
    RHS_HEAD = "local function drift_rhs (e, u, z, b)                -- dz/du of a drift\n"
    RHS_RETURN = "return e.l*vector{px/pz, 0, py/pz, 0, _b - (_b+pt)/pz, 0}\n"
    BODY = "drift 'd' { at=0, l=2 }"


    def example(body: str, force: float) -> dict[str, float]:
        """Run the example with a counter in its derivative, with the given element as the body and a uniform
        transverse force: px grows by `force` over the length."""
        script = MANUAL
        for old, new in (
            (RHS_HEAD, RHS_HEAD + "  CALLS = CALLS + 1\n"),
            (RHS_RETURN, RHS_RETURN.replace("px/pz, 0,", f"px/pz, {force!r}/e.l,")),
            (BODY, BODY.replace("drift", f"MAD.element.{body}")),
        ):
            if script.count(old) != 1:
                sys.exit(f"The example does not contain {old!r} once.")
            script = script.replace(old, new)
        script = (
            f"CALLS = 0\n{script}"
            'printf("calls = %d\\nbeta = %.17g\\n", CALLS, bm.beta)\n'
            'printf("x = %.17g\\npx = %.17g\\n", m1[1].x, m1[1].px)\n'
        )
        return _madng.parse_kv(_madng.run_mad(script)["stdout"])


    def uniform_force(force: float, beta: float) -> tuple[float, float]:
        """x and px behind 2 m with dpx/ds = force/l from the start of the example, in closed form:
        x₁ = x₀ + (l/force)(√(w² − px₀²) − √(w² − px₁²)), w² = 1 + 2pt/β₀ + pt² − py²."""
        x, px, py, pt, length = 1e-3, 2e-3, 1e-3, 1e-2, 2.0
        w2 = 1 + 2 * pt / beta + pt * pt - py * py
        if force == 0:
            return x + length * px / math.sqrt(w2 - px * px), px
        end = px + force
        return x + length / force * (math.sqrt(w2 - px * px) - math.sqrt(w2 - end * end)), end


    def main() -> None:
        print(_madng.mad_version())

        def cases(body, force):
            o = example(body, force)
            x, px = uniform_force(force, o["beta"])
            what = "derivative of the manual" if force == 0 else "derivative with a uniform force"
            label = f"{body}, {what}"
            # One slice of the classical Runge-Kutta scheme of order 4 evaluates the derivative four times.
            return [
                (f"{label}, calls of the derivative", o["calls"], 4, "one step of order 4"),
                (f"{label}, px", o["px"], px, "closed form"),
                (f"{label}, x [m]", o["x"], x, "closed form"),
            ]

        print("Control cases, the example with a quadrupole without gradient as the body:")
        if _madng.report(cases("quadrupole", 0.0) + cases("quadrupole", FORCE), rtol=0, atol=1e-10):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("The example with its drift:")
        _madng.verdict(_madng.report(cases("drift", 0.0) + cases("drift", FORCE), rtol=0, atol=1e-10))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

