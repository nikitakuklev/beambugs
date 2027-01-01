---
title: "TRK-23: Automatic secnmul=-1 ignores the parameter order, corrupting mixed knob-orbit coefficients of gradient bends"
hide:
  - toc
---

# TRK-23 — Automatic `secnmul=-1` ignores the parameter order, corrupting mixed knob-orbit coefficients of gradient bends

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_curvmul.mad#L78-L95`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_curvmul.mad#L78-L95)<br>[`madl_etrck.mad#L2513-L2517`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2513-L2517)<br>[`madl_etrck.mad#L2801-L2806`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2801-L2806)<br>[`mad_cmd_track.rst#L128`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L128)<br>[`mad_val_knobs.rst#L67`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_val_knobs.rst#L67) |

With the default `secnmul=-1`, a bend with a gradient chooses the curved-field
expansion degree from the variable order of the damap alone, ignoring the order of its parameters.
When a damap parameter (a knob) shifts the orbit, coefficients that mix the knob with two powers of
a transverse coordinate miss a curved-field term in both the Lua and compiled maps. For a 1.2 m,
0.4 rad `sbend` with quadrupole gradient `k1 = 0.6` m⁻², a knob p on the dipole strength `k0` gives
a y²p coefficient in the horizontal momentum `px` of 0.01508 instead of 0.02933, the value from a
Lorentz-force integration and `secnmul=22`. Coefficients without the knob are correct.

Run `python TRK-23.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-23.py"

    [Download TRK-23.py](TRK-23.py)

    ```python
    """TRK-23: Automatic `secnmul=-1` ignores the parameter order, corrupting mixed knob-orbit coefficients of gradient bends

    With the default `secnmul=-1`, a bend with a gradient chooses the curved-field expansion degree
    from the variable order of the damap alone, ignoring the order of its parameters. When a damap
    parameter (a knob) shifts the orbit, coefficients that mix the knob with two powers of a transverse
    coordinate miss a curved-field term in both the Lua and compiled maps. For a 1.2 m, 0.4 rad `sbend`
    with quadrupole gradient `k1 = 0.6` m⁻², a knob p on the dipole strength `k0` gives a y²p
    coefficient in the horizontal momentum `px` of 0.01508 instead of 0.02933, the value from a
    Lorentz-force integration and `secnmul=22`. Coefficients without the knob are correct.

    The script tracks an order-2 damap with one parameter p added to `k0` of a gradient `sbend`, in the
    Lua and C++ maps, and reads the coefficient of y²p in `px`. The expected values are Richardson
    finite differences of a DOP853 integration of the Lorentz force in a field solving the Laplace
    equation in the curved frame. The full series (`secnmul=22`) and the pure orbital coefficient y²
    without the parameter are the control cases.
    """

    import sys

    import _madng
    import numpy as np
    from numpy.polynomial.polynomial import polyval2d
    from scipy.integrate import solve_ivp

    L, ANGLE, K1 = 1.2, 0.4, 0.6  # length [m], angle [rad] and gradient [1/m²] of the bend
    H = ANGLE / L
    ORDER = 14  # degree in x and y of the field of the reference

    SCRIPT = r"""
    local beam, sequence, track, damap in MAD
    local sbend in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    for sname,sn in pairs{ auto=-1, full=22 } do for flow,cmap in pairs{ lua=false, cpp=true } do
      local X = damap { nv=6, mo=2, np=1, po=1, pn={'p'} } -- p: the parameter on k0
      local e = sbend 'b' { at=0, l=1.2, angle=0.4, k0=0.4/1.2+X.p, k1=0.6,
                            method=8, nslice=16, secnmul=sn }
      local deg
      local _, m = track { sequence=sequence { l=1.2, refer='entry', e }, beam=b, X0=X, cmap=cmap, fringe=false,
                           atslice=\e,m -> do if e.name == 'b' then deg = m.snm end end, save=false }
      local key = sname..'_'..flow
      printf("%s_degree = %d\n%s_mixed = %.17g\n%s_pure = %.17g\n", key, deg,
             key, m[1].px:get'0020001', key, m[1].px:get'0020000')
    end end
    """


    def field(k0, k1):
        """Bx, By over the rigidity in the frame of curvature H, from the Laplace equation.

        B = grad V with (1/f) ∂x(f ∂x V) + ∂y² V = 0, f = 1 + Hx. The midplane data are By(x, 0) = k0 + k1 x
        and Bx(x, 0) = 0; V = Σ V_k(x) y^k follows from V_0 = 0, V_1 = k0 + k1 x and
        V_{k+2} = −(V_k'' + (H/f) V_k') / ((k+1)(k+2)), each V_k a power series in x.
        """
        n = ORDER + 2
        hof = np.array([H * (-H) ** i for i in range(n)])  # H/(1 + Hx)

        def d(p):
            return np.append(p[1:] * np.arange(1, n), 0.0)

        v = np.zeros((n, n))  # v[i, k]: coefficient of x^i y^k
        v[0, 1], v[1, 1] = k0, k1
        for k in range(n - 2):
            lap = d(d(v[:, k])) + np.convolve(hof, d(v[:, k]))[:n]
            v[:, k + 2] = -lap / ((k + 1) * (k + 2))
        v[np.add.outer(np.arange(n), np.arange(n)) > ORDER] = 0.0
        return np.apply_along_axis(d, 0, v), np.apply_along_axis(d, 1, v)


    def exit_px(y, p):
        """Exit px for a start at height y and knob perturbation p on k0: DOP853 of the Lorentz force."""
        bx, by = field(H + p, K1)

        def rhs(_s, z):
            x, px, y, py = z
            pz, f = np.sqrt(1 - px * px - py * py), 1 + H * x
            return [f * px / pz, H * pz - f * polyval2d(x, y, by), f * py / pz, f * polyval2d(x, y, bx)]

        return float(
            solve_ivp(rhs, (0, L), [0.0, 0.0, y, 0.0], method="DOP853", rtol=1e-13, atol=1e-16).y[1, -1]
        )


    def richardson(difference, h=0.02):
        """Limit h → 0 of a central difference with an error in h², from h, h/2 and h/4."""
        a, b, c = difference(h), difference(h / 2), difference(h / 4)
        return (16 * (4 * c - b) / 3 - (4 * b - a) / 3) / 15


    def coefficients():
        """Taylor coefficients [y² p] and [y²] of px from differences of the integration."""

        def square(h, p):
            return (exit_px(h, p) - 2 * exit_px(0.0, p) + exit_px(-h, p)) / (2 * h * h)

        mixed = richardson(lambda h: (square(h, h) - square(h, -h)) / (2 * h))
        pure = richardson(lambda h: square(h, 0.0))
        return mixed, pure


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        ref_mixed, ref_pure = coefficients()
        ode = "differences of the Lorentz force integration"

        def cases(sname, pure=False):
            out = []
            for flow, text in (("lua", "Lua"), ("cpp", "C++")):
                key = f"{sname}_{flow}"
                label = f"knob on k0, secnmul={-1 if sname == 'auto' else 22} (degree {o[f'{key}_degree']:.0f}), {text}"
                if pure:
                    out.append((f"{label}, px[y²]", o[f"{key}_pure"], ref_pure, ode))
                else:
                    out.append((f"{label}, px[y² p]", o[f"{key}_mixed"], ref_mixed, ode))
            return out

        print("Control cases:")
        controls = cases("full") + cases("auto", pure=True)
        if _madng.report(controls, rtol=0, atol=1e-7):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Automatic degree (default):")
        _madng.verdict(_madng.report(cases("auto"), rtol=0, atol=1e-7))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also knobs on `k0s` and on the initial `x`</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

