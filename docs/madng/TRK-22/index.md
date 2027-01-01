---
title: "TRK-22: Automatic secnmul=-1 underestimates the orbit in misaligned bends and bends with k0s"
hide:
  - toc
---

# TRK-22 — Automatic `secnmul=-1` underestimates the orbit in misaligned bends and bends with `k0s`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_curvmul.mad#L78-L95`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_curvmul.mad#L78-L95)<br>[`madl_curvmul.mad#L111-L126`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_curvmul.mad#L111-L126)<br>[`madl_etrck.mad#L2513-L2517`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2513-L2517)<br>[`madl_etrck.mad#L2801-L2806`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2801-L2806)<br>[`madl_etrck.mad#L996-L1002`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L996-L1002)<br>[`mad_cmd_track.rst#L128`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L128)<br>[`mad_phy_dynmap.rst#L226`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L226) |

The default `secnmul=-1` chooses the curved-multipole expansion degree in a bend from
the entry orbit, but ignores both the orbit shift from a misalignment and the deflection from a
skew dipole field `k0s`. Too few terms are kept, silently corrupting the tracked orbit for
particles and both damap flows. For 3 GeV protons in a 1 m, 0.5 rad `sbend` with quadrupole
gradient `k1 = 1` m⁻², a vertical shift of 20 mm gives exit horizontal momentum `px` = −3.845×10⁻⁵
instead of +8.043×10⁻⁵ (sign flipped), and `k0s = 0.01` m⁻¹ gives `px` = −1.369×10⁻⁶ instead of
−9.829×10⁻¹². Both `secnmul=22` and a Lorentz-force integration give the exact orbit.

Run `python TRK-22.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-22.py"

    [Download TRK-22.py](TRK-22.py)

    ```python
    """TRK-22: Automatic `secnmul=-1` underestimates the orbit in misaligned bends and bends with `k0s`

    The default `secnmul=-1` chooses the curved-multipole expansion degree in a bend from the entry
    orbit, but ignores both the orbit shift from a misalignment and the deflection from a skew dipole
    field `k0s`. Too few terms are kept, silently corrupting the tracked orbit for particles and both
    damap flows. For 3 GeV protons in a 1 m, 0.5 rad `sbend` with quadrupole gradient `k1 = 1` m⁻², a
    vertical shift of 20 mm gives exit horizontal momentum `px` = −3.845×10⁻⁵ instead of +8.043×10⁻⁵
    (sign flipped), and `k0s = 0.01` m⁻¹ gives `px` = −1.369×10⁻⁶ instead of −9.829×10⁻¹². Both
    `secnmul=22` and a Lorentz-force integration give the exact orbit.

    The script tracks the reference particle and order-1 Lua and C++ damaps through a 1 m, 0.5 rad
    `sbend` with `k1 = 1` m⁻², shifted vertically by 0.5 mm and 20 mm or given `k0s = 0.01` m⁻¹. The
    expected exit `px` comes from a DOP853 integration of the Lorentz force in a field solving the
    Laplace equation in the curved frame. The same magnets with `secnmul=22` and the aligned bend with
    the equivalent shifted launch orbit are the control cases.
    """

    import sys

    import _madng
    import numpy as np
    from numpy.polynomial.polynomial import polyval2d
    from scipy.integrate import solve_ivp

    ORDER = 14  # degree in x and y of the reference field
    # length [m], angle [rad], k1 [1/m²], k0s [1/m] of the bends
    GRADIENT, SKEW = (1.0, 0.5, 1.0, 0.0), (1.0, 0.5, 1.0, 1e-2)

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local sbend in MAD.element
    local printf in MAD.utility
    local b = beam { particle='proton', energy=3 }
    local function run (key, e, y0)
      local s = sequence { l=1, refer='entry', e }
      local deg
      local slice = \e,m -> do if e.name == 'b' then deg = m.snm end end
      local _, p = track { sequence=s, beam=b, X0={y=y0}, fringe=false, atslice=slice, save=false }
      printf("%s_particle_deg = %d\n%s_particle = %.17g\n", key, deg, key, p[1].px)
      for flow,cmap in pairs{ lua=false, cpp=true } do
        local _, m = track { sequence=s, beam=b, X0={y=y0}, fringe=false, mapdef=1, cmap=cmap,
                             atslice=slice, save=false }
        printf("%s_%s_deg = %d\n%s_%s = %.17g\n", key, flow, deg, key, flow, m[1].px:get0())
      end
    end
    -- secnmul=-1 is the default; 22 is the largest degree, the full series
    for sname,sn in pairs{ auto=-1, full=22 } do
      local a = { at=0, l=1, angle=0.5, k1=1, method=8, nslice=16, secnmul=sn }
      local mk = function (t) for k,v in pairs(a) do t[k] = v end return sbend 'b' (t) end
      run('dy05_'..sname   , mk { misalign={dy=5e-4} }, 0)
      run('dy20_'..sname   , mk { misalign={dy=2e-2} }, 0)
      run('shift20_'..sname, mk {}, -2e-2) -- same local orbit in the magnet, without misalignment
      run('skew_'..sname   , mk { k0s=1e-2 }, 0)
    end
    """


    def field(h, k0, k1, k0s):
        """Bx, By over the rigidity in the frame of curvature h, from the Laplace equation.

        B = grad V with (1/f) ∂x(f ∂x V) + ∂y² V = 0, f = 1 + hx. The midplane data are By(x, 0) = k0 + k1 x and
        Bx(x, 0) = k0s; V = Σ V_k(x) y^k follows from V_0 = k0s x, V_1 = k0 + k1 x and
        V_{k+2} = −(V_k'' + (h/f) V_k') / ((k+1)(k+2)), each V_k a power series in x.
        """
        n = ORDER + 2
        hof = np.array([h * (-h) ** i for i in range(n)])  # h/(1 + hx)

        def d(p):
            return np.append(p[1:] * np.arange(1, n), 0.0)

        v = np.zeros((n, n))  # v[i, k]: coefficient of x^i y^k
        v[1, 0], v[0, 1], v[1, 1] = k0s, k0, k1
        for k in range(n - 2):
            lap = d(d(v[:, k])) + np.convolve(hof, d(v[:, k]))[:n]
            v[:, k + 2] = -lap / ((k + 1) * (k + 2))
        v[np.add.outer(np.arange(n), np.arange(n)) > ORDER] = 0.0
        bx = np.apply_along_axis(d, 0, v)
        by = np.apply_along_axis(d, 1, v)
        return (lambda x, y: polyval2d(x, y, bx)), (lambda x, y: polyval2d(x, y, by))


    def exit_px(magnet, z0):
        """Exit px of the bend on momentum: DOP853 of the Lorentz force."""
        length, angle, k1, k0s = magnet
        h = angle / length
        bx, by = field(h, h, k1, k0s)

        def rhs(_s, z):
            x, px, y, py = z
            pz, f = np.sqrt(1 - px * px - py * py), 1 + h * x
            return [f * px / pz, h * pz - f * by(x, y), f * py / pz, f * bx(x, y)]

        return float(solve_ivp(rhs, (0, length), z0, method="DOP853", rtol=1e-13, atol=1e-16).y[1, -1])


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # A vertical shift commutes with the horizontal bend: the misaligned magnet sees the orbit y = −dy.
        ref = {
            "dy05": exit_px(GRADIENT, np.array([0.0, 0.0, -5e-4, 0.0])),
            "dy20": exit_px(GRADIENT, np.array([0.0, 0.0, -2e-2, 0.0])),
            "skew": exit_px(SKEW, np.zeros(4)),
        }
        ref["shift20"] = ref["dy20"]
        ode = "Lorentz force, DOP853"

        def cases(name, sname, label):
            key = f"{name}_{sname}"
            sn = -1 if sname == "auto" else 22
            return [
                (
                    f"{label}, secnmul={sn} (degree {o[f'{key}_{flow}_deg']:.0f}), {text} px",
                    o[f"{key}_{flow}"],
                    ref[name],
                    ode,
                )
                for flow, text in (
                    ("particle", "particle"),
                    ("lua", "Lua damap"),
                    ("cpp", "C++ damap"),
                )
            ]

        l05, l20, lsk = "k1=1, dy=0.5 mm", "k1=1, dy=20 mm", "k1=1, k0s=0.01 m⁻¹"
        print("Control cases:")
        controls = _madng.report(
            cases("dy05", "full", l05)
            + cases("dy20", "full", l20)
            + cases("skew", "full", lsk)
            + cases("shift20", "auto", "k1=1, aligned, orbit at y=-20 mm"),
            rtol=0,
            atol=1e-11,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Automatic degree (default):")
        defect = _madng.report(
            cases("dy05", "auto", l05) + cases("dy20", "auto", l20) + cases("skew", "auto", lsk),
            rtol=0,
            atol=1e-11,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also linear coupling and symplecticity</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

