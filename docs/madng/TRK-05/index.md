---
title: "TRK-05: Scalar NaN element strengths are silently tracked as zero field"
hide:
  - toc
---

# TRK-05 — Scalar NaN element strengths are silently tracked as zero field

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_gmath.mad#L167-L170`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gmath.mad#L167-L170)<br>[`mad_tpsa.hpp#L587`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa.hpp#L587)<br>[`madl_etrck.mad#L608-L631`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L608-L631)<br>[`madl_etrck.mad#L633-L654`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L633-L654)<br>[`madl_etrck.mad#L1391-L1398`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1391-L1398)<br>[`madl_etrck.mad#L2734-L2791`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2734-L2791)<br>[`madl_dynmap.mad#L556-L597`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L556-L597)<br>[`mad_dynmap.cpp#L441-L481`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L441-L481)<br>[`madl_etrck.mad#L2481-L2642`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2481-L2642)<br>[`madl_etrck.mad#L2840-L2982`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2840-L2982)<br>[`madl_etrck.mad#L3114-L3168`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3114-L3168)<br>[`madl_etrck.mad#L3186-L3233`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3186-L3233)<br>[`madl_dynmap.mad#L1734-L1760`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1734-L1760)<br>[`madl_dynmap.mad#L2347-L2370`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L2347-L2370)<br>[`mad_dynmap.cpp#L1695-L1716`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_dynmap.cpp#L1695-L1716)<br>[`mad_mod_const.rst#L39`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_const.rst#L39)<br>[`mad_mod_const.rst#L122`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_const.rst#L122)<br>[`mad_gen_elements.rst#L459`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L459)<br>[`mad_mod_functions.rst#L306-L308`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_functions.rst#L306-L308)<br>[`mad_cmd_track.rst#L474`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L474) |

When a scalar element strength evaluates to NaN, `track` silently drops the field
instead of failing or propagating NaN, though NaN is never valid in MAD-NG. Dispatchers test
scalars with `abs(x) > v` (false for NaN), so multipole trimming drops trailing NaNs and gradient
checks select a marker or drift. `multipole{knl={0, 0/0}}` tracks as a marker and a 0.875 m
`quadrupole` with deferred `k1 = 0/0` tracks as a drift (`∂px/∂x = 0`, versus −0.3007 m⁻¹ at
0.36 m⁻²). On an `sbend` (`e1 = 0.009` rad, `k1 = 0/0`), Lua propagates NaN while the default C++
damap flow zeroes the gradient. NaN propagates when a higher order or skew partner keeps its slot
active.

Run `python TRK-05.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-05.py"

    [Download TRK-05.py](TRK-05.py)

    ```python
    """TRK-05: Scalar NaN element strengths are silently tracked as zero field

    When a scalar element strength evaluates to NaN, `track` silently drops the field instead of failing
    or propagating NaN, though NaN is never valid in MAD-NG. Dispatchers test scalars with `abs(x) > v`
    (false for NaN), so multipole trimming drops trailing NaNs and gradient checks select a marker or
    drift. `multipole{knl={0, 0/0}}` tracks as a marker and a 0.875 m `quadrupole` with deferred
    `k1 = 0/0` tracks as a drift (`∂px/∂x = 0`, versus −0.3007 m⁻¹ at 0.36 m⁻²). On an `sbend`
    (`e1 = 0.009` rad, `k1 = 0/0`), Lua propagates NaN while the default C++ damap flow zeroes the
    gradient. NaN propagates when a higher order or skew partner keeps its slot active.

    The script tracks 5 GeV protons as off-axis particles and order-2 damaps (`aper=false`). Finite
    controls verify a thin `multipole` kick (`knl = {0, 0.27}`), a deferred thick `quadrupole`
    (`k1 = 9/25 = 0.36` m⁻²), a combined quadrupole and `sbend` with finite sextupole
    (`knl = {0, 0, 1.7}`), and a zero-gradient `sbend` (`e1 = 0.009` rad) against exact analytic kicks
    and transfer matrices. It then tracks four scalar-NaN cases (`multipole`, deferred `quadrupole`,
    trailing sextupole `knl = {0, 0, 0/0}` on a `quadrupole`, and `sbend` with `e1 = 0.009` rad and
    `k1 = 0/0` in both Lua and C++ flows) and checks whether each errors or propagates NaN instead of
    silently tracking zero field.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    # Beam and lattice constants: 5 GeV proton, element length L [m], bend angle [rad], face e1 [rad].
    L = 0.875
    ANG = 0.018
    E1 = 0.009
    K1_G = 0.0625
    K1_CTRL = 9.0 / 25.0
    K1L_THIN = 0.27
    K2L = 1.7
    X0, PX0, Y0, PY0, T0, PT0 = 4e-3, 3e-4, -2e-3, 5e-4, 7e-4, 1e-4

    SCRIPT = r"""
    local E = MAD.element
    local track, beam, sequence, damap, _C in MAD
    local printf in MAD.utility

    local bm = beam { particle='proton', energy=5 }
    local X0_p = { x=4e-3, px=3e-4, y=-2e-3, py=5e-4, t=7e-4, pt=1e-4 }
    local L, ANG, E1, G = 0.875, 0.018, 0.009, 0.0625

    local function out (k, v) printf("%s = %.17g\n", k, v) end
    out("beta0", bm.beta)

    local function run_case (tag, elm, is_map, cmap)
      local flow = nil
      local function on_exit (el, m)
        if el.name == "probe" then flow = m.cmap end
      end
      local seq = sequence { refer="entry", l=elm.l, elm }
      local w0 = _C.mad_warn_count
      local X0 = is_map and damap { nv=6, mo=2 } or X0_p
      local ok, _, m = pcall(track, {
        sequence=seq, beam=bm, X0=X0, aper=false, cmap=cmap, save=false, atexit=on_exit,
      })
      out(tag .. "_ok", ok and 1 or 0)
      out(tag .. "_warn", _C.mad_warn_count - w0)
      out(tag .. "_cflow", flow == "t" and 1 or 0)
      if ok then
        if is_map then
          out(tag .. "_M11", m[1].x:get("1"))
          out(tag .. "_M12", m[1].x:get("01"))
          out(tag .. "_M21", m[1].px:get("1"))
          out(tag .. "_x2px", m[1].px:get("2"))
        else
          out(tag .. "_x", m[1].x)
          out(tag .. "_px", m[1].px)
        end
      end
    end

    -- Finite controls.
    run_case("ctrl_mp_p",    E.multipole  "probe" { at=0, knl={0, 0.27} },                           false, true)
    run_case("ctrl_mp_c",    E.multipole  "probe" { at=0, knl={0, 0.27} },                           true,  true)
    run_case("ctrl_q_c",     E.quadrupole "probe" { at=0, l=L, a=9, b=25, k1=\s->s.a/s.b },          true,  true)
    run_case("ctrl_qs17_c",  E.quadrupole "probe" { at=0, l=L, k1=G, knl={0, 0, 1.7} },              true,  true)
    run_case("ctrl_qs0_p",   E.quadrupole "probe" { at=0, l=L, k1=G, knl={0, 0, 0} },                false, true)
    run_case("ctrl_qs0_c",   E.quadrupole "probe" { at=0, l=L, k1=G, knl={0, 0, 0} },                true,  true)
    run_case("ctrl_sbs17_c", E.sbend      "probe" { at=0, l=L, angle=ANG, k1=G, knl={0, 0, 1.7} },   true,  true)
    run_case("ctrl_sbs0_c",  E.sbend      "probe" { at=0, l=L, angle=ANG, k1=G, knl={0, 0, 0} },     true,  true)
    run_case("ctrl_sbf0_c",  E.sbend      "probe" { at=0, l=L, angle=ANG, e1=E1, k1=0 },             true,  true)

    -- Defect cases: scalar NaN strengths (aper=false so NaN propagates cleanly if fixed).
    run_case("nan_mp_p",   E.multipole  "probe" { at=0, knl={0, 0/0} },                              false, true)
    run_case("nan_mp_c",   E.multipole  "probe" { at=0, knl={0, 0/0} },                              true,  true)
    run_case("nan_q_p",    E.quadrupole "probe" { at=0, l=L, a=0, b=0, k1=\s->s.a/s.b },             false, true)
    run_case("nan_q_c",    E.quadrupole "probe" { at=0, l=L, a=0, b=0, k1=\s->s.a/s.b },             true,  true)
    run_case("nan_qsex_p", E.quadrupole "probe" { at=0, l=L, k1=G, knl={0, 0, 0/0} },                false, true)
    run_case("nan_qsex_c", E.quadrupole "probe" { at=0, l=L, k1=G, knl={0, 0, 0/0} },                true,  true)
    run_case("nan_sbf_p",  E.sbend      "probe" { at=0, l=L, angle=ANG, e1=E1, k1=0/0 },             false, true)
    run_case("nan_sbf_l",  E.sbend      "probe" { at=0, l=L, angle=ANG, e1=E1, k1=0/0 },             true,  false)
    run_case("nan_sbf_c",  E.sbend      "probe" { at=0, l=L, angle=ANG, e1=E1, k1=0/0 },             true,  true)
    """


    def sextupole_x2px(k_foc: float, length: float, k2l: float) -> float:
        """First-order [x^2]px perturbation of a uniform sextupole k2l/L inside focusing strength K^2.

        For x(s) = x0 cos(K s), dpx/ds = -(k2l/(2L)) x(s)^2 propagated by M22(L-s) = cos(K(L-s)):
        [x^2]px = -(k2l/(2L)) * int_0^L cos(K(L-s)) cos^2(K s) ds.
        """
        u = k_foc * length
        integral = (
            math.cos(u) * (math.sin(u) - math.sin(u) ** 3 / 3.0)
            + math.sin(u) * (1.0 - math.cos(u) ** 3) / 3.0
        ) / k_foc
        return -(k2l / (2.0 * length)) * integral


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"], finite=False)

        # Verify every finite control ran cleanly and on the C++ flow where requested.
        ctrl_tags = (
            "ctrl_mp_p",
            "ctrl_mp_c",
            "ctrl_q_c",
            "ctrl_qs17_c",
            "ctrl_qs0_p",
            "ctrl_qs0_c",
            "ctrl_sbs17_c",
            "ctrl_sbs0_c",
            "ctrl_sbf0_c",
        )
        for tag in ctrl_tags:
            if o[f"{tag}_ok"] != 1.0:
                sys.exit(f"Control case {tag} failed unexpectedly.")
        for tag in ("ctrl_mp_c", "ctrl_q_c", "ctrl_qs17_c", "ctrl_sbs17_c", "ctrl_sbf0_c"):
            if o[f"{tag}_cflow"] != 1.0:
                sys.exit(f"Control case {tag} did not run on the C++ damap flow.")

        # Analytic references for the finite controls.
        # 1. Thin quadrupole kick: px = px0 - k1l * x0, M21 = -k1l.
        exp_mp_px = PX0 - K1L_THIN * X0
        # 2. Thick focusing quadrupole (k1 = 9/25): M11 = cos(u), M12 = sin(u)/k, M21 = -k sin(u).
        k_ctrl = math.sqrt(K1_CTRL)
        u_ctrl = k_ctrl * L
        exp_q_m11 = math.cos(u_ctrl)
        exp_q_m12 = math.sin(u_ctrl) / k_ctrl
        exp_q_m21 = -k_ctrl * math.sin(u_ctrl)
        # 3. Thick quadrupole (k1 = 0.0625) + uniform sextupole k2l = 1.7.
        k_g = math.sqrt(K1_G)
        exp_qs_m21 = -k_g * math.sin(k_g * L)
        exp_qs_x2px = sextupole_x2px(k_g, L, K2L)
        # 4. Sector bend (angle = 0.018, k1 = 0.0625) + uniform sextupole k2l = 1.7: K = sqrt(h^2 + k1).
        h = ANG / L
        k_sb = math.sqrt(h * h + K1_G)
        exp_sb_m21 = -k_sb * math.sin(k_sb * L)
        exp_sb_dx2px = sextupole_x2px(k_sb, L, K2L)
        # 5. Zero-gradient sbend with entry face e1 = angle/2: M21 = h (cos(ang) tan(e1) - sin(ang)) = -h tan(e1).
        exp_sbf0_m21 = h * (math.cos(ANG) * math.tan(E1) - math.sin(ANG))

        print("Control cases:")
        ctrl_bad = _madng.report(
            [
                (
                    "multipole knl={0,0.27}, particle px",
                    o["ctrl_mp_p_px"],
                    exp_mp_px,
                    "exact kick px₀ − 0.27 x₀",
                ),
                ("multipole knl={0,0.27}, cmap M21", o["ctrl_mp_c_M21"], -K1L_THIN, "exact kick −k1l"),
                ("quadrupole k1=9/25, cmap M11", o["ctrl_q_c_M11"], exp_q_m11, "exact cos(L√k1)"),
                ("quadrupole k1=9/25, cmap M12", o["ctrl_q_c_M12"], exp_q_m12, "exact sin(L√k1)/√k1"),
                ("quadrupole k1=9/25, cmap M21", o["ctrl_q_c_M21"], exp_q_m21, "exact −√k1 sin(L√k1)"),
                (
                    "quadrupole k1=0.0625 knl[3]=1.7, cmap M21",
                    o["ctrl_qs17_c_M21"],
                    exp_qs_m21,
                    "exact −√k1 sin(L√k1)",
                ),
                (
                    "quadrupole k1=0.0625 knl[3]=1.7, cmap [x²]px",
                    o["ctrl_qs17_c_x2px"],
                    exp_qs_x2px,
                    "exact integral −(k2l/2L)∫cos(k(L−s))cos²(ks)ds",
                ),
                (
                    "sbend k1=0.0625 knl[3]=1.7, cmap M21",
                    o["ctrl_sbs17_c_M21"],
                    exp_sb_m21,
                    "exact −K sin(KL)",
                ),
                (
                    "sbend k1=0.0625 knl[3]=1.7, cmap Δ[x²]px",
                    o["ctrl_sbs17_c_x2px"] - o["ctrl_sbs0_c_x2px"],
                    exp_sb_dx2px,
                    "exact integral −(k2l/2L)∫cos(K(L−s))cos²(Ks)ds",
                ),
                (
                    "sbend e1=0.009 k1=0, cmap M21",
                    o["ctrl_sbf0_c_M21"],
                    exp_sbf0_m21,
                    "exact −h tan(e1)",
                ),
            ],
            rtol=0,
            atol=1e-6,
        )
        if ctrl_bad:
            sys.exit("A control case disagrees with its analytic value; the comparison is invalid.")

        # Exact off-axis drift for the deferred quadrupole check.
        beta0 = o["beta0"]
        pz = math.sqrt(1.0 + 2.0 * PT0 / beta0 + PT0 * PT0 - PX0 * PX0 - PY0 * PY0)
        x_drift = X0 + L * PX0 / pz

        print("Scalar NaN strength cases (aper=false):")
        defect = False

        def check_nan(
            label: str,
            tag: str,
            fields: tuple[str, ...],
            zero_label: str,
            zero_ref: dict[str, float] | None = None,
        ) -> None:
            nonlocal defect
            if o[f"{tag}_ok"] == 0.0:
                print(
                    f"{label}: observed error raised, expected error or non-finite output "
                    "(NaN is never valid), agrees"
                )
                return
            vals = {f: o[f"{tag}_{f}"] for f in fields}
            all_finite = all(math.isfinite(v) for v in vals.values())
            warn_n = int(o[f"{tag}_warn"])
            obs_str = ", ".join(f"{f}={v:.4g}" for f, v in vals.items())
            if all_finite:
                defect = True
                diff_note = ""
                if zero_ref is not None:
                    diff = max(abs(vals[f] - zero_ref[f]) for f in fields)
                    diff_note = f"; max diff from {zero_label} {diff:.3e}"
                print(
                    f"{label}: observed finite ({obs_str}{diff_note}, warnings={warn_n}), "
                    "expected error or non-finite output (NaN is never valid), off"
                )
            else:
                print(
                    f"{label}: observed non-finite ({obs_str}, warnings={warn_n}), "
                    "expected error or non-finite output (NaN is never valid), agrees"
                )

        check_nan(
            "multipole knl={0,0/0}, particle",
            "nan_mp_p",
            ("x", "px"),
            "marker",
            {"x": X0, "px": PX0},
        )
        check_nan(
            "multipole knl={0,0/0}, cmap=true",
            "nan_mp_c",
            ("M11", "M12", "M21"),
            "marker",
            {"M11": 1.0, "M12": 0.0, "M21": 0.0},
        )
        check_nan(
            "quadrupole deferred k1=0/0, particle",
            "nan_q_p",
            ("x", "px"),
            "drift",
            {"x": x_drift, "px": PX0},
        )
        check_nan(
            "quadrupole deferred k1=0/0, cmap=true",
            "nan_q_c",
            ("M11", "M12", "M21"),
            "drift",
            {"M11": 1.0, "M12": L, "M21": 0.0},
        )
        check_nan(
            "quadrupole k1=0.0625 knl[3]=0/0, particle",
            "nan_qsex_p",
            ("x", "px"),
            "knl[3]=0",
            {"x": o["ctrl_qs0_p_x"], "px": o["ctrl_qs0_p_px"]},
        )
        check_nan(
            "quadrupole k1=0.0625 knl[3]=0/0, cmap=true",
            "nan_qsex_c",
            ("M21", "x2px"),
            "knl[3]=0",
            {"M21": o["ctrl_qs0_c_M21"], "x2px": o["ctrl_qs0_c_x2px"]},
        )
        check_nan(
            "sbend e1=0.009 k1=0/0, particle (Lua)",
            "nan_sbf_p",
            ("x", "px"),
            "k1=0 bend",
        )
        check_nan(
            "sbend e1=0.009 k1=0/0, cmap=false (Lua)",
            "nan_sbf_l",
            ("M21", "x2px"),
            "k1=0 bend",
        )
        check_nan(
            "sbend e1=0.009 k1=0/0, cmap=true (C++)",
            "nan_sbf_c",
            ("M11", "M12", "M21", "x2px"),
            "k1=0 bend",
            {
                "M11": o["ctrl_sbf0_c_M11"],
                "M12": o["ctrl_sbf0_c_M12"],
                "M21": o["ctrl_sbf0_c_M21"],
                "x2px": o["ctrl_sbf0_c_x2px"],
            },
        )

        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

