---
title: "OPT-21: twiss{chrom=true} ignores the entrance dispersion of a transfer line"
hide:
  - toc
---

# OPT-21 — `twiss{chrom=true}` ignores the entrance dispersion of a transfer line

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_twiss.mad#L520-L531`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L520-L531)<br>[`madl_track.mad#L719-L736`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L719-L736)<br>[`madl_twiss.mad#L1083-L1089`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L1083-L1089)<br>[`madl_gphys.mad#L2701-L2716`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2701-L2716)<br>[`mad_cmd_twiss.rst#L463`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L463)<br>[`mad_cmd_twiss.rst#L125`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L125) |

With `chrom=true`, `twiss` computes the chromatic functions by finite differences
between an orbit and a second one of slightly higher energy. On a transfer line started from a
`beta0` block, the second orbit should be displaced at the entrance by the dispersion times the
energy step, but it starts on the first orbit. For 10 GeV protons on a 30 m line of three FODO cells
with sextupoles and an entrance dispersion of 2 m, the dispersion `Dx` is 0 instead of 2 m at the
entrance, and the chromaticity `dq1` is −0.9991 instead of −1.054 from tracked particles. The
default `dq1`, the column `dx`, and lines without entrance dispersion are correct.

Run `python OPT-21.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-21.py"

    [Download OPT-21.py](OPT-21.py)

    ```python
    """OPT-21: `twiss{chrom=true}` ignores the entrance dispersion of a transfer line

    With `chrom=true`, `twiss` computes the chromatic functions by finite differences between an orbit
    and a second one of slightly higher energy. On a transfer line started from a `beta0` block, the
    second orbit should be displaced at the entrance by the dispersion times the energy step, but it
    starts on the first orbit. For 10 GeV protons on a 30 m line of three FODO cells with sextupoles and
    an entrance dispersion of 2 m, the dispersion `Dx` is 0 instead of 2 m at the entrance, and the
    chromaticity `dq1` is −0.9991 instead of −1.054 from tracked particles. The default `dq1`, the
    column `dx`, and lines without entrance dispersion are correct.

    The script runs `twiss` with and without `chrom=true` on a line of three FODO cells with thin
    quadrupoles and sextupoles, from a `beta0` block without dispersion and with a dispersion of 2 m.
    The expected values come from a particle model of the line, with exact drifts and thin kicks, around
    the orbits displaced by the dispersion at two energies. The controls are the functions computed from
    the maps in both cases, and `chrom=true` without dispersion.
    """

    from __future__ import annotations

    import cmath
    import math
    import sys

    import _madng
    import numpy as np

    CELLS, HALF = 3, 5.0  # FODO cells, half a cell [m]
    K1L, K2LF, K2LD = 0.3, 0.1, -0.2  # integrated strengths [m⁻¹, m⁻²]
    BETA, ALFA = (17.6, 2.5), (-2.65, 0.38)  # initial optics, close to those of the periodic cell
    DX, DPX = 2.0, 0.3  # initial dispersion
    H = 1e-4  # step in pt of the central differences

    SCRIPT = r"""
    local sequence, beam, beta0, twiss in MAD
    local multipole in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=10 }
    printf("beta0 = %.17g\n", bm.beta)
    local s = { l=30, refer='entry', beam=bm }
    for i=0,2 do
      s[#s+1] = multipole { at=10*i  , knl={0,  .3,  .1} }
      s[#s+1] = multipole { at=10*i+5, knl={0, -.3, -.2} }
    end
    local seq = sequence (s)
    for key,d in pairs{ zero=0, disp=1 } do
      local X0 = \ -> beta0 { beta11=17.6, alfa11=-2.65, beta22=2.5, alfa22=.38, dx=2*d, dpx=.3*d }
      local nf = twiss { sequence=seq, X0=X0(), trkopt={'wx_', 'wy_'}, info=0 }
      local fd = twiss { sequence=seq, X0=X0(), chrom=true, info=0 }
      local n = #fd
      for _,k in ipairs{'dq1', 'dq2'} do printf("%s_nf_%s = %.17g\n%s_fd_%s = %.17g\n", key, k, nf[k], key, k, fd[k]) end
      printf("%s_nf_D0 = %.17g\n%s_fd_D0 = %.17g\n", key, nf.dx[1], key, fd.Dx[1])
      printf("%s_nf_D1 = %.17g\n%s_fd_D1 = %.17g\n", key, nf.dx[n], key, fd.Dx[n])
      printf("%s_nf_wx = %.17g\n%s_fd_wx = %.17g\n", key, nf.wx_[n], key, fd.wx[n])
      printf("%s_nf_wy = %.17g\n%s_fd_wy = %.17g\n", key, nf.wy_[n], key, fd.wy[n])
    end
    """


    def track(z: list[complex], pt: float, beta0: float) -> list[complex]:
        """Exit (x, px, y, py) of a particle: thin quadrupole and sextupole kicks and exact drifts."""
        x, px, y, py = z
        for i in range(2 * CELLS):
            k1l, k2l = (K1L, K2LF) if i % 2 == 0 else (-K1L, K2LD)
            px -= k1l * x + k2l / 2 * (x * x - y * y)
            py += k1l * y + k2l * x * y
            pz = cmath.sqrt(1 + 2 * pt / beta0 + pt * pt - px * px - py * py)
            x, y = x + HALF * px / pz, y + HALF * py / pz
        return [x, px, y, py]


    def optics(d: float, pt: float, beta0: float) -> tuple[float, list[tuple[float, float, float]]]:
        """Exit x of the orbit d·(DX, DPX)·pt, and (phase [turns], beta, alfa) of both planes.

        The matrix about this orbit comes from complex steps of 1e-30, exact to rounding.
        """
        start = [complex(d * DX * pt), complex(d * DPX * pt), 0j, 0j]
        planes = []
        for i, (beta, alfa) in enumerate(zip(BETA, ALFA, strict=True)):
            m = np.empty((2, 2))
            for j in range(2):
                z = start.copy()
                z[2 * i + j] += 1e-30j
                out = track(z, pt, beta0)
                m[:, j] = [out[2 * i].imag / 1e-30, out[2 * i + 1].imag / 1e-30]
            a = m @ np.array([[beta, 0], [-alfa, 1]]) / math.sqrt(beta)  # normalizing matrix
            mu = math.atan2(a[0, 1], a[0, 0]) / (2 * math.pi)
            planes.append((mu, float(a[0] @ a[0]), -float(a[0] @ a[1])))
        return track(start, pt, beta0)[0].real, planes


    def chromatic(d: float, beta0: float) -> dict[str, float]:
        (x1, p1), (_, p0), (x2, p2) = (optics(d, s * H, beta0) for s in (-1, 0, 1))
        out = {"D0": d * DX, "D1": (x2 - x1) / (2 * H)}
        for i, plane in enumerate("xy"):
            dmu, dbeta, dalfa = ((p2[i][k] - p1[i][k]) / (2 * H) for k in range(3))
            b = dbeta / p0[i][1]
            out[f"dq{i + 1}"], out[f"w{plane}"] = dmu, math.hypot(b, dalfa - p0[i][2] * b)
        return out


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        names = {"D0": "Dx at the entrance [m]", "D1": "Dx at the exit [m]", "dq1": "dq1", "dq2": "dq2"}
        names |= {"wx": "wx at the exit", "wy": "wy at the exit"}

        def cases(key: str, how: str, label: str) -> list[tuple[str, float, float, str]]:
            want = chromatic({"zero": 0.0, "disp": 1.0}[key], o["beta0"])
            return [
                (f"{label}, {name}", o[f"{key}_{how}_{k}"], want[k], "tracked particles")
                for k, name in names.items()
            ]

        print("Control cases:")
        controls = cases("zero", "nf", "dx=0, maps") + cases("zero", "fd", "dx=0, chrom=true")
        controls += cases("disp", "nf", "dx=2 m, maps")
        # chrom=true uses a forward difference of 1e-6 in δ, hence an error of about 1e-5.
        if _madng.report(controls, rtol=1e-4, atol=1e-4):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Finite differences with an entrance dispersion:")
        _madng.verdict(_madng.report(cases("disp", "fd", "dx=2 m, chrom=true"), rtol=1e-4, atol=1e-4))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">Dx, ddpx and dq1 after a thin sextupole and a drift</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">Dx, dq1, dq2, wx and wy on a line of eight cells; beta0 block and normalizing damap</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

