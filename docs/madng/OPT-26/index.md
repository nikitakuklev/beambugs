---
title: "OPT-26: twiss{coupling=true} computes Edwards–Teng betx and bety with the initial β₀ after changenrj"
hide:
  - toc
---

# OPT-26 — `twiss{coupling=true}` computes Edwards–Teng `betx` and `bety` with the initial β₀ after `changenrj`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_twiss.mad#L803-L805`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L803-L805)<br>[`madl_twiss.mad#L842`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L842)<br>[`madl_twiss.mad#L339-L344`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L339-L344)<br>[`madl_gphys.mad#L907-L908`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L907-L908)<br>[`madl_gphys.mad#L928-L929`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L928-L929)<br>[`madl_dynmap.mad#L411-L425`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L411-L425)<br>[`madl_twiss.mad#L433`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L433)<br>[`mad_cmd_twiss.rst#L479-L480`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L479-L480) |

With `coupling=true`, `twiss` computes the Edwards–Teng functions `betx` and `bety`,
equal to `beta11` and `beta22` times 1 + δ without coupling, with δ the relative momentum deviation
of the orbit. After a `changenrj` patch, which changes the reference energy, δ is computed from the
energy deviation `pt` relative to the new reference, but with the initial reference speed β₀ (in
units of c). For protons of 1.5 GeV total energy on a line whose reference rises by 0.3 GeV, `betx`
2 m after the patch is 6.014 m instead of 6.250 m from transfer matrices. The functions `betx_` and
`bety_` of `trkopt` are correct.

Run `python OPT-26.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-26.py"

    [Download OPT-26.py](OPT-26.py)

    ```python
    """OPT-26: `twiss{coupling=true}` computes Edwards–Teng `betx` and `bety` with the initial β₀ after `changenrj`

    With `coupling=true`, `twiss` computes the Edwards–Teng functions `betx` and `bety`, equal to
    `beta11` and `beta22` times 1 + δ without coupling, with δ the relative momentum deviation of the
    orbit. After a `changenrj` patch, which changes the reference energy, δ is computed from the energy
    deviation `pt` relative to the new reference, but with the initial reference speed β₀ (in units of
    c). For protons of 1.5 GeV total energy on a line whose reference rises by 0.3 GeV, `betx` 2 m after
    the patch is 6.014 m instead of 6.250 m from transfer matrices. The functions `betx_` and `bety_` of
    `trkopt` are correct.

    The script runs `twiss{coupling=true}` for protons of 1.5 GeV total energy on a 6 m line with a thin
    quadrupole and a `changenrj` patch at 4 m, for changes of 0 and ±0.3 GeV. The patch moves no
    particle, so the expected β functions, defined on the slopes of the trajectories, are those of the
    transfer matrices in all three cases. The controls are the rows before the patch, the line without
    change, and the functions `betx_` and `bety_` of `trkopt`.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    K1L, BETA, ALFA = 0.2, (8.0, 6.0), (-1.0, 0.5)  # quadrupole [m⁻¹], initial optics
    CHANGES = {"none": 0.0, "up": 0.3, "down": -0.3}  # change of the reference energy at 4 m [GeV]

    SCRIPT = r"""
    local sequence, beam, beta0, twiss in MAD
    local multipole, changenrj, marker in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=1.5 }
    printf("mass = %.17g\n", bm.mass)
    for key,dnrj in pairs{ none=0, up=.3, down=-.3 } do
      local seq = sequence { l=6, refer='entry', beam=bm, multipole 'q' { at=1, knl={0,.2} },
        marker 'a' { at=3 }, changenrj 'c' { at=4, dnrj=dnrj }, marker 'b' { at=6 } }
      local tw = twiss { sequence=seq, X0=beta0 { beta11=8, alfa11=-1, beta22=6, alfa22=.5 },
                         coupling=true, trkopt={'betx_', 'bety_'}, info=0 }
      for _,m in ipairs{'a', 'b'} do
        for _,k in ipairs{'pt', 'pc', 'beta11', 'beta22', 'betx', 'bety', 'betx_', 'bety_'} do
          printf("%s_%s_%s = %.17g\n", key, m, k, tw[m][k])
        end
      end
    end
    """


    def beta(plane: int, s: float) -> float:
        """Beta function [m] at s, past the thin quadrupole at 1 m, in the slopes x′ and y′.

        The transfer matrices of the slopes describe the trajectories, which do not depend on the
        momentum used as reference.
        """
        kick = np.array([[1, 0], [-K1L if plane == 0 else K1L, 1]])
        m = np.array([[1, s - 1], [0, 1]]) @ kick @ np.array([[1, 1], [0, 1]])
        b, a = BETA[plane], ALFA[plane]
        return float(m[0, 0] ** 2 * b - 2 * m[0, 0] * m[0, 1] * a + m[0, 1] ** 2 * (1 + a * a) / b)


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        planes = (("betx", 0), ("bety", 1))
        why = "transfer matrices"
        controls = []
        for key, de in CHANGES.items():
            name = f"change {de:+.1f} GeV"
            energy = 1.5 + de
            pc = math.sqrt(energy**2 - o["mass"] ** 2)
            controls.append((f"{name}, pt at 6 m", o[f"{key}_b_pt"], 0 - de / pc, "(E − E₁)/P₁c"))
            for k, i in planes:
                controls.append((f"{name}, {k} at 3 m [m]", o[f"{key}_a_{k}"], beta(i, 3), why))
                controls.append(
                    (f"{name}, trkopt {k}_ at 6 m [m]", o[f"{key}_b_{k}_"], beta(i, 6), why)
                )
        controls += [
            (f"no change, {k} at 6 m [m]", o[f"none_b_{k}"], beta(i, 6), why) for k, i in planes
        ]
        print("Control cases:")
        if _madng.report(controls, rtol=1e-10, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("After the change of the reference energy:")
        cases = [
            (f"change {CHANGES[key]:+.1f} GeV, {k} at 6 m [m]", o[f"{key}_b_{k}"], beta(i, 6), why)
            for key in ("up", "down")
            for k, i in planes
        ]
        defect = _madng.report(cases, rtol=1e-10, atol=0)
        # The wrong value is beta11·√(1 + 2pt/β₀ + pt²) with β₀ before the change.
        beta0 = math.sqrt(1 - (o["mass"] / 1.5) ** 2)
        for key in ("up", "down"):
            pt = o[f"{key}_b_pt"]
            wrong = o[f"{key}_b_beta11"] * math.sqrt(1 + 2 * pt / beta0 + pt * pt)
            print(f"change {CHANGES[key]:+.1f} GeV: beta11 (1 + δ) with the initial β₀ = {wrong:.4g} m")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">uncoupled ring</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">line with both modes coupled by a frame rotation, change up and down</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

