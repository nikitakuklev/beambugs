---
title: "OPT-08: beta0:fromrow restart immediately after a thin skew quadrupole loses pure momentum coupling"
hide:
  - toc
---

# OPT-08 — `beta0:fromrow` restart immediately after a thin skew quadrupole loses pure momentum coupling

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_gphys.mad#L2458-L2459`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2458-L2459)<br>[`mad_gen_beta0.rst#L86`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_beta0.rst#L86)<br>[`mad_gen_beta0.rst#L33`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_beta0.rst#L33) |

`beta0{}:fromrow` builds initial conditions from a row of a `twiss` table, to restart
the optics there. Right after a thin skew quadrupole on a line that was uncoupled before, only the
momenta are coupled: the functions β₁₂ and β₂₁ (mode 2 in plane x, mode 1 in plane y) are zero, but
`gama12` and `gama21` are not. The restart treats such a row as uncoupled and drops the coupling
without a message. On a 6 m line with a thin skew quadrupole of integrated strength 0.15 m⁻¹, β₁₂
and β₂₁ at the end are 0 instead of 5.336 m and 1.479 m from transfer matrices. A restart 1 mm
downstream gives the correct values.

Run `python OPT-08.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-08.py"

    [Download OPT-08.py](OPT-08.py)

    ```python
    """OPT-08: `beta0:fromrow` restart immediately after a thin skew quadrupole loses pure momentum coupling

    `beta0{}:fromrow` builds initial conditions from a row of a `twiss` table, to restart the optics
    there. Right after a thin skew quadrupole on a line that was uncoupled before, only the momenta are
    coupled: the functions β₁₂ and β₂₁ (mode 2 in plane x, mode 1 in plane y) are zero, but `gama12` and
    `gama21` are not. The restart treats such a row as uncoupled and drops the coupling without a
    message. On a 6 m line with a thin skew quadrupole of integrated strength 0.15 m⁻¹, β₁₂ and β₂₁ at
    the end are 0 instead of 5.336 m and 1.479 m from transfer matrices. A restart 1 mm downstream gives
    the correct values.

    The script runs `twiss{coupling=true}` for 10 GeV protons on a 6 m line with a thin skew quadrupole,
    then restarts it from the row of a marker with `beta0{}:fromrow`, the marker being either at the
    skew quadrupole or 1 mm downstream. The expected β₁₂ and β₂₁ at the end come from transfer matrices.
    The controls are the unbroken run, the row used for the restart, and the restart 1 mm downstream.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    SCRIPT = r"""
    local sequence, beam, beta0, twiss in MAD
    local quadrupole, multipole, marker in MAD.element
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=10 }
    for key,ds in pairs{ at=0, after=1e-3 } do
      local seq = sequence { l=6, refer='entry', beam=bm,
        quadrupole 'q1' { at=0, l=.5, k1=.3 }, multipole 'sk' { at=1, ksl={0,.15} },
        marker 'm' { at=1+ds }, quadrupole 'q2' { at=3, l=.5, k1=-.3 } }
      -- only coupled rows are saved, which keeps ev1 and ev2 complex
      local tw = twiss { sequence=seq, coupling=true, info=0,
                         X0=beta0 { beta11=4, alfa11=-.3, beta22=6, alfa22=.4 },
                         savesel=\e,m,w,i -> i == -2 and (not e or e.name == 'm' or e.name == '$end') }
      local i = tw:index_of('m')
      for _,c in ipairs{'beta12', 'gama12', 'gama21'} do printf("%s_row_%s = %.17g\n", key, c, tw[c][i]) end
      local re = twiss { sequence=seq, range={'m','#e'}, coupling=true, info=0,
                         X0=beta0{}:fromrow(tw, 'm') }
      for _,c in ipairs{'beta11', 'beta12', 'beta21', 'beta22'} do
        printf("%s_full_%s = %.17g\n%s_restart_%s = %.17g\n", key, c, tw[c][#tw], key, c, re[c][#re])
      end
    end
    """


    def plane(k: float, length: float) -> np.ndarray:
        if k == 0:
            return np.array([[1, length], [0, 1]])
        w = math.sqrt(abs(k))
        c, s = (math.cos, math.sin) if k > 0 else (math.cosh, math.sinh)
        return np.array(
            [[c(w * length), s(w * length) / w], [-math.copysign(w, k) * s(w * length), c(w * length)]]
        )


    def quad(k: float, length: float) -> np.ndarray:
        m = np.zeros((4, 4))
        m[:2, :2], m[2:, 2:] = plane(k, length), plane(-k, length)
        return m


    def mode_functions(a: np.ndarray) -> dict[str, float]:
        """β_ij and γ_ij of mode j in plane i from the normalizing matrix: sums of squares of its rows."""
        row = {"beta11": (0, 0), "beta12": (0, 2), "beta21": (2, 0), "beta22": (2, 2)}
        row |= {"gama12": (1, 2), "gama21": (3, 0)}
        return {k: float(a[i, j] ** 2 + a[i, j + 1] ** 2) for k, (i, j) in row.items()}


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        a = np.zeros((4, 4))
        for i, beta, alfa in ((0, 4.0, -0.3), (2, 6.0, 0.4)):
            rb = math.sqrt(beta)
            a[i : i + 2, i : i + 2] = [[rb, 0], [-alfa / rb, 1 / rb]]
        skew = np.eye(4)
        skew[1, 2] = skew[3, 0] = 0.15  # px += k1sl y, py += k1sl x
        at_m = skew @ quad(0, 0.5) @ quad(0.3, 0.5) @ a
        row = mode_functions(at_m)
        end = mode_functions(quad(0, 2.5) @ quad(-0.3, 0.5) @ quad(0, 2) @ at_m)
        why = "transfer matrices"
        ends = ("beta11", "beta12", "beta21", "beta22")
        print("Control cases:")
        controls = [
            (f"row at the kick, {k}", o[f"at_row_{k}"], row[k], why)
            for k in ("beta12", "gama12", "gama21")
        ]
        controls += [(f"unbroken line, end {k}", o[f"at_full_{k}"], end[k], why) for k in ends]
        controls += [
            (f"restart 1 mm after, end {k}", o[f"after_restart_{k}"], end[k], why) for k in ends
        ]
        if _madng.report(controls, rtol=1e-10, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Restart at the skew quadrupole:")
        cases = [(f"restart, end {k}", o[f"at_restart_{k}"], end[k], why) for k in ("beta12", "beta21")]
        _madng.verdict(_madng.report(cases, rtol=1e-10, atol=1e-12))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

