---
title: "OPT-07: twiss{coupling=true} drops the imaginary part of ev1 and ev2 when the first saved row is uncoupled"
hide:
  - toc
---

# OPT-07 — `twiss{coupling=true}` drops the imaginary part of `ev1` and `ev2` when the first saved row is uncoupled

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_gphys.mad#L1052-L1064`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1052-L1064)<br>[`madl_mtable.mad#L766-L777`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_mtable.mad#L766-L777)<br>[`madl_twiss.mad#L879-L881`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L879-L881)<br>[`mad_cmd_twiss.rst#L483-L484`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L483-L484) |

With `coupling=true`, the columns `ev1` and `ev2` of `twiss` hold the complex phase
factors of modes 1 and 2 between the two transverse planes. When the first saved row is uncoupled,
as at the start of a transfer line, both columns become real and every later row loses its imaginary
part without a message. On a 9 m line for 10 GeV protons with one skew quadrupole, `ev1` is 0.9177
instead of 0.9177 + 0.3973i and `ev2` is 0.9743 instead of 0.9743 + 0.2255i, from an independently
propagated normalizing matrix. Their modulus is then below 1, while the manual gives it as 1. Tables
whose first saved row is coupled are correct.

Run `python OPT-07.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-07.py"

    [Download OPT-07.py](OPT-07.py)

    ```python
    """OPT-07: `twiss{coupling=true}` drops the imaginary part of `ev1` and `ev2` when the first saved row is uncoupled

    With `coupling=true`, the columns `ev1` and `ev2` of `twiss` hold the complex phase factors of modes
    1 and 2 between the two transverse planes. When the first saved row is uncoupled, as at the start of
    a transfer line, both columns become real and every later row loses its imaginary part without a
    message. On a 9 m line for 10 GeV protons with one skew quadrupole, `ev1` is 0.9177 instead of
    0.9177 + 0.3973i and `ev2` is 0.9743 instead of 0.9743 + 0.2255i, from an independently propagated
    normalizing matrix. Their modulus is then below 1, while the manual gives it as 1. Tables whose
    first saved row is coupled are correct.

    The script runs `twiss{coupling=true}` for 10 GeV protons on a 9 m line with a skew quadrupole, once
    saving every row and once saving only the rows after the skew quadrupole. The expected phases come
    from a normalizing matrix propagated with NumPy. The controls are the table without uncoupled rows,
    and the real parts and `f1001` in the full table.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    SCRIPT = r"""
    local sequence, beam, beta0, twiss in MAD
    local quadrupole, marker in MAD.element
    local real, imag in MAD.gmath
    local printf in MAD.utility
    local seq = sequence { l=9, refer='entry', beam=beam { particle='proton', energy=10 },
      quadrupole 'q1' { at=1, l=.5, k1=.3  }, quadrupole 'qs' { at=3, l=.5, k1s=.25 },
      quadrupole 'q2' { at=5, l=.5, k1=-.3 }, marker 'n' { at=6 } }
    local after = \e,m,w,i -> i == -2 and (not e or e.name == 'n' or e.name == '$end')
    for key,sel in pairs{ all=false, late=after } do
      local tw = twiss { sequence=seq, coupling=true, savesel=sel or nil, info=0,
                         X0=beta0 { beta11=4, alfa11=-.3, beta22=6, alfa22=.4 } }
      for _,c in ipairs{'ev1', 'ev2', 'f1001'} do
        local z = tw[c][tw:index_of('n')]
        printf("%s_%s_re = %.17g\n%s_%s_im = %.17g\n", key, c, real(z), key, c, imag(z))
      end
    end
    """


    def focus(k: float, length: float) -> np.ndarray:
        if k == 0:
            return np.array([[1, length], [0, 1]])
        w = math.sqrt(abs(k))
        c, s = (math.cos, math.sin) if k > 0 else (math.cosh, math.sinh)
        return np.array(
            [[c(w * length), s(w * length) / w], [-math.copysign(w, k) * s(w * length), c(w * length)]]
        )


    def quad(k1: float, k1s: float, length: float) -> np.ndarray:
        """4×4 matrix of px' = −k1 x + k1s y, py' = k1 y + k1s x, for a pure normal or a pure skew one."""
        m = np.zeros((4, 4))
        k = k1 or k1s
        m[:2, :2], m[2:, 2:] = focus(k, length), focus(-k, length)
        if k1s:  # normal quadrupole in the axes (x − y)/√2, (x + y)/√2
            r = np.kron(np.array([[1, -1], [1, 1]]) / math.sqrt(2), np.eye(2))
            m = r.T @ m @ r
        return m


    def expected() -> dict[str, complex]:
        """Phases of the modes at `n`: mode j is the complex vector A[:, 2j] + i A[:, 2j+1]."""
        a = np.zeros((4, 4))
        for i, beta, alfa in ((0, 4.0, -0.3), (2, 6.0, 0.4)):
            rb = math.sqrt(beta)
            a[i : i + 2, i : i + 2] = [[rb, 0], [-alfa / rb, 1 / rb]]
        # drift 1, q1, drift 1.5, qs, drift 1.5, q2, drift 0.5 up to n at 6 m
        for k1, k1s, length in (
            (0, 0, 1),
            (0.3, 0, 0.5),
            (0, 0, 1.5),
            (0, 0.25, 0.5),
            (0, 0, 1.5),
            (-0.3, 0, 0.5),
            (0, 0, 0.5),
        ):
            a = quad(k1, k1s, length) @ a
        mode = [a[:, 0] + 1j * a[:, 1], a[:, 2] + 1j * a[:, 3]]
        # phase of each mode between the planes x and y, with the sign convention of MAD-NG
        ev1 = mode[0][0] * mode[0][2].conjugate()
        ev2 = mode[1][0].conjugate() * mode[1][2]
        return {"ev1": complex(ev1 / abs(ev1)), "ev2": complex(ev2 / abs(ev2))}


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        why, unit = "NumPy normalizing matrix", "phase factor"
        print("Control cases:")
        controls, cases = [], []
        for k, z in expected().items():
            late = math.hypot(o[f"late_{k}_re"], o[f"late_{k}_im"])
            full = math.hypot(o[f"all_{k}_re"], o[f"all_{k}_im"])
            controls += [
                (f"coupled rows only, Re {k}", o[f"late_{k}_re"], z.real, why),
                (f"coupled rows only, Im {k}", o[f"late_{k}_im"], z.imag, why),
                (f"coupled rows only, |{k}|", late, 1, unit),
                (f"all rows, Re {k}", o[f"all_{k}_re"], z.real, why),
            ]
            cases += [
                (f"all rows, Im {k}", o[f"all_{k}_im"], z.imag, why),
                (f"all rows, |{k}|", full, 1, unit),
            ]
        controls.append(("all rows, Im f1001", o["all_f1001_im"], o["late_f1001_im"], "other table"))
        if _madng.report(controls, rtol=0, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Table starting with uncoupled rows:")
        _madng.verdict(_madng.report(cases, rtol=0, atol=1e-12))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">modulus of ev1 and ev2</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">real and imaginary parts of ev1 and ev2; restart with beta0:fromrow</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

