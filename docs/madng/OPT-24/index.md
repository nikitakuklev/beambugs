---
title: "OPT-24: twiss{X0=nf} uses the one-turn map (nf.m0) instead of the normalizing map (nf.a)"
hide:
  - toc
---

# OPT-24 — `twiss{X0=nf}` uses the one-turn map (`nf.m0`) instead of the normalizing map (`nf.a`)

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_track.mad#L737-L740`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L737-L740)<br>[`madl_gphys.mad#L1986-L1987`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1986-L1987)<br>[`madl_gphys.mad#L2333-L2334`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2333-L2334)<br>[`madl_twiss.mad#L1083-L1089`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L1083-L1089)<br>[`madl_twiss.mad#L828-L842`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L828-L842)<br>[`madl_gphys.mad#L1922-L1925`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L1922-L1925)<br>[`mad_cmd_twiss.rst#L108`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_twiss.rst#L108)<br>[`mad_cmd_track.rst#L472`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L472)<br>[`mad_mod_gphys.rst#L71-L75`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_gphys.rst#L71-L75) |

`twiss` accepts a normal form as initial conditions `X0` and should start from its
normalizing map, which holds the optical functions. With a normal form computed by `normal` from the
one-turn map, it starts from the one-turn map itself, and the optics are wrong without a warning.
For 10 GeV protons in a 10 m FODO cell, the horizontal β function at the start is 241.8 m instead of
15.38 m, and the tune is 0.1280 instead of 0.2459 from transfer matrices. The normalizing map
`nf.a:real()` given as `X0` with `status='Aset'` is correct, as are normal forms saved by
`twiss{saveanf=true}`.

Run `python OPT-24.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-24.py"

    [Download OPT-24.py](OPT-24.py)

    ```python
    """OPT-24: `twiss{X0=nf}` uses the one-turn map (`nf.m0`) instead of the normalizing map (`nf.a`)

    `twiss` accepts a normal form as initial conditions `X0` and should start from its normalizing map,
    which holds the optical functions. With a normal form computed by `normal` from the one-turn map, it
    starts from the one-turn map itself, and the optics are wrong without a warning. For 10 GeV protons
    in a 10 m FODO cell, the horizontal β function at the start is 241.8 m instead of 15.38 m, and the
    tune is 0.1280 instead of 0.2459 from transfer matrices. The normalizing map `nf.a:real()` given as
    `X0` with `status='Aset'` is correct, as are normal forms saved by `twiss{saveanf=true}`.

    The script computes the normal form of the one-turn map of a 10 m FODO cell and gives it to `twiss`
    as `X0`. The expected optics are the periodic ones of the transfer matrices, at both ends of the
    cell. The controls are the default `twiss`, its normalizing map `nf.a:real()` as `X0`, and a normal
    form saved at 3 m by `saveanf=true`, from which the rest of the cell must end on the periodic
    optics.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    SCRIPT = r"""
    local sequence, beam, damap, track, twiss in MAD
    local quadrupole, marker in MAD.element
    local normal in MAD.gphys
    local printf in MAD.utility
    local seq = sequence { l=10, refer='entry', beam=beam { particle='proton', energy=10 },
      quadrupole 'qf' { at=0, l=1, k1=.3 }, marker 'm' { at=3 }, quadrupole 'qd' { at=5, l=1, k1=-.3 } }
    local _, m = track { sequence=seq, X0=damap{mo=2}, save=false }
    local nf = normal(m[1])
    local a = nf.a:real() ; a.status = 'Aset'
    for key,X0 in pairs{ periodic=0, a=a, nf=nf } do
      local tw = twiss { sequence=seq, X0=X0, info=0 }
      for _,k in ipairs{'beta11', 'alfa11', 'beta22', 'alfa22'} do
        printf("%s_%s_start = %.17g\n%s_%s_end = %.17g\n", key, k, tw[k][1], key, k, tw[k][#tw])
      end
      printf("%s_q1 = %.17g\n%s_q2 = %.17g\n", key, tw.q1, key, tw.q2)
    end
    -- normal form of a row, saved by twiss: its field m0 holds the normalizing map of the row
    local all = twiss { sequence=seq, saveanf=true, info=0 }
    local row = twiss { sequence=seq, range={'m', '#e'}, X0=all.m.__nf, info=0 }
    printf("row_beta11_end = %.17g\nrow_beta22_end = %.17g\n", row.beta11[#row], row.beta22[#row])
    """


    def periodic(sign: int) -> tuple[float, float, float]:
        """beta, alfa and tune of one plane of the cell (sign +1 horizontal, −1 vertical)."""

        def quad(k: float) -> np.ndarray:
            w = math.sqrt(abs(k))
            c, s = (math.cos, math.sin) if k > 0 else (math.cosh, math.sinh)
            return np.array([[c(w), s(w) / w], [-math.copysign(w, k) * s(w), c(w)]])

        drift = np.array([[1, 4], [0, 1]])
        m = drift @ quad(-0.3 * sign) @ drift @ quad(0.3 * sign)
        c = (m[0, 0] + m[1, 1]) / 2
        s = math.copysign(math.sqrt(1 - c * c), m[0, 1])
        return m[0, 1] / s, (m[0, 0] - m[1, 1]) / (2 * s), math.atan2(s, c) / (2 * math.pi) % 1


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        def cases(key: str, name: str) -> list[tuple[str, float, float, str]]:
            out = []
            for i, sign in ((1, 1), (2, -1)):
                beta, alfa, tune = periodic(sign)
                why = "periodic optics of the matrices"
                out += [
                    (f"{name}, beta{i}{i} at the start [m]", o[f"{key}_beta{i}{i}_start"], beta, why),
                    (f"{name}, beta{i}{i} at the end [m]", o[f"{key}_beta{i}{i}_end"], beta, why),
                    (f"{name}, alfa{i}{i} at the start", o[f"{key}_alfa{i}{i}_start"], alfa, why),
                    (f"{name}, q{i}", o[f"{key}_q{i}"], tune, why),
                ]
            return out

        print("Control cases:")
        controls = cases("periodic", "default X0") + cases("a", "X0=nf.a:real()")
        controls += [
            (
                f"X0 saved at 3 m by saveanf=true, beta{i}{i} at the end [m]",
                o[f"row_beta{i}{i}_end"],
                b,
                w,
            )
            for i, b, w in (
                (1, periodic(1)[0], "periodic optics"),
                (2, periodic(-1)[0], "periodic optics"),
            )
        ]
        if _madng.report(controls, rtol=1e-10, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Normal form as initial conditions:")
        _madng.verdict(_madng.report(cases("nf", "X0=nf"), rtol=1e-10, atol=1e-12))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">horizontal plane of a cell with a bend, order 2</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">both planes of a thin-lens cell, orders 1 and 2</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

