---
title: "OPT-10: twiss ignores the explicit rank of a beta0 block"
hide:
  - toc
---

# OPT-10 — `twiss` ignores the explicit `rank` of a `beta0` block

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_track.mad#L733-L736`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L733-L736)<br>[`madl_twiss.mad#L841-L844`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_twiss.mad#L841-L844)<br>[`madl_gphys.mad#L2555-L2559`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2555-L2559)<br>[`madl_gphys.mad#L2484-L2486`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gphys.mad#L2484-L2486)<br>[`mad_gen_beta0.rst#L53-L54`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_beta0.rst#L53-L54) |

A `beta0` block accepts `rank=6` to request optics with a longitudinal mode, but
`twiss` does not read it and deduces the rank from the map built from the block. A block with the
default longitudinal functions, β₃₃ = 1 m and α₃₃ = 0, is then treated as having no longitudinal
mode. For 1.1 GeV protons (total energy) on a 2 m drift, `beta33` stays 1 m at the exit instead of
29.53 m from the longitudinal matrix of the drift, the tune `q3` is 0 instead of −0.2205, and the
initial bunch length `sigt` is 2 mm, that of the beam, instead of 10 mm. With β₃₃ = 2 m the results
are correct.

Run `python OPT-10.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-10.py"

    [Download OPT-10.py](OPT-10.py)

    ```python
    """OPT-10: `twiss` ignores the explicit `rank` of a `beta0` block

    A `beta0` block accepts `rank=6` to request optics with a longitudinal mode, but `twiss` does not
    read it and deduces the rank from the map built from the block. A block with the default
    longitudinal functions, β₃₃ = 1 m and α₃₃ = 0, is then treated as having no longitudinal mode. For
    1.1 GeV protons (total energy) on a 2 m drift, `beta33` stays 1 m at the exit instead of 29.53 m
    from the longitudinal matrix of the drift, the tune `q3` is 0 instead of −0.2205, and the initial
    bunch length `sigt` is 2 mm, that of the beam, instead of 10 mm. With β₃₃ = 2 m the results are
    correct.

    The script runs `twiss` for 1.1 GeV protons (total energy) on a 2 m drift from `beta0{rank=6,
    beta33=...}`. The expected β₃₃, tune `q3` and bunch length follow from the 2×2 longitudinal matrix
    of the drift. The controls are β₃₃ = 2 m and β₃₃ = 1 + 1e-9 m, for which the longitudinal plane is
    transported, and the rank stored in the block.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng

    ET, LENGTH = 1e-4, 2.0  # longitudinal emittance of the beam [m], drift length [m]
    CASES = {"one": 1.0, "near": 1 + 1e-9, "two": 2.0}  # initial beta33 [m]

    SCRIPT = r"""
    local sequence, beam, beta0, twiss in MAD
    local printf in MAD.utility
    local bm = beam { particle='proton', energy=1.1, et=1e-4, sigt=2e-3, sige=3e-4 }
    printf("beta0 = %.17g\n", bm.beta)
    local seq = sequence { l=2, beam=bm }
    for key,b33 in pairs{ one=1, near=1+1e-9, two=2 } do
      local b0 = beta0 { rank=6, beta33=b33 }
      local tw = twiss { sequence=seq, X0=b0, beamsize=true, info=0 }
      printf("%s_rank = %.17g\n%s_beta33 = %.17g\n", key, b0.rank, key, tw.beta33[#tw])
      printf("%s_q3 = %.17g\n%s_sigt = %.17g\n", key, tw.q3, key, tw.sigt[1])
    end
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        # Drift: t += R56 pt with R56 = L/(β₀γ₀)². From a waist (α₃₃ = 0) of β₃₃ = b the exit has
        # β₃₃ = b + R56²/b and the phase advance atan(R56/b), counted negative below transition.
        r56 = LENGTH * (1 / o["beta0"] ** 2 - 1)

        def expect(key: str) -> list[tuple[str, float, float, str]]:
            b = CASES[key]
            q3 = -math.atan(r56 / b) / (2 * math.pi)
            label = f"beta33={b:.10g}"
            return [
                (f"{label}, exit beta33", o[f"{key}_beta33"], b + r56**2 / b, "b + R56²/b"),
                (f"{label}, q3", o[f"{key}_q3"], q3, "−atan(R56/b)/2π"),
                (f"{label}, initial sigt", o[f"{key}_sigt"], math.sqrt(ET * b), "√(et b)"),
            ]

        print(f"R56 = {r56:.6g} m")
        print("Control cases:")
        controls = [
            ("beta33=1, rank of the block", o["one_rank"], 6, "as given"),
            *expect("two"),
            *expect("near"),
        ]
        if _madng.report(controls, rtol=1e-8, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("beta33 = 1 m, the default value:")
        _madng.verdict(_madng.report(expect("one"), rtol=1e-8, atol=0))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">rank=6 at the default beta33=1</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">rank=6 at the default beta33=1, and rank=4 with beta33=2</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

