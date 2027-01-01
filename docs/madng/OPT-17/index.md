---
title: "OPT-17: cofind{mapdef=false} stops with an internal conversion error for beta0 and damap X0"
hide:
  - toc
---

# OPT-17 — `cofind{mapdef=false}` stops with an internal conversion error for `beta0` and damap `X0`

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_track.mad#L728-L736`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_track.mad#L728-L736)<br>[`madl_cofind.mad#L263-L275`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_cofind.mad#L263-L275)<br>[`mad_cmd_cofind.rst#L96-L97`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_cofind.rst#L96-L97)<br>[`mad_cmd_cofind.rst#L121-L122`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_cofind.rst#L121-L122) |

`cofind` accepts coordinates, a `beta0` block or a damap (differential-algebra map) as
the starting point `X0`. With `mapdef=false`, which computes the Jacobian by finite differences on
particles, a `beta0` block or a damap stops the command with the internal error `cannot convert
'struct tpsa_' to 'double'`. For 10 GeV protons in a 10 m FODO cell with a 10 µrad kick, the same
guess given as coordinates converges to 67.51 µm, the fixed point of the transfer matrices. With
`mapdef=true` all three starting points converge to it.

Run `python OPT-17.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-17.py"

    [Download OPT-17.py](OPT-17.py)

    ```python
    """OPT-17: `cofind{mapdef=false}` stops with an internal conversion error for `beta0` and damap `X0`

    `cofind` accepts coordinates, a `beta0` block or a damap (differential-algebra map) as the starting
    point `X0`. With `mapdef=false`, which computes the Jacobian by finite differences on particles, a
    `beta0` block or a damap stops the command with the internal error `cannot convert 'struct tpsa_' to
    'double'`. For 10 GeV protons in a 10 m FODO cell with a 10 µrad kick, the same guess given as
    coordinates converges to 67.51 µm, the fixed point of the transfer matrices. With `mapdef=true` all
    three starting points converge to it.

    The script searches the closed orbit of 10 GeV protons in a 10 m FODO cell with a 10 µrad kick,
    starting from the same guess given as coordinates, as a `beta0` block and as a damap, with
    `mapdef=true` and `mapdef=false`. The expected orbit is the fixed point (I − M)⁻¹d of the transfer
    matrices. The controls are the three guesses with `mapdef=true` and the coordinates with
    `mapdef=false`.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    KICK = 1e-5  # [rad]

    SCRIPT = r"""
    local sequence, beam, cofind, beta0, damap in MAD
    local quadrupole, hkicker in MAD.element
    local is_number in MAD.typeid
    local printf in MAD.utility
    local seq = sequence { l=10, refer='entry', beam=beam { particle='proton', energy=10 },
      quadrupole 'qf' { at=0, l=1, k1=.3 }, hkicker 'k' { at=3, kick=1e-5 },
      quadrupole 'qd' { at=5, l=1, k1=-.3 } }
    local guess = {
      coordinates = \ -> {x=1e-4},
      beta0       = \ -> beta0 { x=1e-4, beta11=15, beta22=5 },
      damap       = \ -> damap{}:set0{x=1e-4},
    }
    for name,X0 in pairs(guess) do
      for tag,mapdef in pairs{ map=true, fd=false } do
        local ok, res = pcall(function ()
          local _, m = cofind { sequence=seq, X0=X0(), mapdef=mapdef, info=0 }
          assert(m[1].status == 'stable')
          local x = m[1].x
          return is_number(x) and x or x:get0()
        end)
        printf("%s_%s_done = %d\n", name, tag, ok and 1 or 0)
        if ok then printf("%s_%s_x = %.17g\n", name, tag, res)
        else printf("error %s_%s: %s\n", name, tag, (tostring(res):gsub('\n.*', ''))) end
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


    def main() -> None:
        print(_madng.mad_version())
        out = _madng.run_mad(SCRIPT)["stdout"]
        o = _madng.parse_kv(out)
        after = plane(0, 4) @ plane(-0.3, 1) @ plane(0, 2)  # from the kicker to the end
        cell = after @ plane(0, 2) @ plane(0.3, 1)
        x = float(np.linalg.solve(np.eye(2) - cell, after @ np.array([0, KICK]))[0])
        print("Control cases:")
        controls = [
            (f"{name}, mapdef={mode}, x [m]", o.get(f"{name}_{tag}_x", math.nan), x, "(I − M)⁻¹d")
            for name, tag, mode in (
                ("coordinates", "map", "true"),
                ("beta0", "map", "true"),
                ("damap", "map", "true"),
                ("coordinates", "fd", "false"),
            )
        ]
        # The exact maps differ from the matrices by terms of second order in the orbit.
        if _madng.report(controls, rtol=1e-6, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("beta0 block and damap with mapdef=false:")
        defect = _madng.report(
            [
                (f"{name}, mapdef=false, completed", o[f"{name}_fd_done"], 1, "documented X0")
                for name in ("beta0", "damap")
            ],
            rtol=0,
            atol=0,
        )
        print("\n".join(sorted(line for line in out.splitlines() if line.startswith("error "))))
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

