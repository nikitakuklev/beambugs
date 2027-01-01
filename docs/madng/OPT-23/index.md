---
title: "OPT-23: cofind reports full Jacobian rank on an exactly closed singular orbit"
hide:
  - toc
---

# OPT-23 — `cofind` reports full Jacobian rank on an exactly closed singular orbit

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Optics and matching |
| Priority | P5 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`madl_cofind.mad#L205-L212`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_cofind.mad#L205-L212)<br>[`madl_cofind.mad#L184-L196`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_cofind.mad#L184-L196)<br>[`mad_cmd_cofind.rst#L285`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_cofind.rst#L285)<br>[`mad_cmd_cofind.rst#L245`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_cofind.rst#L245) |

`cofind` returns with each closed orbit the attribute `rank`, documented as the rank of
the Jacobian R − I, with R the one-turn matrix and I the identity. When the starting point closes
exactly, the rank is not computed and the full value 4 is returned. For 10 GeV protons in a 4 m
drift, where R − I has rank 2, `cofind` started on the closed orbit gives 4, while from an angle of
0.1 mrad it gives 2. The orbit and its status `stable` are correct.

Run `python OPT-23.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: OPT-23.py"

    [Download OPT-23.py](OPT-23.py)

    ```python
    """OPT-23: `cofind` reports full Jacobian rank on an exactly closed singular orbit

    `cofind` returns with each closed orbit the attribute `rank`, documented as the rank of the Jacobian
    R − I, with R the one-turn matrix and I the identity. When the starting point closes exactly, the
    rank is not computed and the full value 4 is returned. For 10 GeV protons in a 4 m drift, where R −
    I has rank 2, `cofind` started on the closed orbit gives 4, while from an angle of 0.1 mrad it gives
    2. The orbit and its status `stable` are correct.

    The script runs `cofind`, with damaps (`mapdef=true`) and with finite differences (`mapdef=false`),
    on a drift, on a FODO cell and on a cell with an integer tune, all of 4 m. The expected rank is that
    of R − I from transfer matrices. The controls are the FODO cell, whose R − I is regular, and the
    drift from a starting point that does not close.
    """

    from __future__ import annotations

    import sys

    import _madng
    import numpy as np

    # Integrated strengths [m⁻¹] of the thin quadrupoles at 0 and 2 m of each 4 m lattice.
    LATTICES = {"drift": (0.0, 0.0), "fodo": (0.5, -0.5), "integer": (3.0, 1.5)}

    SCRIPT = r"""
    local sequence, beam, cofind in MAD
    local multipole in MAD.element
    local printf in MAD.utility
    for name,k in pairs{ drift={0, 0}, fodo={.5, -.5}, integer={3, 1.5} } do
      local seq = sequence { l=4, refer='entry', beam=beam { particle='proton', energy=10 },
        multipole { at=0, knl={0,k[1]} }, multipole { at=2, knl={0,k[2]} } }
      for tag,mapdef in pairs{ map=true, fd=false } do
        for guess,px in pairs{ axis=0, off=name ~= 'integer' and 1e-4 or nil } do
          local _, m = cofind { sequence=seq, X0={px=px}, mapdef=mapdef, info=0 }
          printf("%s_%s_%s_rank = %d\n", name, tag, guess, m[1].rank)
          printf("status %s_%s_%s: %s\n", name, tag, guess, m[1].status)
        end
      end
    end
    """


    def rank(k1l: float, k2l: float) -> int:
        """Rank of R − I, with R the 4×4 transfer matrix of kick, 2 m drift, kick, 2 m drift."""
        r = np.zeros((4, 4))
        drift = np.array([[1, 2], [0, 1]])
        for i, sign in ((0, -1), (2, 1)):
            kicks = [np.array([[1, 0], [sign * k, 1]]) for k in (k1l, k2l)]
            r[i : i + 2, i : i + 2] = drift @ kicks[1] @ drift @ kicks[0]
        return int(np.linalg.matrix_rank(r - np.eye(4), tol=1e-9))


    def main() -> None:
        print(_madng.mad_version())
        out = _madng.run_mad(SCRIPT)["stdout"]
        o = _madng.parse_kv(out)
        guesses = {"axis": "from the closed orbit", "off": "from px = 0.1 mrad"}

        def cases(name: str, guess: str) -> list[tuple[str, float, float, str]]:
            return [
                (
                    f"{name}, mapdef={mode}, {guesses[guess]}, rank",
                    o[f"{name}_{tag}_{guess}_rank"],
                    rank(*LATTICES[name]),
                    "rank of R − I",
                )
                for tag, mode in (("map", "true"), ("fd", "false"))
            ]

        print("Control cases:")
        controls = cases("fodo", "axis") + cases("fodo", "off") + cases("drift", "off")
        if _madng.report(controls, rtol=0, atol=0):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Singular Jacobian and an orbit that closes exactly:")
        defect = _madng.report(cases("drift", "axis") + cases("integer", "axis"), rtol=0, atol=0)
        print("\n".join(sorted(x for x in out.splitlines() if x.startswith("status ") and "axis" in x)))
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found<br><small class="bb-scope">drift</small> | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">drift, and a cell with an integer tune</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

