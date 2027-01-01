---
title: "MAP-15: mat:torotv returns a null or wrong axis for a half-turn (π) rotation"
hide:
  - toc
---

# MAP-15 — `mat:torotv` returns a null or wrong axis for a half-turn (`π`) rotation

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">known-limitation</span> [?](../../methodology.md#tags) |
| Source | [`mad_mat.c#L2244-L2268`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_mat.c#L2244-L2268)<br>[`madl_matrot.mad#L214-L220`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrot.mad#L214-L220)<br>[`mad_mod_linalg.rst#L1001-L1003`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_linalg.rst#L1001-L1003) |

`mat:torotv` returns a null or wrong axis for a rotation by π, with the right angle,
because it takes the axis from the antisymmetric part of the matrix, which is proportional to the
sine of the angle and leaves only zeros or rounding noise at π. For the half turn (x, y, z) → (−y,
−x, −z), whose axis is ±(1, −1, 0)/√2, it returns (0, 0, 0). For the matrix that `mat:rotv` builds
for the axis (2, −3, 6)/7 and the angle π, it returns (0, −0.4472, 0.8944). The symmetric part of
the matrix still defines the axis up to its sign: `mat:torotq` recovers it from the same matrices.
`torotv` is correct at the angle 3.1.

Run `python MAP-15.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-15.py"

    [Download MAP-15.py](MAP-15.py)

    ```python
    """MAP-15: `mat:torotv` returns a null or wrong axis for a half-turn (`π`) rotation

    `mat:torotv` returns a null or wrong axis for a rotation by π, with the right angle, because it
    takes the axis from the antisymmetric part of the matrix, which is proportional to the sine of the
    angle and leaves only zeros or rounding noise at π. For the half turn (x, y, z) → (−y, −x, −z),
    whose axis is ±(1, −1, 0)/√2, it returns (0, 0, 0). For the matrix that `mat:rotv` builds for the
    axis (2, −3, 6)/7 and the angle π, it returns (0, −0.4472, 0.8944). The symmetric part of the matrix
    still defines the axis up to its sign: `mat:torotq` recovers it from the same matrices. `torotv` is
    correct at the angle 3.1.

    The script extracts the angle and the axis from the exact half turn, from half turns built by `rotv`
    about (2, −3, 6) and (1, 2, 2), and from a cyclic permutation and a rotation by 3.1, which are the
    control cases. An axis is compared with the prescribed unit vector u by the smaller distance to u and
    −u, since both describe the same half turn. The axis that `torotq` gives for the same matrices is a
    further control.
    """

    import math
    import sys

    import _madng

    SCRIPT = r"""
    local matrix in MAD
    local printf in MAD.utility
    local function out (k, R)
      local v, q = {}, R:torotq()
      printf("%s_angle = %.17g\n", k, (R:torotv(v)))
      for i=1,3 do printf("%s_v%d = %.17g\n%s_q%d = %.17g\n", k, i, v[i], k, i, q[i+1]) end
    end
    out('cyclic', matrix{{0,0,1},{1,0,0},{0,1,0}})
    out('below' , matrix(3):rotv({2,-3,6}, 3.1))
    out('exact' , matrix{{0,-1,0},{-1,0,0},{0,0,-1}})
    out('rot236', matrix(3):rotv({2,-3,6}, math.pi))
    out('rot122', matrix(3):rotv({1,2,2}, math.pi))
    """

    # Prescribed angle and axis. The cyclic permutation x -> y -> z -> x turns by 2π/3 about (1,1,1); the
    # exact half turn (x,y,z) -> (-y,-x,-z) leaves (1,-1,0) fixed and reverses the plane normal to it.
    CASES = {
        "cyclic": ("cyclic permutation", 2 * math.pi / 3, (1, 1, 1)),
        "below": ("rotv by 3.1 about (2,−3,6)", 3.1, (2, -3, 6)),
        "exact": ("(x,y,z) → (−y,−x,−z)", math.pi, (1, -1, 0)),
        "rot236": ("rotv by π about (2,−3,6)", math.pi, (2, -3, 6)),
        "rot122": ("rotv by π about (1,2,2)", math.pi, (1, 2, 2)),
    }


    def axis_error(v: list[float], axis: tuple[int, int, int]) -> float:
        u = [a / math.hypot(*axis) for a in axis]
        return min(math.dist(v, u), math.dist(v, [-a for a in u]))


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        controls, cases = [], []
        for key, (label, theta, axis) in CASES.items():
            v = [o[f"{key}_v{i}"] for i in (1, 2, 3)]
            q = [o[f"{key}_q{i}"] for i in (1, 2, 3)]
            # Vector part of the quaternion: sin(θ/2) u.
            qn = [c / math.sin(theta / 2) for c in q]
            controls.append((f"{label}, angle", o[f"{key}_angle"], theta, "prescribed angle"))
            controls.append((f"{label}, torotq axis error", axis_error(qn, axis), 0, "axis ±u"))
            half_turn = theta == math.pi
            row = (f"{label}, torotv axis error", axis_error(v, axis), 0, "axis ±u")
            (cases if half_turn else controls).append(row)
            if half_turn:
                print(f"{label}: torotv axis ({v[0]:.4g}, {v[1]:.4g}, {v[2]:.4g})")
        print("Control cases:")
        if _madng.report(controls, rtol=0, atol=1e-12):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Half turns:")
        defect = _madng.report(cases, rtol=0, atol=1e-13)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

