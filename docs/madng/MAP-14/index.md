---
title: "MAP-14: mat:angle returns NaN for parallel and antiparallel finite real vectors"
hide:
  - toc
---

# MAP-14 — `mat:angle` returns NaN for parallel and antiparallel finite real vectors

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_matrix.mad#L1895-L1902`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L1895-L1902)<br>[`mad_mod_linalg.rst#L786-L788`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_linalg.rst#L786-L788) |

`mat:angle` returns NaN for some parallel or antiparallel finite real vectors, where
the angle is 0 or π. It passes the inner product divided by the product of the norms to `acos`
without limiting it to [−1, 1], and rounding can push this ratio just outside. For (−2, 3) and (−8,
12) the ratio is 1 + 2.220×10⁻¹⁶ and the result is NaN instead of 0; for (−2, 3) and (8, −12) it is
NaN instead of π. The angle of a vector with itself is NaN for 190 of the 900 vectors (i, j, k) with
integer components 1 ≤ i ≤ 9 and 0 ≤ j, k ≤ 9.

Run `python MAP-14.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-14.py"

    [Download MAP-14.py](MAP-14.py)

    ```python
    """MAP-14: `mat:angle` returns NaN for parallel and antiparallel finite real vectors

    `mat:angle` returns NaN for some parallel or antiparallel finite real vectors, where the angle is 0
    or π. It passes the inner product divided by the product of the norms to `acos` without limiting it
    to [−1, 1], and rounding can push this ratio just outside. For (−2, 3) and (−8, 12) the ratio is 1 +
    2.220×10⁻¹⁶ and the result is NaN instead of 0; for (−2, 3) and (8, −12) it is NaN instead of π. The
    angle of a vector with itself is NaN for 190 of the 900 vectors (i, j, k) with integer components 1
    ≤ i ≤ 9 and 0 ≤ j, k ≤ 9.

    The script computes the angle between (−2, 3) and a perpendicular, a parallel and an antiparallel
    vector, and between (1, 1, 1) and its opposite. The expected values follow from the exact integer
    inner and cross products through atan2. It then counts the NaN angles of the 900 integer vectors with
    themselves and with their opposites. The perpendicular vector and aligned coordinate vectors, whose
    ratio is exact, are the control cases.
    """

    import math
    import sys

    import _madng

    SCRIPT = r"""
    local vector in MAD
    local printf in MAD.utility
    local function out (k, u, v)
      printf("%s = %.17g\n%s_ratio = %.17g\n", k, u:angle(v), k, u:inner(v)/(u:norm()*v:norm()))
    end
    local a = vector{-2,3}
    out('perp' , a, vector{3,2})
    out('par'  , a, vector{-8,12})
    out('anti' , a, vector{8,-12})
    out('ones' , vector{1,1,1}, vector{-1,-1,-1})
    out('unit' , vector{0,0,1}, vector{0,0,1})
    out('unita', vector{1,0,0}, vector{-1,0,0})
    local n, same, opposite = 0, 0, 0
    for i=1,9 do for j=0,9 do for k=0,9 do
      local u = vector{i,j,k}
      local s, o = u:angle(u), u:angle(-u)
      n = n+1
      if s ~= s then same = same+1 end
      if o ~= o then opposite = opposite+1 end
    end end end
    printf("total = %d\nsame = %d\nopposite = %d\n", n, same, opposite)
    """


    def angle(u: tuple[int, ...], v: tuple[int, ...]) -> float:
        """atan2(|u x v|, u.v); integer components make both arguments exact before the square root."""
        dot = sum(a * b for a, b in zip(u, v, strict=True))
        # Lagrange identity: |u x v|^2 = |u|^2 |v|^2 - (u.v)^2, in integers.
        cross2 = sum(a * a for a in u) * sum(b * b for b in v) - dot * dot
        return math.atan2(math.sqrt(cross2), dot)


    def main() -> None:
        print(_madng.mad_version())
        # The claim is the NaN itself, so nonfinite values are read.
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"], finite=False)
        exact = "atan2(|u×v|, u·v)"
        print("Control cases:")
        controls = _madng.report(
            [
                ("(−2,3) and (3,2)", o["perp"], angle((-2, 3), (3, 2)), exact),
                ("(0,0,1) and itself", o["unit"], angle((0, 0, 1), (0, 0, 1)), exact),
                ("(1,0,0) and (−1,0,0)", o["unita"], angle((1, 0, 0), (-1, 0, 0)), exact),
            ],
            rtol=1e-15,
            atol=0,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Parallel and antiparallel vectors:")
        defect = _madng.report(
            [
                ("(−2,3) and (−8,12)", o["par"], angle((-2, 3), (-8, 12)), exact),
                ("(−2,3) and (8,−12)", o["anti"], angle((-2, 3), (8, -12)), exact),
                ("(1,1,1) and (−1,−1,−1)", o["ones"], angle((1, 1, 1), (-1, -1, -1)), exact),
                ("NaN angles of u with u", o["same"], 0, f"{o['total']:.0f} integer vectors"),
                ("NaN angles of u with −u", o["opposite"], 0, f"{o['total']:.0f} integer vectors"),
            ],
            rtol=1e-15,
            atol=0,
        )
        print(f"ratio passed to acos: 1 + {o['par_ratio'] - 1:.4g} and −1 − {-1 - o['anti_ratio']:.4g}")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

