"""MAP-07: `exppb` non-convergence warning prints a 0-based variable index

When `damap:exppb` or `cdamap:exppb` reaches its 100-iteration limit without converging, the warning
prints a 0-based variable index instead of the 1-based index used across the map API. Both
`mad_tpsa_exppb` and `mad_ctpsa_exppb` log the raw C loop counter `i` in `exppb did not converged
after %d iterations for variable %d`, while map printing, `fgrad`, and `setvar` use `i + 1`.
Exciting only variable 1 (`x`), 2 (`px`), or 6 (`pt`) of a 6D map with linear vector field
vᵢ = 40 uᵢ produces warnings for variable 0, 1, or 5 on both `damap` and `cdamap`. Convergent flows
(such as strength 1) emit no warning and match exp(1).

The script runs `exppb` on 6D `damap` and `cdamap` identity maps with a linear vector field
vᵢ = k uᵢ acting on a single variable slot i ∈ {1, 2, 6} (`x`, `px`, `pt`). At k = 1 (control),
every run converges to exp(1) with no warning; at k = 40, the 100-term truncation fails to converge
and stderr reports variable 0, 1, or 5 instead of 1, 2, or 6.
"""

import math
import re
import sys

import _madng

WARN_RE = re.compile(r"exppb did not converged after (\d+) iterations for variable (\d+)")

CASE_TEMPLATE = r"""
local printf in MAD.utility
local u = MAD.{kind} {{ nv=6, mo=1 }}
local v = u:same():clear()
v[{slot}] = {strength} * u[{slot}]
local a = u:exppb(v)
local coef = a[{slot}]:get({slot} + 1)
if type(coef) ~= 'number' then coef = coef.re end
printf("diag = %.17g\n", coef)
"""


def run_case(kind: str, strength: int, slot: int) -> tuple[float, list[tuple[int, int]]]:
    res = _madng.run_mad(CASE_TEMPLATE.format(kind=kind, strength=strength, slot=slot))
    diag = _madng.parse_kv(res["stdout"])["diag"]
    warns = [(int(n), int(v)) for n, v in WARN_RE.findall(res["stderr"])]
    return diag, warns


def main() -> None:
    print(_madng.mad_version())
    e1 = math.exp(1.0)
    slot_names = {1: "x", 2: "px", 6: "pt"}

    print("Control cases (strength k = 1, convergent):")
    ctl_cases = []
    for kind in ("damap", "cdamap"):
        for slot in (1, 2, 6):
            diag, warns = run_case(kind, 1, slot)
            if warns:
                sys.exit(f"Unexpected warning for {kind} k=1 slot {slot}: {warns}")
            ctl_cases.append(
                (f"{kind} slot {slot} ({slot_names[slot]}) diag", diag, e1, "exp(1), 0 warnings")
            )
    if _madng.report(ctl_cases, rtol=1e-13, atol=1e-13):
        sys.exit("A control case disagrees with exp(1); the comparison is invalid.")

    # For vᵢ = 40 uᵢ, the 100th Taylor term is 40¹⁰⁰/100! ≈ 172.2 > stopping tolerance, so the
    # 100-iteration loop terminates without converging on slot `slot` only.
    print("Non-convergent cases (strength k = 40, 100-iteration cap):")
    defect_cases = []
    for kind in ("damap", "cdamap"):
        for slot in (1, 2, 6):
            _, warns = run_case(kind, 40, slot)
            if len(warns) != 1 or warns[0][0] != 100:
                sys.exit(f"Expected one 100-iteration warning for {kind} slot {slot}, got {warns}")
            reported = warns[0][1]
            defect_cases.append(
                (
                    f"{kind} slot {slot} ({slot_names[slot]}) warned variable",
                    float(reported),
                    float(slot),
                    "1-based variable index",
                )
            )
    defect = _madng.report(defect_cases, rtol=0, atol=0)
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
