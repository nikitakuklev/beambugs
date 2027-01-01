"""OPT-13: `match` per-variable `sign=false` cannot override a global `variables.sign=true` constraint

In `match`, `sign=true` keeps a variable from crossing zero, and the manual gives an attribute set
on one variable precedence over the one set for all variables. A variable with `sign=false` under a
global `sign=true` is nevertheless kept from crossing zero. Solving a + b = −1 and a − b = −5 from a
= b = 1, with `sign=false` on a, stops at a = 0 with a penalty of 3 instead of reaching the solution
a = −3, b = 2, with the methods `LD_JACOBIAN`, `LD_LMDIF` and `LN_COBYLA`. The attribute `min` set
on one variable does override the global one.

The script solves a + b = −1 and a − b = −5 with `match`, both variables starting at 1, with the
methods `LD_JACOBIAN`, `LD_LMDIF` and `LN_COBYLA`. The only solution is a = −3 and b = 2, so a must
change sign and b must not. The controls are the match without the global `sign`, and the same
precedence rule for `min`, whose local value overrides the global one.
"""

from __future__ import annotations

import sys

import _madng

METHODS = ("LD_JACOBIAN", "LD_LMDIF", "LN_COBYLA")

SCRIPT = r"""
local match in MAD
local printf in MAD.utility
local function solve (tag, method, global, loc)
  local q = { a=1, b=1 }
  local va = { name='a', get=\ -> q.a, set=\x -> do q.a = x end, sign=loc.sign, min=loc.min }
  local vb = { name='b', get=\ -> q.b, set=\x -> do q.b = x end }
  local status, fmin = match {
    command   = \ -> q,
    variables = { sign=global.sign, min=global.min, va, vb },
    equalities= { { expr=\ -> q.a+q.b+1 }, { expr=\ -> q.a-q.b+5 } },
    objective = { method=method, fmin=1e-9 }, maxcall=400, info=0 }
  printf("%s_a = %.17g\n%s_b = %.17g\n%s_fmin = %.17g\n", tag, q.a, tag, q.b, tag, fmin)
end
for _,m in ipairs{'LD_JACOBIAN', 'LD_LMDIF', 'LN_COBYLA'} do
  solve(m..'_free'    , m, {}         , {})
  solve(m..'_min'     , m, {min=0}    , {min=-10})
  solve(m..'_override', m, {sign=true}, {sign=false})
end
"""


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
    names = {
        "free": "no global constraint",
        "min": "min=0, a.min=-10",
        "override": "sign=true, a.sign=false",
    }

    def cases(kind: str) -> list[tuple[str, float, float, str]]:
        return [
            (f"{m}, {names[kind]}, {v}", o[f"{m}_{kind}_{v}"], x, "solution of the two equations")
            for m in METHODS
            for v, x in (("a", -3), ("b", 2))
        ]

    print("Control cases:")
    if _madng.report(cases("free") + cases("min"), rtol=0, atol=1e-6):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Global sign=true with a local sign=false:")
    override = [c for c in cases("override") if c[0].endswith("a")]
    override += [
        (f"{m}, {names['override']}, penalty", o[f"{m}_override_fmin"], 0, "solvable system")
        for m in METHODS
    ]
    _madng.verdict(_madng.report(override, rtol=0, atol=1e-6))


if __name__ == "__main__":
    main()
