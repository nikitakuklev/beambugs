"""OPT-20: `match` with `LN_COBYLA` returns `MAXCALL` instead of `FAILURE` when no valid point exists and can leave NaN in bounded variables

When every trial point of a `match` is invalid, for example because `twiss` finds no stable optics,
the manual specifies status `FAILURE`. The least-squares methods return `FAILURE` and restore the
initial values. The NLopt method `LN_COBYLA`, the default with a user objective, returns `MAXCALL`
instead and leaves its last trial value in the variable, even when this is NaN and the variable has
limits. For a FODO cell of 10 GeV protons that is unstable for every allowed focusing strength
between 0.9 and 1.2 m⁻², it ends after 20 calls with the strength at NaN instead of its initial 1
m⁻².

The script matches the focusing strength of a FODO cell between limits where the horizontal motion
is unstable everywhere, so that `twiss` returns nil at each point; the half trace of the transfer
matrix is checked over the whole range. The expected status is `FAILURE` and the expected final
strength the initial one. The controls are the least-squares methods `LD_JACOBIAN` and `LD_LMDIF`.
The methods run are `LN_COBYLA`, with and without a limit on the calls, `LD_LBFGS` and `LD_SLSQP`.
"""

from __future__ import annotations

import math
import sys

import _madng
import numpy as np

START, RANGE, KD = 1.0, (0.9, 1.2), -1.0  # k1 [m⁻²]: initial value and limits of kf, value of kd

SCRIPT = r"""
local sequence, beam, twiss, match in MAD
local quadrupole in MAD.element
local printf in MAD.utility
local function run (key, method, maxcall)
  local seq = sequence { l=10, refer='entry', beam=beam { particle='proton', energy=10 },
    quadrupole 'qf' { at=0, l=1, k1=1 }, quadrupole 'qd' { at=5, l=1, k1=-1 } }
  local status, penalty, ncall = match {
    command      := twiss { sequence=seq, observe=1, info=0 }, -- nil: no periodic optics
    variables    = { { var='seq.qf.k1', min=.9, max=1.2 } },
    inequalities = { { expr=\t -> t.beta11[1]-20 } },
    objective    = { method=method }, maxcall=maxcall, info=0 }
  printf("%s_failure = %d\n%s_kf = %.17g\n", key, status == 'FAILURE' and 1 or 0, key, seq.qf.k1)
  printf("status %s: %s after %d calls, penalty %g\n", key, status, ncall, penalty)
end
run('jacobian'    , 'LD_JACOBIAN', 20)
run('lmdif'       , 'LD_LMDIF'   , 20)
run('cobyla'      , 'LN_COBYLA'  , 20)
run('cobyla_nomax', 'LN_COBYLA'  , nil)
run('lbfgs'       , 'LD_LBFGS'   , 20)
run('slsqp'       , 'LD_SLSQP'   , 20)
"""


def half_trace(kf: float) -> float:
    """Half the trace of the horizontal matrix of the cell; the motion is unstable when |·| > 1."""

    def quad(k: float) -> np.ndarray:
        w = math.sqrt(abs(k))
        c, s = (math.cos, math.sin) if k > 0 else (math.cosh, math.sinh)
        return np.array([[c(w), s(w) / w], [-math.copysign(w, k) * s(w), c(w)]])

    drift = np.array([[1, 4], [0, 1]])
    return float(np.trace(drift @ quad(KD) @ drift @ quad(kf))) / 2


def main() -> None:
    print(_madng.mad_version())
    least = min(abs(half_trace(kf)) for kf in np.linspace(*RANGE, 301))
    print(f"smallest |trace/2| for kf in {RANGE}: {least:.4g}, every point is unstable")
    if least <= 1:
        sys.exit("The cell is stable for a value of kf within the limits.")
    out = _madng.run_mad(SCRIPT)["stdout"]
    o = _madng.parse_kv(out, finite=False)

    def cases(key: str, name: str) -> list[tuple[str, float, float, str]]:
        return [
            (f"{name}, status FAILURE", o[f"{key}_failure"], 1, "no valid point"),
            (f"{name}, final kf", o[f"{key}_kf"], START, "initial value restored"),
        ]

    print("Control cases:")
    if _madng.report(cases("jacobian", "LD_JACOBIAN") + cases("lmdif", "LD_LMDIF"), rtol=0, atol=0):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("NLopt methods:")
    defect = _madng.report(
        cases("cobyla", "LN_COBYLA, maxcall=20")
        + cases("cobyla_nomax", "LN_COBYLA, no maxcall")
        + cases("lbfgs", "LD_LBFGS")[:1]
        + cases("slsqp", "LD_SLSQP")[:1],
        rtol=0,
        atol=0,
    )
    print("\n".join(line for line in out.splitlines() if line.startswith("status ")))
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
