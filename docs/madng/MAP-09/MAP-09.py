"""MAP-09: `mat:eigen` aborts when eigenvector components tie in modulus, stopping `twiss` on stable symmetric skew-quadrupole cells

`mat:eigen` with eigenvectors can abort on a valid real matrix when two components of a complex
eigenvector have equal modulus. LAPACK makes a component of largest modulus real, whereas MAD-NG
picks the one with the largest absolute real part and, when that is negative, raises an error unless
its imaginary part is exactly zero. `twiss` therefore stops on a stable 4 m cell of two thin skew
quadrupoles with integrated strengths 0.6719 and −0.6250 m⁻¹, whose tunes are 0.2091 and 0.2394 from
the traces of its one-turn map. On a grid of 1068 such stable cells, `twiss` fails for 14. The same
cells with normal quadrupoles, and eigenvalues without eigenvectors, are computed correctly.

The script calls `mat:eigen` on the 4-cycle permutation matrix, whose eigenvalues are 1, i, −1 and
−i, then `twiss` on one skew-quadrupole cell and on a grid of cells with strengths f > 0 and d < 0
in steps of 1/64 m⁻¹, keeping those whose half traces show both modes stable and separated. A skew
thin quadrupole acts as a normal one in the planes (x ± y)/√2, so the expected tunes are those of
the normal cell. Eigenvalues without eigenvectors, the complex copy of the permutation matrix and
the cells with normal quadrupoles are the control cases.
"""

import math
import sys

import _madng

F, D = 43 / 64, -40 / 64  # integrated strengths [1/m] of the two thin lenses

SCRIPT = r"""
local matrix, sequence, beam, twiss in MAD
local multipole in MAD.element
local printf in MAD.utility
local function completes (k, f, ...)
  local ok, r = pcall(f, ...)
  printf("%s = %d\n", k, ok and 1 or 0)
  return ok and r or nil
end

local P = matrix{{0,0,0,1},{1,0,0,0},{0,1,0,0},{0,0,1,0}}
local C = P:cplx()
completes('cycle_values' , P.eigen, P)
completes('cycle_complex', C.eigen, C, C:same())
completes('cycle_vectors', P.eigen, P, P:same())

local function cell (kn, f, d) -- 4 m ring: drift 0.5, lens f, drift 2, lens d, drift 1.5
  return sequence { l=4, beam=beam{particle='proton', energy=10},
    multipole { at=0.5, [kn]={0,f} }, multipole { at=2.5, [kn]={0,d} } }
end
local function optics (kn, f, d)
  return twiss { sequence=cell(kn, f, d), coupling=true, mapdef=1 }
end
for _,kn in ipairs{'knl', 'ksl'} do
  local tw = completes(kn, optics, kn, 43/64, -40/64)
  if tw then printf("%s_q1 = %.17g\n%s_q2 = %.17g\n", kn, tw.q1, kn, tw.q2) end
end

local n, fail = 0, {knl=0, ksl=0}
for i=8,56 do for j=8,56 do
  local f, d = i/64, -j/64
  local c1, c2 = 1 + 2*f*d - 2*(f+d), 1 + 2*f*d + 2*(f+d) -- cos(2 pi q) of the two modes
  if math.abs(c1) < 0.99 and math.abs(c2) < 0.99 and math.abs(c1-c2) > 0.01 then
    n = n+1
    for kn in pairs(fail) do
      if not pcall(optics, kn, f, d) then fail[kn] = fail[kn]+1 end
    end
  end
end end
printf("cells = %d\nfail_knl = %d\nfail_ksl = %d\n", n, fail.knl, fail.ksl)
"""


def main() -> None:
    print(_madng.mad_version())
    run = _madng.run_mad(SCRIPT)
    o = _madng.parse_kv(run["stdout"])
    # One-turn 2x2 map D(1.5) L(d) D(2) L(f) D(0.5) of a mode in which the lens f kicks by -f:
    # trace/2 = 1 + 2 f d - 2 (f + d), since the two drifts between the lenses are both 2 m long.
    # The other mode has the opposite signs of f and d.
    q1, q2 = (math.acos(1 + 2 * F * D + s * 2 * (F + D)) / (2 * math.pi) for s in (1, -1))
    trace = "trace of the one-turn map, q = acos(tr/2)/2π"
    tunes = sorted([q1, q2])
    print("Control cases (1 = completes, 0 = aborts):")
    controls = _madng.report(
        [
            ("4-cycle, eigenvalues only", o["cycle_values"], 1, "valid matrix"),
            ("4-cycle, complex matrix, with eigenvectors", o["cycle_complex"], 1, "valid matrix"),
            ("twiss of the normal cell", o["knl"], 1, "stable cell"),
            ("normal cell, smaller tune", min(o["knl_q1"], o["knl_q2"]), tunes[0], trace),
            ("normal cell, larger tune", max(o["knl_q1"], o["knl_q2"]), tunes[1], trace),
            (
                "aborts of twiss on the normal cells",
                o["fail_knl"],
                0,
                f"{o['cells']:.0f} stable cells",
            ),
        ],
        rtol=0,
        atol=1e-12,
    )
    if controls:
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("Real matrices with eigenvectors:")
    defect = _madng.report(
        [
            ("4-cycle, with eigenvectors", o["cycle_vectors"], 1, "valid matrix"),
            ("twiss of the skew cell", o["ksl"], 1, "the normal cell rolled by 45°"),
            (
                "aborts of twiss on the skew cells",
                o["fail_ksl"],
                0,
                f"{o['cells']:.0f} stable cells",
            ),
        ],
        rtol=0,
        atol=0,
    )
    messages = [line for line in run["stderr"].splitlines() if line.startswith("error:")]
    if messages:
        print(f"first message: {messages[0]}")
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
