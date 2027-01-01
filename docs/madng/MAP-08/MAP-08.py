"""MAP-08: `fromptc(r_)` retains stale rows when reusing a pre-filled 6D destination damap

Reusing a pre-filled 6D destination `r_` in `damap:fromptc(r_)` or `cdamap:fromptc(r_)` for a map
with fewer than six variables leaves stale terms in unmapped rows instead of extending them with
the identity. `fromptc` converts only mapped rows and sets identity solely on rows that test zero,
whereas the manual specifies six-variable extension matching the fresh-result case. After a 6D
conversion writes t = −1.1 + 5t + 1.3x² and pt = −0.7 + 4pt + 0.9x² into `r_`, a 4D reuse retains
both instead of t and pt, 5D retains stale t, and 2D retains stale y, py, t, and pt. Omitting `r_`,
calling `r_:eye()` beforehand, or converting a 6D map is unaffected.

The script fills a 6D destination `rr` via `m6:fromptc(rr)` for both `damap` and `cdamap` at order
3, then reuses `rr` in `m4:fromptc(rr)`, `m2:fromptc(rr)`, and `m5:fromptc(rr)` and compares every
unmapped row against the 6D identity map. Controls verify fresh `m4:fromptc()`, resetting `rr` with
`rr:eye()` before reuse, and that mapped rows (including `pt` in 5D) are overwritten as expected.
"""

import sys

import _madng

SCRIPT = r"""
local damap, cdamap in MAD
local printf in MAD.utility
local function out (k, v)
  if type(v) ~= 'number' then v = v.re end
  printf("%s = %.17g\n", k, v)
end

local function make_m6 (ctor)
  local m = ctor { nv=6, mo=3 }
  local x2 = m[1]^2
  -- PTC coordinates (x, px, y, py, pt, -t): fromptc maps row 5 -> pt and -row 6 -> t
  -- (with odd powers of PTC slot 6 negated, so 1.1 + 5*(-t) - 1.3*x^2 -> -1.1 + 5*t + 1.3*x^2).
  m[1] =  0.1 + 1.5*m[1] + 0.2*x2
  m[2] = -0.2 + 0.8*m[2] + 0.3*x2
  m[3] =  0.3 + 2.0*m[3] + 0.5*x2
  m[4] =  0.4 + 3.0*m[4] + 0.6*x2
  m[5] = -0.7 + 4.0*m[5] + 0.9*x2
  m[6] =  1.1 + 5.0*m[6] - 1.3*x2
  return m
end

local function make_sub (ctor, nv)
  local m = ctor { nv=nv, mo=3 }
  local x2 = m[1]^2
  m[1] = 0.5 + m[1] - 0.25*x2
  if nv == 5 then
    m[5] = 0.2 + m[5] + 0.75*x2
  end
  return m
end

for _, spec in ipairs { {'r', damap}, {'c', cdamap} } do
  local p, ctor = spec[1], spec[2]
  local id = ctor { nv=6, mo=3 }
  local m6 = make_m6(ctor)
  local m4 = make_sub(ctor, 4)
  local m2 = make_sub(ctor, 2)
  local m5 = make_sub(ctor, 5)

  -- Control 1: fresh 4D conversion with omitted r_ extends rows t and pt with identity
  local f4 = m4:fromptc()
  out(p..'_fresh4_unmapped', (f4.t - id.t):norm() + (f4.pt - id.pt):norm())

  -- Control 2: calling rr:eye() before reuse resets unmapped rows to identity
  local rr_eye = ctor { nv=6, mo=3 }
  m6:fromptc(rr_eye)
  rr_eye:eye()
  assert(rawequal(m4:fromptc(rr_eye), rr_eye))
  out(p..'_eye4_unmapped', (rr_eye.t - id.t):norm() + (rr_eye.pt - id.pt):norm())

  -- Defect 1: m6:fromptc(rr) followed by m4:fromptc(rr) retains stale t and pt
  local rr4 = ctor { nv=6, mo=3 }
  m6:fromptc(rr4)
  assert(rawequal(m4:fromptc(rr4), rr4))
  out(p..'_4d_t_c0', rr4.t:get0())
  out(p..'_4d_t_lin', rr4.t:get('000010'))
  out(p..'_4d_t_x2', rr4.t:get('200000'))
  out(p..'_4d_pt_c0', rr4.pt:get0())
  out(p..'_4d_pt_lin', rr4.pt:get('000001'))
  out(p..'_4d_pt_x2', rr4.pt:get('200000'))

  -- Defect 2: m6:fromptc(rr) followed by m2:fromptc(rr) retains stale y, py, t, pt
  local rr2 = ctor { nv=6, mo=3 }
  m6:fromptc(rr2)
  assert(rawequal(m2:fromptc(rr2), rr2))
  out(p..'_2d_y_norm', (rr2.y - id.y):norm())
  out(p..'_2d_py_norm', (rr2.py - id.py):norm())
  out(p..'_2d_t_norm', (rr2.t - id.t):norm())
  out(p..'_2d_pt_norm', (rr2.pt - id.pt):norm())

  -- Defect 3: m6:fromptc(rr) followed by m5:fromptc(rr) updates pt but retains stale t
  local rr5 = ctor { nv=6, mo=3 }
  m6:fromptc(rr5)
  assert(rawequal(m5:fromptc(rr5), rr5))
  local exp_pt = 0.2 + id.pt + 0.75*id.x^2
  out(p..'_5d_pt_err', (rr5.pt - exp_pt):norm())
  out(p..'_5d_t_c0', rr5.t:get0())
  out(p..'_5d_t_lin', rr5.t:get('000010'))
  out(p..'_5d_t_x2', rr5.t:get('200000'))
  out(p..'_5d_t_norm', (rr5.t - id.t):norm())
end
"""


def main() -> None:
    print(_madng.mad_version())
    o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

    print("Control cases:")
    controls = _madng.report(
        [
            (
                "damap fresh m4:fromptc() unmapped (t, pt) residual",
                o["r_fresh4_unmapped"],
                0.0,
                "identity rows t and pt",
            ),
            (
                "damap rr:eye() then m4:fromptc(rr) unmapped residual",
                o["r_eye4_unmapped"],
                0.0,
                "eye resets unmapped rows",
            ),
            (
                "damap m5:fromptc(rr) mapped pt row residual",
                o["r_5d_pt_err"],
                0.0,
                "mapped pt overwritten",
            ),
            (
                "cdamap fresh m4:fromptc() unmapped (t, pt) residual",
                o["c_fresh4_unmapped"],
                0.0,
                "identity rows t and pt",
            ),
            (
                "cdamap rr:eye() then m4:fromptc(rr) unmapped residual",
                o["c_eye4_unmapped"],
                0.0,
                "eye resets unmapped rows",
            ),
            (
                "cdamap m5:fromptc(rr) mapped pt row residual",
                o["c_5d_pt_err"],
                0.0,
                "mapped pt overwritten",
            ),
        ],
        rtol=0,
        atol=1e-14,
    )
    if controls:
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

    print("Reusing pre-filled 6D destination rr after m6:fromptc(rr):")
    defect = _madng.report(
        [
            ("damap 4D reuse t constant", o["r_4d_t_c0"], 0.0, "identity row t"),
            ("damap 4D reuse t linear coef", o["r_4d_t_lin"], 1.0, "identity row t"),
            ("damap 4D reuse t x² coef", o["r_4d_t_x2"], 0.0, "identity row t"),
            ("damap 4D reuse pt constant", o["r_4d_pt_c0"], 0.0, "identity row pt"),
            ("damap 4D reuse pt linear coef", o["r_4d_pt_lin"], 1.0, "identity row pt"),
            ("damap 4D reuse pt x² coef", o["r_4d_pt_x2"], 0.0, "identity row pt"),
            ("damap 2D reuse y (row − id) norm", o["r_2d_y_norm"], 0.0, "identity row y"),
            ("damap 2D reuse py (row − id) norm", o["r_2d_py_norm"], 0.0, "identity row py"),
            ("damap 2D reuse t (row − id) norm", o["r_2d_t_norm"], 0.0, "identity row t"),
            ("damap 2D reuse pt (row − id) norm", o["r_2d_pt_norm"], 0.0, "identity row pt"),
            ("damap 5D reuse t constant", o["r_5d_t_c0"], 0.0, "identity row t"),
            ("damap 5D reuse t linear coef", o["r_5d_t_lin"], 1.0, "identity row t"),
            ("damap 5D reuse t x² coef", o["r_5d_t_x2"], 0.0, "identity row t"),
            ("cdamap 4D reuse t constant (re)", o["c_4d_t_c0"], 0.0, "identity row t"),
            ("cdamap 4D reuse t linear coef (re)", o["c_4d_t_lin"], 1.0, "identity row t"),
            ("cdamap 4D reuse t x² coef (re)", o["c_4d_t_x2"], 0.0, "identity row t"),
            ("cdamap 4D reuse pt constant (re)", o["c_4d_pt_c0"], 0.0, "identity row pt"),
            ("cdamap 4D reuse pt linear coef (re)", o["c_4d_pt_lin"], 1.0, "identity row pt"),
            ("cdamap 4D reuse pt x² coef (re)", o["c_4d_pt_x2"], 0.0, "identity row pt"),
            ("cdamap 2D reuse y (row − id) norm", o["c_2d_y_norm"], 0.0, "identity row y"),
            ("cdamap 2D reuse py (row − id) norm", o["c_2d_py_norm"], 0.0, "identity row py"),
            ("cdamap 2D reuse t (row − id) norm", o["c_2d_t_norm"], 0.0, "identity row t"),
            ("cdamap 2D reuse pt (row − id) norm", o["c_2d_pt_norm"], 0.0, "identity row pt"),
            ("cdamap 5D reuse t (row − id) norm", o["c_5d_t_norm"], 0.0, "identity row t"),
        ],
        rtol=0,
        atol=1e-14,
    )
    _madng.verdict(defect)


if __name__ == "__main__":
    main()
