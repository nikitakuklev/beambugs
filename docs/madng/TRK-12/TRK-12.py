"""TRK-12: Entry pole-face attributes (`e1`, `h1`) on a hard-edge `solenoid` or thick `elseparator` with empty multipole arrays fail in Lua maps while C++ maps track them

Giving an entry pole-face attribute (`e1` or `h1`) to a hard-edge `solenoid` or a thick
`elseparator` without `knl` or `ksl` stops particle tracking and `cmap=false` damaps with a Lua
error that does not name the element. Without a dipole field such a face has no effect, so the
element should keep its map with flat faces. A 1 m solenoid of strength `ks = 0.5` m⁻¹ takes a
particle from x = 5 mm to 4.694 mm, as the exact solution gives. The default compiled damap flow
(`cmap=true`) and particle tracking with `knl={0}` return that value.

The script sets `e1` and `h1` to 0.1 on a 1 m solenoid and on a 1 m, 5 MV/m separator, and tracks a
particle, a damap with the Lua maps and a damap with the C++ maps. The expected coordinates are the
closed forms for a uniform solenoid field and a uniform electrostatic field. Flat faces, `knl={0}`
and the C++ maps are the control cases.
"""

import math
import sys

import _madng

X0, L, KS, EY = 5e-3, 1.0, 0.5, 5e-3  # x [m], length [m], ks [1/m], ey [GV/m]

SCRIPT = r"""
local beam, sequence, track in MAD
local E = MAD.element
local b = beam { particle='electron', energy=3 }
io.write('pc = ', string.format('%.17g', b.pc), '\nbeta = ', string.format('%.17g', b.beta), '\n')
local flows = { particle={false, true}, lua={1, false}, cpp={1, true} }
for _,kind in ipairs{ 'solenoid', 'elseparator' } do
  for _,face in ipairs{ 'none', 'e1', 'h1' } do
    for _,fill in ipairs{ 'empty', 'zero' } do
      for flow,opt in pairs(flows) do
        local a = { at=0, l=1, knl = fill == 'zero' and {0} or nil }
        if kind == 'solenoid' then a.ks = 0.5 else a.ey = 5 end
        if face ~= 'none' then a[face] = 0.1 end
        local seq = sequence { l=1, refer='entry', E[kind] 'dev' (a) }
        local ok, r, m = pcall(track, { sequence=seq, beam=b, X0={x=5e-3}, mapdef=opt[1], cmap=opt[2],
                                        save=false })
        local v = ok and m[1][kind == 'solenoid' and 'x' or 'py'] or nil
        if ok and flow ~= 'particle' then v = v:get0() end
        local s = ok and string.format('%.17g', v) or 'error '..tostring(r):match('^[^\n]+')
        io.write('@', table.concat({kind, face, fill, flow}, ' '), '|', s, '\n')
      end
    end
  end
end
"""


def main() -> None:
    print(_madng.mad_version())
    out = _madng.run_mad(SCRIPT)["stdout"]
    kv = _madng.parse_kv(out)
    rows = dict(ln[1:].split("|", 1) for ln in out.splitlines() if ln.startswith("@"))
    # Without a dipole the rotations of the two sides of a tilted face cancel and a curved face
    # gives no kick, so each element keeps the map it has with flat faces. From px = py = 0:
    # solenoid x cos²(KL/pz), K = ks/2, pz = √(1 − K²x²); separator py = sinh(q Ey L/P₀c)/β₀.
    k = KS / 2
    angle = k * L / math.sqrt(1 - (k * X0) ** 2)
    expected = {
        "solenoid": (X0 * math.cos(angle) ** 2, "x", "x₀ cos²(KL/pz)"),
        "elseparator": (
            math.sinh(-EY * L / kv["pc"]) / kv["beta"],
            "py",
            "sinh(q Ey L/P₀c)/β₀",
        ),
    }
    controls, failures = [], []
    for key, text in rows.items():
        kind, face, fill, flow = key.split()
        value, _, _ = expected[kind]
        ok = not text.startswith("error") and abs(float(text) - value) <= 1e-12 * abs(value)
        lua_face = face != "none" and fill == "empty" and flow != "cpp"
        (failures if lua_face else controls).append((key, ok, text))
    print("Control cases (flat faces, knl={0}, C++ maps):")
    for kind, (value, name, how) in expected.items():
        mine = [ok for key, ok, _ in controls if key.startswith(kind)]
        print(
            f"{kind}, {name}: {sum(mine)} of {len(mine)} runs agree with {value:.4g} ({how}), "
            f"{'agrees' if all(mine) else 'off'}"
        )
    if not all(ok for _, ok, _ in controls):
        sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
    print("One entry face attribute at 0.1, no knl or ksl, Lua maps:")
    for kind, (value, name, how) in expected.items():
        for face in ("e1", "h1"):
            for flow in ("particle", "lua"):
                ok, text = next(f[1:] for f in failures if f[0] == f"{kind} {face} empty {flow}")
                run = "particle" if flow == "particle" else "damap, cmap=false"
                print(
                    f"{kind} {face}, {run}: observed {text}, expected {name} = {value:.4g} ({how}), "
                    f"{'agrees' if ok else 'off'}"
                )
    _madng.verdict(not all(ok for _, ok, _ in failures))


if __name__ == "__main__":
    main()
