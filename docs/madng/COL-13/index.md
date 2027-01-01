---
title: "COL-13: Radiation in a straight rbend drops the chord wedge of a face at zero angle to the orbit"
hide:
  - toc
---

# COL-13 — Radiation in a straight `rbend` drops the chord wedge of a face at zero angle to the orbit

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P3 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [srad_face, src/madl_synrad.mad:615–622](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L615-L622)<br>[srad_damp, src/mad_synrad.cpp:298–306](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_synrad.cpp#L298-L306)<br>[radiating path, refman/source/mad_phy_radiation.rst:10](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L10)<br>[straight_field and true_rbend, refman/source/mad_gen_elements.rst:372–376](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L372-L376)<br>[face angles, refman/source/mad_gen_elements.rst:184–185](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L184-L185) |

An `rbend` with `true_rbend=true` is tracked in its straight chord frame, where the radiating path needs a wedge correction at every pole face, including one normal to the orbit. MAD-NG treats a normal face (`e1` or `e2` equal to −α/2, with α the bend angle) as no face and omits its wedge, missing x·tan(α/2) of path at horizontal offset x. In a 2 GeV positron ring of 16 normal-faced bends, `twiss` with `radiate=true` gives an equilibrium horizontal emittance of 3.042 × 10⁻⁷ m instead of 3.821 × 10⁻⁷ m from the radiation integrals. The equivalent `sbend`, or shifting the faces by 10⁻⁹ rad, gives the right result.

Run `python COL-13.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-13.py"

    [Download COL-13.py](COL-13.py)

    ```python
    """COL-13: Radiation in a straight `rbend` drops the chord wedge of a face at zero angle to the orbit

    An `rbend` with `true_rbend=true` is tracked in its straight chord frame, where the radiating path
    needs a wedge correction at every pole face, including one normal to the orbit. MAD-NG treats a
    normal face (`e1` or `e2` equal to −α/2, with α the bend angle) as no face and omits its wedge,
    missing x·tan(α/2) of path at horizontal offset x. In a 2 GeV positron ring of 16 normal-faced
    bends, `twiss` with `radiate=true` gives an equilibrium horizontal emittance of 3.042 × 10⁻⁷ m
    instead of 3.821 × 10⁻⁷ m from the radiation integrals. The equivalent `sbend`, or shifting the
    faces by 10⁻⁹ rad, gives the right result.

    The script compares the loss of positrons at x = ±10 mm with the Liénard loss over the arc between
    the two faces, computed from the geometry, and the emittance of `twiss` with the radiation integrals
    of an independent matrix code. The controls are the `sbend` with the same faces and the straight
    `rbend` with its face angles changed by 10⁻⁹ rad.
    """

    from __future__ import annotations

    import math
    import sys

    import _madng
    import numpy as np

    # CODATA 2018 as in MAD-NG: classical electron radius [m], electron mass [GeV], ħc [GeV·m].
    R_E, M_E, HBARC = 2.8179403262e-15, 0.51099895000e-3, 1.973269804e-16
    ENERGY, LENGTH, ANGLE, X = 3.0, 2.0, 0.2, 0.01  # single bend: [GeV], [m], [rad], [m]
    # Ring: energy [GeV], cells, bend length [m], and quadrupole length [m] and strengths k₁ [m⁻²].
    E_RING, CELLS, L_BEND, L_QUAD, K_F, K_D = 2.0, 16, 2.0, 0.4, 1.05, -0.85
    MAGNETS = {
        "sector": "sbend, normal faces",
        "near": "straight rbend, faces 1e-9 rad off normal",
        "normal": "straight rbend, normal faces",
    }
    FLOWS = {"par": "particle", "lua": "Lua damap", "cpp": "C++ damap"}

    SCRIPT = f"""
    local beam, sequence, track, twiss in MAD
    local sbend, rbend, quadrupole, rfcavity in MAD.element
    local printf in MAD.utility
    local v0 = MAD.gmath.fval
    -- e1 and e2 of an rbend are relative to its parallel faces: -angle/2 is normal to the orbit
    local function bend (key, at, l, angle)
      if key == 'sector' then return sbend {{ at=at, l=l, angle=angle, nslice=16 }} end
      local e = -angle/2 + (key == 'near' and 1e-9 or 0)
      return rbend {{ at=at, l=l, angle=angle, true_rbend=true, e1=e, e2=e, nslice=16 }}
    end
    local b3 = beam {{ particle='positron', energy={ENERGY!r} }}
    local nc, len = {CELLS}, 6*{CELLS}
    local b2 = beam {{ particle='positron', energy={E_RING!r} }}
    for _,key in ipairs{{'sector', 'near', 'normal'}} do
      local seq = sequence {{ l={LENGTH!r}, refer='entry', bend(key, 0, {LENGTH!r}, {ANGLE!r}) }}
      for _,f in ipairs{{ {{'par', false, false}}, {{'lua', 1, false}}, {{'cpp', 1, true}} }} do
        for sx,x in pairs{{ p={X!r}, m={-X!r} }} do
          local _, m = track {{ sequence=seq, beam=b3, X0={{x=x}}, radiate='damping', mapdef=f[2],
                               cmap=f[3], aper=false, save=false }}
          printf("%s_%s_%s = %.17g\\n", key, f[1], sx, -v0(m[1].pt))
        end
      end
      local t = {{ l=len, refer='entry' }}
      for i=0,nc-1 do
        t[#t+1] = quadrupole {{ at=6*i+0.2, l={L_QUAD!r}, k1={K_F!r} }}
        t[#t+1] = bend(key, 6*i+1.5, {L_BEND!r}, 2*math.pi/nc)
        t[#t+1] = quadrupole {{ at=6*i+4.2, l={L_QUAD!r}, k1={K_D!r} }}
      end
      t[#t+1] = rfcavity {{ at=len-0.5, l=0, volt=2, harmon=100, lag=0.5 }}
      local tw = twiss {{ sequence=sequence(t), beam=b2, radiate=true, info=-1 }}
      printf("%s_ex = %.17g\\n", key, tw.ex)
    end
    """


    def loss(x: float) -> float:
        """Liénard loss −Δpt = (2/3) r_e β² γ³ h² × arc, for a particle entering at x along the axis.

        The faces lie on radii of the reference circle of radius ρ, and the particle moves on a circle
        of the same radius whose centre is displaced by x. It meets the exit radius at the angle
        α + asin(x sin(α)/ρ), so the arc is longer than the magnet by ρ asin(x sin(α)/ρ).
        """
        gamma, rho = ENERGY / M_E, LENGTH / ANGLE
        arc = LENGTH + rho * math.asin(x / rho * math.sin(ANGLE))
        return 2 / 3 * R_E * (1 - gamma**-2) * gamma**3 / rho**2 * arc


    def sands_emittance() -> float:
        """Equilibrium εₓ = C_q γ² I₅/(I₂ − I₄) of the ring of sector bends, matrices on (x, x′, δ)."""
        h = 2 * math.pi / CELLS / L_BEND

        def drift(s: float) -> np.ndarray:
            return np.array([[1, s, 0], [0, 1, 0], [0, 0, 1.0]])

        def quad(k: float) -> np.ndarray:
            w = np.sqrt(complex(k))
            c, s = np.cos(w * L_QUAD).real, (np.sin(w * L_QUAD) / w).real
            return np.array([[c, s, 0], [-k * s, c, 0], [0, 0, 1.0]])

        def body(s: float) -> np.ndarray:
            c, d = math.cos(h * s), math.sin(h * s)
            return np.array([[c, d / h, (1 - c) / h], [-h * d, c, d], [0, 0, 1.0]])

        # One period from the start of the bend.
        after = drift(1.4) @ quad(K_D) @ drift(0.7) @ body(L_BEND)
        cell = drift(0.9) @ quad(K_F) @ drift(0.2) @ after
        cos_mu = (cell[0, 0] + cell[1, 1]) / 2
        sin_mu = math.copysign(math.sqrt(1 - cos_mu**2), cell[0, 1])
        beta, alpha = cell[0, 1] / sin_mu, (cell[0, 0] - cell[1, 1]) / (2 * sin_mu)
        optics = np.array([[beta, -alpha], [-alpha, (1 + alpha**2) / beta]])
        disp = np.append(np.linalg.solve(np.eye(2) - cell[:2, :2], cell[:2, 2]), 1.0)
        i2, i4, i5 = h * h * L_BEND, 0.0, 0.0
        nodes, weights = np.polynomial.legendre.leggauss(24)
        for node, weight in zip((nodes + 1) / 2 * L_BEND, weights / 2 * L_BEND, strict=True):
            m = body(node)
            d, dp, _ = m @ disp
            b = m[:2, :2] @ optics @ m[:2, :2].T
            i4 += weight * d * h**3
            i5 += weight * h**3 * (b[1, 1] * d * d - 2 * b[0, 1] * d * dp + b[0, 0] * dp * dp)
        c_q = 55 / (32 * math.sqrt(3)) * HBARC / M_E
        return c_q * (E_RING / M_E) ** 2 * i5 / (i2 - i4)


    def main() -> None:
        print(_madng.mad_version())
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        emittance = sands_emittance()

        def compare(key: str) -> bool:
            off = _madng.report(
                [
                    (
                        f"{MAGNETS[key]}, {name}, x = {x * 1e3:+g} mm, -Δpt",
                        got[f"{key}_{f}_{sx}"],
                        loss(x),
                        "Liénard loss over the arc",
                    )
                    for f, name in FLOWS.items()
                    for sx, x in (("p", X), ("m", -X))
                ],
                rtol=1e-5,
                atol=0,
            )
            off |= _madng.report(
                [(f"ring, {MAGNETS[key]}, εx [m]", got[f"{key}_ex"], emittance, "radiation integrals")],
                rtol=5e-3,
                atol=0,
            )
            return off

        print("Controls:")
        if compare("sector") | compare("near"):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Straight rbend with faces normal to the orbit:")
        _madng.verdict(compare("normal"))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

