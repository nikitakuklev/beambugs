---
title: "COL-12: Sub-elements inside a radiating bend repeat its pole-face wedges at every cut"
hide:
  - toc
---

# COL-12 — Sub-elements inside a radiating bend repeat its pole-face wedges at every cut

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Radiation, beam-beam and apertures |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [srad_face, src/madl_synrad.mad:615–622](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_synrad.mad#L615-L622)<br>[srad_damp, src/mad_synrad.cpp:298–306](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_synrad.cpp#L298-L306)<br>[tracksub, src/madl_etrck.mad:1078–1095](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1078-L1095)<br>[get_slc, src/madl_symint.mad:180–196](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_symint.mad#L180-L196)<br>[pole face angles, refman/source/mad_phy_radiation.rst:10](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_radiation.rst#L10)<br>[marker, refman/source/mad_gen_elements.rst:317](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L317)<br>[sub-elements, refman/source/mad_cmd_track.rst:465](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L465) |

At horizontal offset x, each pole face of angle e shortens the radiating path in a bend by the wedge x·tan(e). When a bend contains sub-elements, even markers, MAD-NG tracks the segments between them one by one and applies both wedges to every segment. In a 2 GeV positron ring of 16 default `rbend` magnets, `twiss` with `radiate=true` gives an equilibrium horizontal emittance of 4.394 × 10⁻⁷ m, matching the radiation integrals. One marker at the middle of each bend lowers it to 3.527 × 10⁻⁷ m, and three markers to 2.519 × 10⁻⁷ m. Bends with zero wedge angle in their body frame, such as a default `sbend` or a parallel-faced `rbend` with `true_rbend=true`, are unaffected.

Run `python COL-12.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: COL-12.py"

    [Download COL-12.py](COL-12.py)

    ```python
    """COL-12: Sub-elements inside a radiating bend repeat its pole-face wedges at every cut

    At horizontal offset x, each pole face of angle e shortens the radiating path in a bend by the
    wedge x·tan(e). When a bend contains sub-elements, even markers, MAD-NG tracks the segments between
    them one by one and applies both wedges to every segment. In a 2 GeV positron ring of 16 default
    `rbend` magnets, `twiss` with `radiate=true` gives an equilibrium horizontal emittance of 4.394 ×
    10⁻⁷ m, matching the radiation integrals. One marker at the middle of each bend lowers it to 3.527
    × 10⁻⁷ m, and three markers to 2.519 × 10⁻⁷ m. Bends with zero wedge angle in their body frame,
    such as a default `sbend` or a parallel-faced `rbend` with `true_rbend=true`, are unaffected.

    The script puts zero, one or three markers in a default 2 m, 0.2 rad `rbend` and compares the loss
    of a 3 GeV positron at x = 10 mm with the Liénard loss over the path between the parallel faces,
    which is 2 m at any x. It then computes the emittance of the ring with `twiss` and compares it with
    the radiation integrals of an independent matrix code. The controls are the magnets without markers
    and a ring of default `sbend` magnets with one marker each.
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
    FLOWS = {"par": "particle", "lua": "Lua damap", "cpp": "C++ damap"}

    SCRIPT = f"""
    local beam, sequence, track, twiss in MAD
    local sbend, rbend, marker, quadrupole, rfcavity in MAD.element
    local printf in MAD.utility
    local v0 = MAD.gmath.fval
    local function bend (kind, nmark, o) -- 12 slices in total, nmark markers at equal distances
      o.nslice = 12/(nmark+1)
      for i=1,nmark do o[i] = marker ('m'..i) {{ sat=i/(nmark+1) }} end
      return kind (o)
    end
    local b3 = beam {{ particle='positron', energy={ENERGY!r} }}
    for _,n in ipairs{{0, 1, 3}} do
      local seq = sequence {{ l={LENGTH!r}, refer='entry', bend(rbend, n, {{at=0, l={LENGTH!r}, angle={ANGLE!r}}}) }}
      for _,f in ipairs{{ {{'par', false, false}}, {{'lua', 1, false}}, {{'cpp', 1, true}} }} do
        local _, m = track {{ sequence=seq, beam=b3, X0={{x={X!r}}}, radiate='damping', mapdef=f[2],
                             cmap=f[3], aper=false, save=false }}
        printf("%s_%d = %.17g\\n", f[1], n, -v0(m[1].pt))
      end
    end
    local nc, len = {CELLS}, 6*{CELLS}
    local b2 = beam {{ particle='positron', energy={E_RING!r} }}
    local function ring (key, kind, nmark)
      local t = {{ l=len, refer='entry' }}
      for i=0,nc-1 do
        t[#t+1] = quadrupole {{ at=6*i+0.2, l={L_QUAD!r}, k1={K_F!r} }}
        t[#t+1] = bend(kind, nmark, {{ at=6*i+1.5, l={L_BEND!r}, angle=2*math.pi/nc }})
        t[#t+1] = quadrupole {{ at=6*i+4.2, l={L_QUAD!r}, k1={K_D!r} }}
      end
      t[#t+1] = rfcavity {{ at=len-0.5, l=0, volt=2, harmon=100, lag=0.5 }}
      local tw = twiss {{ sequence=sequence(t), beam=b2, radiate=true, info=-1 }}
      printf("%s_%d = %.17g\\n", key, nmark, tw.ex)
    end
    for _,n in ipairs{{0, 1, 3}} do ring('rbend', rbend, n) end
    for _,n in ipairs{{0, 1}} do ring('sbend', sbend, n) end
    """


    def sands_emittance(face: float) -> float:
        """Equilibrium εₓ = C_q γ² I₅/(I₂ − I₄) of the ring, bends with both face angles `face`.

        Matrices act on (x, x′, δ). A face of angle e is x′ += h tan(e) x, and it shortens the path in
        the field by x tan(e), which adds −h² D tan(e) to I₄ at each of the two faces.
        """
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

        edge = np.array([[1, 0, 0], [h * math.tan(face), 1, 0], [0, 0, 1.0]])
        # One period from the start of the bend body: rest of the cell, then the start of the next one.
        after = drift(1.4) @ quad(K_D) @ drift(0.7) @ edge @ body(L_BEND)
        cell = edge @ drift(0.9) @ quad(K_F) @ drift(0.2) @ after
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
        i4 -= h * h * math.tan(face) * (disp[0] + (body(L_BEND) @ disp)[0])
        c_q = 55 / (32 * math.sqrt(3)) * HBARC / M_E
        return c_q * (E_RING / M_E) ** 2 * i5 / (i2 - i4)


    def main() -> None:
        print(_madng.mad_version())
        got = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])
        gamma = ENERGY / M_E
        loss = 2 / 3 * R_E * (1 - gamma**-2) * gamma**3 * ANGLE**2 / LENGTH
        straight, sector = sands_emittance(math.pi / CELLS), sands_emittance(0.0)
        path, integrals = "Liénard loss over 2 m", "radiation integrals"
        print("Controls:")
        off = _madng.report(
            [
                (f"rbend without marker, {name}, -Δpt", got[f"{f}_0"], loss, path)
                for f, name in FLOWS.items()
            ],
            rtol=1e-5,
            atol=0,
        )
        off |= _madng.report(
            [
                ("ring of rbends without marker, εx [m]", got["rbend_0"], straight, integrals),
                ("ring of sbends without marker, εx [m]", got["sbend_0"], sector, integrals),
                ("ring of sbends, one marker each, εx [m]", got["sbend_1"], sector, integrals),
            ],
            rtol=3e-3,
            atol=0,
        )
        if off:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Default rbend with markers:")
        defect = _madng.report(
            [
                (f"rbend, {n} marker(s), {name}, -Δpt", got[f"{f}_{n}"], loss, path)
                for n in (1, 3)
                for f, name in FLOWS.items()
            ],
            rtol=1e-5,
            atol=0,
        )
        defect |= _madng.report(
            [
                (f"ring of rbends, {n} marker(s) each, εx [m]", got[f"rbend_{n}"], straight, integrals)
                for n in (1, 3)
            ],
            rtol=3e-3,
            atol=0,
        )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

