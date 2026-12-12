---
title: "TRK-75: The manual's magnetic multipole hard-edge fringe map uses the wrong angular term and drops the incoming z"
hide:
  - toc
---

# TRK-75 — The manual's magnetic multipole hard-edge fringe map uses the wrong angular term and drops the incoming z

| | |
|---|---|
| Code | [Bmad](../index.md) · Tracking, RF, fields and spin |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Source | [hard-edge generator, bmad/doc/fringe-fields.tex:391–395](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/fringe-fields.tex#L391-L395)<br>[implicit map, bmad/doc/fringe-fields.tex:403–410](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/fringe-fields.tex#L403-L410)<br>[sad_mult section, bmad/doc/charged-tracking.tex:1505–1511](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/charged-tracking.tex#L1505-L1511)<br>[hard_multipole_edge_kick, bmad/modules/fringe_mod.f90:836–899](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/modules/fringe_mod.f90#L836-L899)<br>[the edge dispatcher, bmad/low_level/apply_element_edge_kick.f90:171–186](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/apply_element_edge_kick.f90#L171-L186) |

The Bmad manual's magnetic multipole hard-edge fringe map writes its Lie generator with x pₓ − y pᵧ in place of the angular momentum x pᵧ − y pₓ, and its longitudinal update z^f = (pₓ^f fˣ + pᵧ^f fʸ)/(1+δ)² omits the incoming z. Bmad's tracking code and the manual's sad_mult section use the angular momentum and z^f = z + (pₓ^f fˣ + pᵧ^f fʸ)/(1+δ)², which an independent derivation from the magnetic scalar potential reproduces. For a 3 GeV/c particle at x = 12 mm, y = −7 mm entering a 0.2 m quadrupole with K₁ = 7.5 m⁻², the edge shifts x by 2.119 µm, while the printed map gives 3.138 µm. The printed z update discards an incoming z of 4 mm, so that map is not symplectic.

Run `python TRK-75.py` with [_bmad.py](../helpers/_bmad.py) in the same directory.

??? example "Reproducer: TRK-75.py"

    [Download TRK-75.py](TRK-75.py)

    ```python
    """TRK-75: The manual's magnetic multipole hard-edge fringe map uses the wrong angular term and drops the incoming z

    The Bmad manual's magnetic multipole hard-edge fringe map writes its Lie generator with x pₓ − y pᵧ in place of the angular momentum x pᵧ − y pₓ, and its longitudinal update z^f = (pₓ^f fˣ + pᵧ^f fʸ)/(1+δ)² omits the incoming z. Bmad's tracking code and the manual's sad_mult section use the angular momentum and z^f = z + (pₓ^f fˣ + pᵧ^f fʸ)/(1+δ)², which an independent derivation from the magnetic scalar potential reproduces. For a 3 GeV/c particle at x = 12 mm, y = −7 mm entering a 0.2 m quadrupole with K₁ = 7.5 m⁻², the edge shifts x by 2.119 µm, while the printed map gives 3.138 µm. The printed z update discards an incoming z of 4 mm, so that map is not symplectic.

    The script reads the two printed expressions from the manual in BMAD_SOURCE and applies Bmad's production edge kick to one fixed particle at both faces of a quadrupole, a sextupole and a skew quadrupole in a fresh native process. It compares Bmad with the implicit map built from the corrected generator, which agrees to roundoff, and with the map as printed. A zero-strength quadrupole is the longitudinal case: its fringe must leave the incoming z unchanged.
    """

    from __future__ import annotations

    import re

    import numpy as np
    from _bmad import compare, fortran, source, verdict

    PROGRAM = r"""
    program trk75
    use bmad
    implicit none
    type(lat_struct) :: lat
    type(coord_struct) :: orb
    type(fringe_field_info_struct) :: info
    integer :: i, k, face(2), loc(2)
    real(rp) :: start(6), mat(6,6)
    logical :: err
    call bmad_parser('lat.bmad', lat, err_flag=err)
    if (err) error stop 'parse failure'
    face = [first_track_edge$, second_track_edge$]
    loc = [upstream_end$, downstream_end$]
    read(*,*) start
    do i = 1, lat%n_ele_track
      do k = 1, 2
        call init_coord(orb, start, lat%ele(i), loc(k))
        ! The production edge dispatcher that tracking calls at each face.
        call init_fringe_info(info, lat%ele(i))
        info%particle_at = face(k)
        call mat_make_unit(mat)
        call apply_element_edge_kick(orb, info, lat%ele(i), lat%param, .false., mat, .false.)
        if (orb%state /= alive$) error stop 'particle lost'
        write(*,'(a,2i4,6es26.17)') 'EDGE', i, k, orb%vec
      enddo
    enddo
    end program
    """

    START = np.array([0.012, 0.0025, -0.007, -0.0011, 0.004, 0.03])
    # name, element, multipole order m, normal and skew coefficient per unit length of
    # (b_m + i a_m)(x + i y)^(m+1): K_m/m! for magnets, integrated a_m/L for sad_mult.
    CASES = [
        ("quadrupole K1 = 7.5", "quadrupole, k1 = 7.5", 1, 7.5, 0.0),
        ("sextupole K2 = 600", "sextupole, k2 = 600", 2, 300.0, 0.0),
        ("skew quadrupole a1 = 1.5", "sad_mult, a1 = 1.5", 1, 0.0, 7.5),
        ("zero-strength quadrupole", "quadrupole, k1 = 0", 1, 0.0, 0.0),
    ]


    def edge(r: np.ndarray, m: int, b: float, a: float, side: int, printed: bool) -> np.ndarray:
        """Implicit hard-edge map of the generator f = (pₓ fˣ + pᵧ fʸ)/(1+δ) (Forest Eqs. 13.29-13.31).

        The scalar potential of the order-m multipole gives, at the entrance (side 1),
        (1+δ) f = −[U (x pₓ + y pᵧ) − r V B]/K with U + iV = (b + ia)(x + iy)^N, N = m + 1,
        r = (N+2)/N, K = 4(N+1) and B = x pᵧ − y pₓ; the exit negates f. The printed manual
        uses B = x pₓ − y pᵧ and z^f without z.
        """
        x, px, y, py, z, delta = r
        d = 1 + delta
        n = m + 1
        ratio, k = (n + 2) / n, 4 * (n + 1)
        w = complex(x, y)
        field = complex(b, a) * w**n
        u, v = field.real, field.imag
        grad = n * complex(b, a) * w ** (n - 1)
        # Cauchy-Riemann: U_x = V_y = Re G, V_x = -U_y = Im G with G = dW/dw.
        ux, vx = grad.real, grad.imag
        uy, vy = -vx, ux
        if printed:
            fx, fy = -(u - ratio * v) * x / k, -(u + ratio * v) * y / k
            jac = (
                -np.array(
                    [
                        [(ux - ratio * vx) * x + u - ratio * v, (uy - ratio * vy) * x],
                        [(ux + ratio * vx) * y, (uy + ratio * vy) * y + u + ratio * v],
                    ]
                )
                / k
            )
        else:
            fx, fy = -(u * x + ratio * v * y) / k, -(u * y - ratio * v * x) / k
            jac = (
                -np.array(
                    [
                        [ux * x + u + ratio * vx * y, uy * x + ratio * vy * y + ratio * v],
                        [ux * y - ratio * vx * x - ratio * v, uy * y + u - ratio * vy * x],
                    ]
                )
                / k
            )
        sign = 1 if side == 1 else -1
        f = sign * np.array([fx, fy])
        # p = (I - Jᵀ/(1+δ)) p^f, with J the (x, y) Jacobian of (fˣ, fʸ).
        pf = np.linalg.solve(np.eye(2) - sign * jac.T / d, [px, py])
        zf = (0.0 if printed else z) + pf @ f / d**2
        return np.array([x - f[0] / d, pf[0], y - f[1] / d, pf[1], zf, delta])


    def manual_terms() -> tuple[str, str]:
        text = (source() / "bmad/doc/fringe-fields.tex").read_text()
        section = text.split(r"\section{Magnetic Multipole Hard Edge Fringe Map}")[1]
        section = section.split(r"\section{", 1)[0]
        flat = re.sub(r"\s+|\\,", "", section)
        angular = re.search(r"\\frac\{m\+3\}\{m\+1\}(\(x[^)]*\))", flat)
        longitudinal = re.search(r"z\^f&=([^\\]*\\frac)", flat)
        if angular is None or longitudinal is None:
            raise RuntimeError("Manual section not recognized in this revision")
        return angular[1], longitudinal[1]


    def main() -> None:
        angular, longitudinal = manual_terms()
        print(f"manual generator angular term: observed={angular} expected=(xp_y-yp_x)")
        print(f"manual longitudinal update: observed=z^f={longitudinal}... expected=z^f=z+\\frac...")
        printed_angular = angular == "(xp_x-yp_y)"
        printed_z = longitudinal == r"\frac"
        if not printed_angular and angular != "(xp_y-yp_x)":
            raise RuntimeError(f"Unrecognized angular term {angular}")
        if not printed_z and longitudinal != r"z+\frac":
            raise RuntimeError(f"Unrecognized longitudinal update {longitudinal}")
        lattice = (
            "no_digested\nparameter[geometry] = open\nparameter[particle] = electron\n"
            "parameter[p0c] = 3e9\nparameter[no_end_marker] = T\n"
            + "".join(
                f"e{i}: {element}, l = 0.2, fringe_type = hard_edge_only\n"
                for i, (_, element, *_) in enumerate(CASES)
            )
            + "ln: line = ("
            + ", ".join(f"e{i}" for i in range(len(CASES)))
            + ")\nuse, ln\n"
        )
        log = fortran(
            PROGRAM, files={"lat.bmad": lattice}, stdin=" ".join(f"{v:.17g}" for v in START) + "\n"
        ).log
        edges = {}
        for line in log.splitlines():
            fields = line.split()
            if fields and fields[0] == "EDGE":
                edges[int(fields[1]) - 1, int(fields[2])] = np.array(fields[3:], dtype=float)
        if len(edges) != 2 * len(CASES):
            raise RuntimeError(f"Missing output:\n{log}")
        defect = False
        for i, (name, _, m, b, a) in enumerate(CASES):
            for side, face in ((1, "entrance"), (2, "exit")):
                bmad = edges[i, side]
                derived = edge(START, m, b, a, side, printed=False)
                manual = edge(START, m, b, a, side, printed_angular)
                if printed_z:
                    manual[4] = edge(START, m, b, a, side, printed=True)[4]
                if compare(
                    f"control {name} {face}: Bmad edge kick vs corrected-generator map, 6-vector",
                    bmad,
                    derived,
                    atol=1e-17,
                ):
                    raise RuntimeError("Bmad disagrees with the corrected generator")
                if b or a:
                    # Transverse shift in micrometres.
                    defect |= compare(
                        f"{name} {face}: x shift, um; map as printed vs Bmad",
                        (manual[0] - START[0]) * 1e6,
                        (bmad[0] - START[0]) * 1e6,
                        atol=1e-9,
                    )
                else:
                    defect |= compare(
                        f"{name} {face}: z after the fringe, m; map as printed vs Bmad",
                        manual[4],
                        bmad[4],
                        atol=1e-17,
                    )
        # dz^f/dz is 1 for a symplectic map; the printed update does not depend on z.
        step = np.array([0, 0, 0, 0, 1e-3, 0])
        _, _, m, b, a = CASES[0]
        printed_dz = (edge(START + step, m, b, a, 1, True)[4] - edge(START, m, b, a, 1, True)[4]) / 1e-3
        print(f"quadrupole entrance dz^f/dz of the printed map: observed={printed_dz} expected=1")
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |

