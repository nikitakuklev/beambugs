---
title: "TRK-74: Zero-length sol_quad with an unscaled b1 multipole returns NaN coordinates for a live particle"
hide:
  - toc
---

# TRK-74 — Zero-length sol_quad with an unscaled b1 multipole returns NaN coordinates for a live particle

| | |
|---|---|
| Code | [Bmad](../index.md) · Tracking, RF, fields and spin |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Source | [track_a_sol_quad, bmad/low_level/track_a_sol_quad.f90:46–57](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/track_a_sol_quad.f90#L46-L57)<br>[the body step, bmad/low_level/track_a_sol_quad.f90:82–90](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/track_a_sol_quad.f90#L82-L90)<br>[sol_quad_mat6_calc, bmad/low_level/sol_quad_mat6_calc.f90:64–86](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/sol_quad_mat6_calc.f90#L64-L86)<br>[track_a_quadrupole, bmad/low_level/track_a_quadrupole.f90:46–53](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/track_a_quadrupole.f90#L46-L53)<br>[symp_lie_bmad, bmad/low_level/symp_lie_bmad.f90:115–122](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/low_level/symp_lie_bmad.f90#L115-L122)<br>[sol_quad, bmad/doc/elements.tex:5193–5231](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/elements.tex#L5193-L5231)<br>[scale_multipoles = F, bmad/doc/attributes.tex:2076–2093](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/attributes.tex#L2076-L2093) |

A zero-length sol_quad with scale_multipoles = False and a normal quadrupole multipole b₁ should apply the thin quadrupole kick Δpₓ = −b₁x, Δpᵧ = b₁y, as the same b₁ does on a zero-length quadrupole. Native bmad_standard and linear tracking instead divide b₁ by the zero length and return NaN for x, pₓ, y, pᵧ and z, while the particle stays alive and no error flag is set; make_mat6 returns 30 NaN transfer-matrix entries the same way. For b₁ = 0.125 m⁻¹ at x = 3 mm and y = −4 mm, the expected kicks are −3.750×10⁻⁴ and −5.000×10⁻⁴. symp_lie_bmad and symp_lie_ptc tracking, a zero-length quadrupole and a positive-length sol_quad give the expected kick.

Run `python TRK-74.py` with [_bmad.py](../helpers/_bmad.py) in the same directory.

??? example "Reproducer: TRK-74.py"

    [Download TRK-74.py](TRK-74.py)

    ```python
    """TRK-74: Zero-length sol_quad with an unscaled b1 multipole returns NaN coordinates for a live particle

    A zero-length sol_quad with scale_multipoles = False and a normal quadrupole multipole b₁ should apply the thin quadrupole kick Δpₓ = −b₁x, Δpᵧ = b₁y, as the same b₁ does on a zero-length quadrupole. Native bmad_standard and linear tracking instead divide b₁ by the zero length and return NaN for x, pₓ, y, pᵧ and z, while the particle stays alive and no error flag is set; make_mat6 returns 30 NaN transfer-matrix entries the same way. For b₁ = 0.125 m⁻¹ at x = 3 mm and y = −4 mm, the expected kicks are −3.750×10⁻⁴ and −5.000×10⁻⁴. symp_lie_bmad and symp_lie_ptc tracking, a zero-length quadrupole and a positive-length sol_quad give the expected kick.

    Each case parses a one-element electron line at 1.7 GeV/c and calls track1 and make_mat6 in a fresh native process. The expected exit momenta and the transfer-matrix entries M₂₁ = −b₁, M₄₃ = +b₁ follow from the thin quadrupole field, since the zero-length solenoid and k₁ terms act over no length. The zero-length sol_quad runs with bmad_standard and linear tracking; symp_lie_bmad, a zero-length quadrupole and a 10 nm sol_quad, whose exact oscillator solution approaches the thin kick, are the controls.
    """

    from __future__ import annotations

    import math

    from _bmad import compare, fortran, verdict

    PROGRAM = r"""
    program trk74
    use bmad
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none
    type(lat_struct) :: lat
    type(coord_struct) :: start, finish, mapped
    logical :: err_track, err_map
    call bmad_parser('lat.bmad', lat, make_mats6=.false., err_flag=err_track)
    if (err_track) error stop 'parse failure'
    associate (ele => lat%ele(1))
      call init_coord(start, lat%particle_start%vec, ele, upstream_end$)
      ! Linear tracking consumes the element's transfer matrix, so build it first.
      if (ele%tracking_method == linear$) call make_mat6(ele, lat%param)
      call track1(start, ele, lat%param, finish, err_flag=err_track)
      write(*,'(a,2(1x,l1),6es26.17)') 'TRACK', err_track, finish%state == alive$, finish%vec
      call make_mat6(ele, lat%param, start, mapped, err_map)
      write(*,'(a,1x,l1,2es26.17,2i4)') 'MAP', err_map, ele%mat6(2,1), ele%mat6(4,3), &
        count(ieee_is_nan(ele%mat6)), count(ieee_is_nan(ele%vec0))
    end associate
    end program
    """

    P0C = 1.7e9
    X0, Y0 = 3e-3, -4e-3
    B1 = 0.125


    def track(element: str) -> dict[str, list]:
        lattice = f"""no_digested
    parameter[geometry] = open
    parameter[particle] = electron
    parameter[p0c] = {P0C}
    particle_start[x] = {X0}
    particle_start[y] = {Y0}
    e: {element}
    ln: line = (e)
    use, ln
    """
        log = fortran(PROGRAM, files={"lat.bmad": lattice}).log
        rows = {}
        for line in log.splitlines():
            fields = line.split()
            if fields and fields[0] in ("TRACK", "MAP"):
                rows[fields[0]] = fields[1:]
        if set(rows) != {"TRACK", "MAP"}:
            raise RuntimeError(f"Missing output:\n{log}")
        return rows


    def thin(length: float) -> tuple[list[float], list[float]]:
        # Body of length L with K = b1/L (ks = k1 = 0): x'' = -K x, y'' = +K y. Exit momenta and
        # M21, M43 from the exact oscillator solution; L -> 0 gives -b1 x, +b1 y and -b1, +b1.
        if length == 0:
            return [-B1 * X0, B1 * Y0], [-B1, B1]
        root = math.sqrt(B1 / length)
        phase = root * length
        px = -root * math.sin(phase) * X0
        py = root * math.sinh(phase) * Y0
        return [px, py], [-root * math.sin(phase), root * math.sinh(phase)]


    def main() -> None:
        sol_quad = f"sol_quad, ks = 0.6, k1 = -1.2, b1 = {B1}, scale_multipoles = F"
        cases = [
            ("zero-length sol_quad, bmad_standard", f"{sol_quad}, l = 0", 0.0, False),
            (
                "zero-length sol_quad, linear",
                f"{sol_quad}, l = 0, tracking_method = linear",
                0.0,
                False,
            ),
            (
                "control zero-length sol_quad, symp_lie_bmad",
                f"{sol_quad}, l = 0, tracking_method = symp_lie_bmad",
                0.0,
                True,
            ),
            (
                "control zero-length quadrupole, bmad_standard",
                f"quadrupole, l = 0, k1 = -1.2, b1 = {B1}, scale_multipoles = F",
                0.0,
                True,
            ),
            (
                "control 10 nm sol_quad, ks = k1 = 0, bmad_standard",
                f"sol_quad, l = 1e-8, b1 = {B1}, scale_multipoles = F",
                1e-8,
                True,
            ),
        ]
        defect = False
        for label, element, length, control in cases:
            rows = track(element)
            err, alive = (flag == "T" for flag in rows["TRACK"][:2])
            vec = [float(value) for value in rows["TRACK"][2:]]
            err_map = rows["MAP"][0] == "T"
            m21, m43 = (float(value) for value in rows["MAP"][1:3])
            nan_mat6, nan_vec0 = (int(value) for value in rows["MAP"][3:5])
            kick, matrix = thin(length)
            observed = [vec[1], vec[3], m21, m43]
            expected = kick + matrix
            nan_vec = [
                name for name, value in zip(("x", "px", "y", "py", "z", "pz"), vec) if math.isnan(value)
            ]
            print(
                f"{label}: track1 err_flag={err} alive={alive} NaN exit coordinates={nan_vec}; "
                f"make_mat6 err_flag={err_map}, NaN entries mat6={nan_mat6} vec0={nan_vec0}"
            )
            if all(math.isfinite(value) for value in observed):
                bad = compare(
                    f"{label} exit (px, py) and (M21, M43); thin b1 kick",
                    observed,
                    expected,
                    atol=1e-15,
                    rtol=1e-9,
                )
            else:
                print(
                    f"{label} exit (px, py) and (M21, M43); thin b1 kick: observed={observed} "
                    f"expected={expected} (nonfinite)"
                )
                bad = True
            bad |= err or err_map or not alive or nan_mat6 > 0 or nan_vec0 > 0
            if control and bad:
                raise RuntimeError(f"Control failed: {label}")
            # The defect claim is a silent NaN: a live particle without an error flag.
            defect |= not control and bad and alive and not err
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 20261128-0 (`bcef2af299ca`), source, GNU Fortran, double, OpenMP (1 thread), serial |

