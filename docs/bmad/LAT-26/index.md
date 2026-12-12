---
title: "LAT-26: A full-length one-lord slice loses its entrance aperture"
hide:
  - toc
---

# LAT-26 — A full-length one-lord slice loses its entrance aperture

| | |
|---|---|
| Code | [Bmad](../index.md) · Lattices, particles and I/O |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Source | [`makeup_super_slave1` aperture selection, bmad/modules/bookkeeper_mod.f90:1441–1455](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/modules/bookkeeper_mod.f90#L1441-L1455)<br>[`create_element_slice` contract, bmad/code/create_element_slice.f90:1–29](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/code/create_element_slice.f90#L1-L29) |

A temporary full-length slice with one lord and apertures at both ends keeps only the exit check. In a 1.2 m quadrupole, a particle starting at x = 2 mm outside a 1 mm aperture is lost by the original element but survives its slice, reaching x = 65.56 μm at the exit. The analytic quadrupole map confirms the exit position; preserving both physical ends requires the entrance loss to remain in force.

Run `python LAT-26.py` with [_bmad.py](../helpers/_bmad.py) and [_multipass_slicing.py](../helpers/_multipass_slicing.py) in the same directory.

??? example "Reproducer: LAT-26.py"

    [Download LAT-26.py](LAT-26.py)

    ```python
    """LAT-26: A full-length one-lord slice loses its entrance aperture

    A temporary full-length slice with one lord and apertures at both ends keeps only the exit check. In a 1.2 m quadrupole, a particle starting at x = 2 mm outside a 1 mm aperture is lost by the original element but survives its slice, reaching x = 65.56 μm at the exit. The analytic quadrupole map confirms the exit position; preserving both physical ends requires the entrance loss to remain in force.

    The script creates a full-length quadrupole slice and compares its aperture selection and particle survival with the original element. It checks the surviving body's horizontal orbit against an independent evaluation of the documented split-step quadrupole body.
    """

    import math

    from _bmad import compare, fortran, verdict
    from _multipass_slicing import HEADER, control, rows


    def quadrupole_body(x, px, k1, length):
        """bmad_standard quadrupole body at y = py = delta = 0, one step.

        charged-tracking.tex "Quadrupole Tracking" splits the exact Hamiltonian into
        H_par = px**2/2 + k1*x**2/2 and H_kin = 1 - sqrt(1 - px**2) - px**2/2 and composes
        H_kin(L/6) H_par(L/2) H_kin(2L/3) H_par(L/2) H_kin(L/6); track_a_quadrupole takes one
        step when the element has no multipoles or kicks.
        """
        k = math.sqrt(k1)

        def paraxial(x, px, s):
            # Exact H_par flow: a focusing rotation.
            c, sn = math.cos(k * s), math.sin(k * s)
            return c * x + sn * px / k, -k * sn * x + c * px

        def kinematic(x, px, s):
            # Exact H_kin flow: px is constant and x' = px*(1/sqrt(1 - px**2) - 1),
            # formed with expm1/log1p to keep its digits.
            return x + s * px * math.expm1(-0.5 * math.log1p(-(px**2))), px

        for flow, s in (
            (kinematic, length / 6),
            (paraxial, length / 2),
            (kinematic, 2 * length / 3),
            (paraxial, length / 2),
            (kinematic, length / 6),
        ):
            x, px = flow(x, px, s)
        return [x, px]


    PROGRAM = r"""program probe
    use bmad
    implicit none
    type(lat_struct), target :: lat
    type(ele_struct), pointer :: q
    type(ele_struct), target :: sliced, src, dst
    type(coord_struct) start, ending
    type(all_pointer_struct) ptr
    real(rp) v(6)
    logical err
    call bmad_parser('lat.bmad',lat,err_flag=err)
    if (err) stop 1
    q=>lat%ele(1)
    q%aperture_at=both_ends$
    q%value(x1_limit$)=0.001_rp; q%value(x2_limit$)=0.001_rp
    v=0; v(1)=0.002_rp; v(2)=-0.001_rp
    call init_coord(start,v,q,upstream_end$)
    call track1(start,q,lat%param,ending,err_flag=err)
    if (err) stop 2
    call row('original_lost', [real(merge(1,0,ending%state==lost_pos_x$),rp)])
    call create_element_slice(sliced,q,q%value(l$),0.0_rp,lat%param,.true.,.true.,err)
    if (err) stop 3
    call row('slice_setup', [real(sliced%n_lord,rp), sliced%value(l$), &
      sliced%value(x1_limit$), sliced%value(x2_limit$)])
    call row('slice_aperture', [real(merge(1,0,sliced%aperture_at==both_ends$),rp), &
                              real(merge(1,0,sliced%aperture_at==exit_end$),rp)])
    call track1(start,sliced,lat%param,ending,err_flag=err)
    if (err) stop 4
    call row('slice_alive', [real(merge(1,0,ending%state==alive$),rp)])
    call row('slice_orbit', ending%vec)
    call deallocate_ele_pointers(sliced)
    call deallocate_lat_pointers(lat)
    contains
    subroutine row(name,values)
    character(*) name
    real(rp) values(:)
    write(*,'(a,1x,a,100(1x,es25.16))') 'RESULT',name,values
    end subroutine
    end program
    """
    data = rows(
        fortran(
            PROGRAM,
            files={
                "lat.bmad": HEADER
                + "q: quadrupole,l=1.2,k1=0.7,fringe_type=none\nbl:line=(q)\nuse,bl\n"
            },
        ).log
    )
    control("original particle lost at entrance", data["original_lost"], [1])
    control(
        "slice [lord count, L (m), x limits (m)]",
        data["slice_setup"],
        [1, 1.2, 0.001, 0.001],
        atol=2e-16,
    )
    if data["slice_alive"] == [1]:
        # The kinematic terms move x by about 2.5e-9 m from the paraxial focusing map.
        control(
            "surviving body [x (m), px], split-step quadrupole map",
            data["slice_orbit"][:2],
            quadrupole_body(0.002, -0.001, 0.7, 1.2),
            atol=2e-16,
            rtol=2e-13,
        )
    defect = compare(
        "slice [both ends, exit only, alive], entrance aperture contract",
        data["slice_aperture"] + data["slice_alive"],
        [1, 0, 0],
        atol=0,
    )
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gemini-4-argon-high`</span> |  | <span class="bb-nowrap">2026-10-20</span> | 20261020-0 (`19b8afb46a40`), source, production, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-20</span> | 20261020-0 (`19b8afb46a40`), source, production, CPU, double, serial |

