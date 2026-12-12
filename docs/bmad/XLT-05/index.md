---
title: "XLT-05: Embedded steering kicks delete the host magnet on export"
hide:
  - toc
---

# XLT-05 — Embedded steering kicks delete the host magnet on export

| | |
|---|---|
| Code | [Bmad](../index.md) · Translators |
| Priority | P1 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-12 on Bmad release [20261128-0](https://github.com/bmad-sim/bmad-ecosystem/tree/20261128-0) (`bcef2af`) |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [`write_lattice_mad_format`, bmad/output/write_lattice_mad_format.f90:294–324](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/output/write_lattice_mad_format.f90#L294-L324)<br>[`write_lattice_elegant_format`, bmad/output/write_lattice_elegant_format.f90:288–316](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/output/write_lattice_elegant_format.f90#L288-L316)<br>[MAD:616](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/output/write_lattice_mad_format.f90#L616)<br>[Elegant:475](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/output/write_lattice_elegant_format.f90#L475)<br>[`init_attribute_name_array`, bmad/modules/attribute_mod.f90:762](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/modules/attribute_mod.f90#L762)<br>[`offset_particle`, bmad/code/offset_particle.f90:316–320](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/code/offset_particle.f90#L316-L320)<br>[bmad/doc/elements.tex:1890–1893](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/doc/elements.tex#L1890-L1893)<br>[lines 672–690](https://github.com/bmad-sim/bmad-ecosystem/blob/bcef2af299ca3e6287a4e32b9edcf1fbbf945f54/bmad/output/write_lattice_mad_format.f90#L672-L690) |

Exporting a quadrupole or another host element with embedded steering to MAD-X, MAD8 or Elegant replaces the host by two half-kickers around an identity matrix, deleting the host body and its length. A 1 m quadrupole with strength K₁ = 0.5 m⁻² and horizontal kick 0.1 mrad becomes zero length in MAD-X; its horizontal beta function stays at 10.00 m instead of the thick-lens 5.864 m. Unkicked exports and Bmad match the thick-lens result. Sextupoles, solenoids, cavities, monitors and wigglers are replaced in all three formats; a tilted electrostatic separator also loses its tilt and charge sign. Dedicated kickers, sad_mult elements and MAD-X sbends avoid this replacement.

Run `python XLT-05.py` with [_bmad.py](../helpers/_bmad.py) and [_translators.py](../helpers/_translators.py) in the same directory.

??? example "Reproducer: XLT-05.py"

    [Download XLT-05.py](XLT-05.py)

    ```python
    """XLT-05: Embedded steering kicks delete the host magnet on export

    Exporting a quadrupole or another host element with embedded steering to MAD-X, MAD8 or Elegant
    replaces the host by two half-kickers around an identity matrix, deleting the host body and its
    length. A 1 m quadrupole with strength K₁ = 0.5 m⁻² and horizontal kick 0.1 mrad becomes zero
    length in MAD-X; its horizontal beta function stays at 10.00 m instead of the thick-lens 5.864
    m. Unkicked exports and Bmad match the thick-lens result. Sextupoles, solenoids, cavities,
    monitors and wigglers are replaced in all three formats; a tilted electrostatic separator also
    loses its tilt and charge sign. Dedicated kickers, sad_mult elements and MAD-X sbends avoid this
    replacement.

    The script exports with bmad_to_mad_sad_elegant a 1 m quadrupole with K₁ = 0.5 m⁻² and
    hkick = 0.1 mrad, and the same quadrupole without the kick as the control. It runs MAD-X TWISS
    on both exports and compares the length and the exit β_x with the thick-lens transfer matrix.
    Bmad's own exit β_x is checked against the Jacobian of its documented split-step quadrupole
    body along the kicked orbit. It then exports eleven element classes carrying a vertical kick
    and reads which element class each MAD-X, MAD8 and Elegant file gives them, and tracks a
    tilted elseparator in MAD-X and in Bmad against the rotated, charge-signed kick.
    """

    import numpy as np
    from _bmad import compare, verdict
    from _translators import element_type, export, lattice, madx, madx_track, numbers, tao

    P0C = 3e9  # eV/c, electrons
    K1, LENGTH, BETA0 = 0.5, 1.0, 10.0

    # Thick quadrupole, initial beta_x = 10 m, alpha_x = 0: beta_x = M11^2 beta0 + M12^2 / beta0.
    root = np.sqrt(K1)
    m11, m12 = np.cos(root * LENGTH), np.sin(root * LENGTH) / root
    BETA_X = m11**2 * BETA0 + m12**2 / BETA0


    def body_beta(kick: float, n_step: int) -> float:
        """Exit beta_x of the Jacobian of Bmad's quadrupole body along the orbit from the axis.

        charged-tracking.tex "Quadrupole Tracking": each of n_step steps of length ds applies
        H_kin(ds/6) H_par(ds/2) H_kin(2ds/3) H_par(ds/2) H_kin(ds/6). track_a_quadrupole applies
        an embedded kick as kick/(2 n_step) at both ends and kick/n_step between steps.
        """
        ds = LENGTH / n_step
        # Exact paraxial flow at delta = 0: the focusing rotation over ds/2.
        c, s = np.cos(root * ds / 2), np.sin(root * ds / 2)
        rotation = np.array([[c, s / root], [-root * s, c]])

        def kinematic(orbit, jacobian, step):
            # Exact H_kin flow at y = py = delta = 0, ps = sqrt(1 - px^2): x += step px (1/ps - 1),
            # dx/dpx = step (1/ps - 1 + px^2/ps^3). 1/ps - 1 = expm1(-log1p(-px^2)/2) keeps its digits.
            px = orbit[1]
            g = np.expm1(-0.5 * np.log1p(-(px**2)))
            drift = np.array([[1, step * (g + px**2 * (1 + g) ** 3)], [0, 1]])
            return orbit + [step * px * g, 0], drift @ jacobian

        # The kicks are constant, so the Jacobian is the product of the body step Jacobians; the
        # exit half kick does not enter it. The Jacobian is even in px, so the kick sign drops out.
        orbit, jacobian = np.zeros(2), np.eye(2)
        for i in range(n_step):
            orbit = orbit + [0, kick / n_step / (2 if i == 0 else 1)]
            orbit, jacobian = kinematic(orbit, jacobian, ds / 6)
            orbit, jacobian = rotation @ orbit, rotation @ jacobian
            orbit, jacobian = kinematic(orbit, jacobian, 2 * ds / 3)
            orbit, jacobian = rotation @ orbit, rotation @ jacobian
            orbit, jacobian = kinematic(orbit, jacobian, ds / 6)
        return jacobian[0, 0] ** 2 * BETA0 + jacobian[0, 1] ** 2 / BETA0


    defect = False
    for kick in (0.0, 1e-4):
        lat = lattice(f"q: quadrupole, l = {LENGTH}, k1 = {K1}, hkick = {kick}", "q", p0c=P0C)
        out = tao(lat, ["pipe ele:twiss 1", "pipe ele:gen_attribs 1"])
        bmad_beta = numbers(out["pipe ele:twiss 1"], ["beta_a"])[0]
        # Tao's twiss uses the Jacobian on the orbit tracked from the axis. track_a_quadrupole takes
        # nint(L/ds_step) steps when the kick is present and one without. Off axis H_kin, fourth
        # order in px, adds an orbit-dependent term: 0.1 mrad shifts beta_x by -2.3e-8 m from the
        # thick-lens value. On axis the Jacobian is the paraxial map, the thick-lens matrix.
        ds_step = numbers(out["pipe ele:gen_attribs 1"], ["DS_STEP"])[0]
        n_step = max(round(LENGTH / ds_step), 1) if kick else 1
        with madx(export(lat, "madx")) as mad:
            twiss = mad.twiss(beta0="initial")
            observed = [twiss.s[-1], twiss.betx[-1]]
        label = f"hkick={kick:g}: MAD-X length (m), beta_x (m), expected thick-lens matrix"
        if kick == 0:
            if compare(label, observed, [LENGTH, BETA_X], atol=1e-12):
                raise SystemExit("The unkicked export disagrees with the matrix: comparison not valid.")
        else:
            defect |= compare(label, observed, [LENGTH, BETA_X], atol=1e-12)
        label = f"hkick={kick:g}: Bmad beta_x (m), expected {n_step}-step body Jacobian on its orbit"
        if compare(label, bmad_beta, body_beta(kick, n_step), atol=1e-12):
            raise SystemExit("Bmad disagrees with its quadrupole body: comparison not valid.")

    # Element classes with HKICK/VKICK; each carries vkick = 10 urad, the elseparator its own kicks.
    hosts = {
        "SX": "sextupole, l = 0.2, k2 = 1",
        "OC": "octupole, l = 0.2, k3 = 1",
        "SO": "solenoid, l = 0.3, ks = 0.1",
        "SQ": "sol_quad, l = 0.3, ks = 0.1, k1 = 0.2",
        "RF": "rfcavity, l = 0.4, voltage = 1e5, rf_frequency = 5e8",
        "LC": "lcavity, l = 0.4, voltage = 1e5, rf_frequency = 5e8",
        "MO": "monitor, l = 0.1",
        "INS": "instrument, l = 0.1",
        "TM": "thick_multipole, l = 0.2, b2 = 0.1",
        "WG": "wiggler, l = 1, b_max = 0.1, n_period = 4",
        "ES": "elseparator, l = 1, hkick = 1e-3, vkick = 4e-4, tilt = 0.5",
    }
    body = "\n".join(f"{n}: {d}" + ("" if n == "ES" else ", vkick = 1e-5") for n, d in hosts.items())
    sweep = lattice(body, ", ".join(hosts), p0c=P0C)
    for fmt in ("madx", "mad8", "elegant"):
        text = export(sweep, fmt)
        classes = {name: element_type(text, fmt, name) for name in hosts}
        print(f"{fmt}: element class written for each kicked host: {classes}")
        # A matrix representation can preserve a host's map. The class inventory records the
        # breadth of the current output; the independent optics/kick checks determine the verdict.
        # The control quadrupole without a kick is written as a quadrupole.
        plain = export(lattice("q: quadrupole, l = 1, k1 = 0.5", "q", p0c=P0C), fmt)
        if element_type(plain, fmt, "Q") not in ("quadrupole", "quad", "kquad"):
            raise SystemExit(f"{fmt}: the unkicked quadrupole is not written as a quadrupole.")

    # Tilted elseparator, electrons. Bmad applies HKICK/VKICK for a positive charge in the element
    # frame rotated by TILT: kick = -R(tilt) (hkick, vkick) for an electron.
    hk, vk, tilt = 1e-3, 4e-4, 0.5
    expected = -np.array([hk * np.cos(tilt) - vk * np.sin(tilt), hk * np.sin(tilt) + vk * np.cos(tilt)])
    sep = lattice(f"es: {hosts['ES']}", "es", p0c=P0C)
    bmad_kick = numbers(tao(sep, ["pipe ele:orbit 1"])["pipe ele:orbit 1"], ["px", "py"])
    if compare(
        "elseparator: Bmad (px, py), expected -R(tilt)(hkick, vkick)",
        bmad_kick,
        expected,
        atol=0,
        rtol=1e-6,
    ):
        raise SystemExit("Bmad disagrees with the rotated kick: comparison not valid.")
    with madx(export(sep, "madx")) as mad:
        end = madx_track(mad, [0, 0, 0, 0, 0, 0])
    defect |= compare(
        "elseparator: MAD-X (px, py) of the export, expected -R(tilt)(hkick, vkick)",
        end[[1, 3]],
        expected,
        atol=0,
        rtol=1e-6,
    )
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-21</span> | 20261020-0 (`19b8afb46a40`), source, production, CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-10-21</span> | 20261020-0 (`19b8afb46a40`), source, production, CPU, double, serial |

