---
title: "OPT-42: Coupling integral adds sextupole vertical-offset and orbit feed-down with the sign opposite to tilted quadrupoles and J1"
hide:
  - toc
---

# OPT-42 — Coupling integral adds sextupole vertical-offset and orbit feed-down with the sign opposite to tilted quadrupoles and J1

| | |
|---|---|
| Code | [Elegant](../index.md) · Optics |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [src/twiss.cc:868–902](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L868-L902)<br>[889–895](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/twiss.cc#L889-L895)<br>[src/compute_matrices.c:685–689](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L685-L689)<br>[795–809](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L795-L809)<br>[src/tilt_matrices.c:55–73](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/tilt_matrices.c#L55-L73)<br>[src/multipole.c:996–1000](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L996-L1000)<br>[1648–1660](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1648-L1660)<br>[doc/elegant.tex:8552–8555](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L8552-L8555) |

In `twiss_output`, the linear coupling integral (|κ|, `couplingIntegral`) enters sextupole vertical-offset and orbit feed-down as `K₂L(y − DY)` for `SEXT`, `KSEXT` and second-order `MULT`, where `y` is the vertical orbit and `DY` is the vertical offset. Transfer matrices and tracking give the same skew kick sign for positive `K₁ sin(2·TILT)`, `J₁` and `K₂(DY − y)`, so feed-down enters opposite to tilted quadrupoles and `J₁`. In an eight-cell FODO ring (tune split 0.004595), tracked eigen-tunes give |κ| = 4.562×10⁻³ for constructive `J₁` and `+DY` (1.048×10⁻⁵ for cancelling `−DY`), whereas Elegant reports 8.140×10⁻⁸ (4.562×10⁻³). Tilted quadrupoles with `SEXT`, `KSEXT` or `MULT` offsets and a 0.4802 mm vertical orbit with `J₁` reverse interference likewise; single-source magnitudes are unaffected.

Run `python OPT-42.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: OPT-42.py"

    [Download OPT-42.py](OPT-42.py)

    ```python
    """OPT-42: Coupling integral adds sextupole vertical-offset and orbit feed-down with the sign opposite to tilted quadrupoles and J1

    In `twiss_output`, the linear coupling integral (|κ|, `couplingIntegral`) enters sextupole vertical-offset and orbit feed-down as `K₂L(y − DY)` for `SEXT`, `KSEXT` and second-order `MULT`, where `y` is the vertical orbit and `DY` is the vertical offset. Transfer matrices and tracking give the same skew kick sign for positive `K₁ sin(2·TILT)`, `J₁` and `K₂(DY − y)`, so feed-down enters opposite to tilted quadrupoles and `J₁`. In an eight-cell FODO ring (tune split 0.004595), tracked eigen-tunes give |κ| = 4.562×10⁻³ for constructive `J₁` and `+DY` (1.048×10⁻⁵ for cancelling `−DY`), whereas Elegant reports 8.140×10⁻⁸ (4.562×10⁻³). Tilted quadrupoles with `SEXT`, `KSEXT` or `MULT` offsets and a 0.4802 mm vertical orbit with `J₁` reverse interference likewise; single-source magnitudes are unaffected.

    Build an eight-cell FODO ring tuned near the difference resonance and measure the true coupling strength from the symplectic eigen-tunes of the one-turn 4x4 matrix built by central finite differences of tracked particles around the closed orbit. Compare `twiss_output`'s `couplingIntegral` against the tracked coupling for single-source controls and interfering pairs combining tilted quadrupoles or sextupole J1 with SEXT, KSEXT and MULT vertical offsets DY and a closed-orbit vertical offset y.
    """

    from __future__ import annotations

    import numpy as np
    from _elegant import modes, particles, run, verdict


    def make_lattice(insert: str, *, vkick: float = 0.0) -> str:
        return f"""\
    QF: QUAD, L=0.25, K1=1.225
    QD: QUAD, L=0.25, K1=-1.223
    D1: DRIF, L=0.75
    D2: DRIF, L=0.75
    VK: VKICK, L=0.0, KICK={vkick:.16e}
    {insert}
    CELL: LINE=(QF, D1, QD, D2)
    RING: LINE=(VK, CELL, TEST, 7*CELL)
    """


    def run_twiss_and_track(
        mode: str,
        insert: str,
        *,
        vkick: float = 0.0,
        use_closed_orbit: bool = True,
    ) -> tuple[float, float, float, float, float]:
        """Return (couplingIntegral, nux, nuy, y_mid_test, tracked_kappa)."""
        co_block = (
            '&closed_orbit output="clo.sdds", closed_orbit_iterations=50, '
            'closed_orbit_accuracy=1e-14 &end\n'
            if use_closed_orbit
            else ""
        )
        lte = make_lattice(insert, vkick=vkick)
        ele_tw = f"""\
    &run_setup lattice="line.lte", use_beamline=RING, p_central=3000, default_order=2 &end
    &run_control n_steps=1 &end
    {co_block}&twiss_output filename="twiss.sdds", matched=1, concat_order=2, output_at_each_step=1 &end
    &bunched_beam n_particles_per_bunch=3 &end
    &track &end
    """
        outputs = ("twiss.sdds", "clo.sdds") if use_closed_orbit else ("twiss.sdds",)
        res_tw = run({"line.lte": lte, "run.ele": ele_tw}, mode=mode, outputs=outputs)
        tw = res_tw["twiss.sdds"]
        params = {p.name: float(p.data[0]) for p in tw.parameters if isinstance(p.data[0], (int, float, np.number))}
        c_int = params["couplingIntegral"]
        nux = params["nux"]
        nuy = params["nuy"]

        # Reference closed orbit at ring start (from closed_orbit output or zero).
        z0 = np.zeros(4)
        y_mid = 0.0
        if use_closed_orbit:
            clo = res_tw["clo.sdds"]
            c_names = np.asarray(clo[0, "ElementName"])
            cx = np.asarray(clo[0, "x"])
            cxp = np.asarray(clo[0, "xp"])
            cy = np.asarray(clo[0, "y"])
            cyp = np.asarray(clo[0, "yp"])
            z0 = np.array([cx[0], cxp[0], cy[0], cyp[0]], dtype=float)
            matches = np.flatnonzero(c_names == "S")
            if len(matches) == 1:
                idx = int(matches[0])
                y_mid = 0.5 * float(cy[idx - 1] + cy[idx])

        # Build the exact 4x4 one-turn matrix around z0 by central differences of tracked particles.
        eps = 1e-6
        coords = np.tile(z0, (9, 1))
        for i in range(4):
            coords[1 + 2 * i, i] += eps
            coords[2 + 2 * i, i] -= eps
        beam = {
            "x": coords[:, 0],
            "xp": coords[:, 1],
            "y": coords[:, 2],
            "yp": coords[:, 3],
            "t": np.zeros(9),
            "p": np.full(9, 3000.0),
            "particleID": np.arange(1, 10),
        }
        ele_trk = """\
    &run_setup lattice="line.lte", use_beamline=RING, p_central=3000, default_order=2, output="out.sdds" &end
    &run_control n_steps=1, n_passes=1 &end
    &sdds_beam input="in.sdds" &end
    &track &end
    """
        res_trk = run(
            {"line.lte": lte, "run.ele": ele_trk},
            mode=mode,
            beams={"in.sdds": beam},
            outputs=("out.sdds",),
        )
        out = particles(res_trk["out.sdds"])
        if len(out["p"]) != 9:
            raise RuntimeError("Unexpected particle loss in 4x4 finite-difference tracking")
        z_out = np.column_stack([out["x"], out["xp"], out["y"], out["yp"]])
        # Verify z0 is indeed a closed orbit to tight accuracy.
        if np.max(np.abs(z_out[0] - z0)) > 1e-11:
            raise RuntimeError(f"Starting point is not closed orbit: residual={np.max(np.abs(z_out[0] - z0))}")
        m4 = np.zeros((4, 4))
        for i in range(4):
            m4[:, i] = (z_out[1 + 2 * i] - z_out[2 + 2 * i]) / (2.0 * eps)

        # Extract fractional eigen-tunes from the symplectic 4x4 one-turn matrix.
        eigvals = np.linalg.eigvals(m4)
        if np.max(np.abs(np.abs(eigvals) - 1.0)) > 1e-8:
            raise RuntimeError(f"Non-unit eigenvalues in tracked 4x4 matrix: {np.abs(eigvals)}")
        pos_tunes = sorted(float(np.angle(ev) / (2.0 * np.pi)) for ev in eigvals if ev.imag > 0)
        if len(pos_tunes) != 2:
            raise RuntimeError(f"Expected 2 conjugate eigenvalue pairs, got {pos_tunes}")
        dnu_eig = pos_tunes[1] - pos_tunes[0]
        delta_unc = abs((nux % 1.0) - (nuy % 1.0))
        # Weak difference-resonance eigen-tune splitting: dnu_eig^2 = delta_unc^2 + |kappa|^2.
        kappa_trk = float(np.sqrt(max(dnu_eig**2 - delta_unc**2, 0.0)))
        return c_int, nux, nuy, y_mid, kappa_trk


    def main() -> None:
        defect = False
        k2 = 100.0
        dy = 5e-4  # K2 * DY = 0.05 m^-2 -> K2 * L * DY = 0.002 m^-1 for L = 0.04 m
        j1 = k2 * dy  # 0.05 m^-2 -> same skew sign as +DY
        # Pure skew quadrupole (TILT = pi/4 -> cos(2*tilt) = 0, sin(2*tilt) = 1) with identical
        # integrated skew strength K1 * L * sin(2*tilt) = 0.002 m^-1 and zero normal-quad tune shift.
        tilt_skew = 0.25 * np.pi

        for mode in modes():
            # Uncoupled baseline check.
            c0, nux0, nuy0, _, k0 = run_twiss_and_track(mode, "S: DRIF, L=0.04\nTEST: LINE=(S)")
            if c0 > 1e-12 or k0 > 1e-7:
                raise RuntimeError(f"Uncoupled baseline nonzero: c={c0}, k_trk={k0}")
            print(
                f"{mode} uncoupled baseline: nux={nux0:.6f}, nuy={nuy0:.6f}, "
                f"Delta={nux0 - nuy0:.6f}, couplingIntegral={c0:.3e}, tracked |kappa|={k0:.3e}"
            )

            # Single-source controls: KSEXT +DY, KSEXT +J1, tilted QUAD.
            single_cases = [
                ("KSEXT +DY alone (control)", f"S: KSEXT, L=0.04, K2={k2}, DY={dy}, N_SLICES=16\nTEST: LINE=(S)"),
                ("KSEXT +J1 alone (control)", f"S: KSEXT, L=0.04, J1={j1}, N_SLICES=16\nTEST: LINE=(S)"),
                ("tilted QUAD alone (control)", f"Q: QUAD, L=0.04, K1=0.05, TILT={tilt_skew:.16e}\nTEST: LINE=(Q)"),
            ]
            for label, insert in single_cases:
                c_int, _, _, _, k_trk = run_twiss_and_track(mode, insert)
                if abs(c_int - k_trk) / max(k_trk, 1e-12) > 0.01:
                    raise RuntimeError(f"Single-source control failed for {label}: obs={c_int}, trk={k_trk}")
                print(f"{mode} {label:32s}: couplingIntegral={c_int:.6e}, tracked |kappa|={k_trk:.6e}")

            # Interfering pairs: constructive (+DY) and destructive (-DY) with J1 and tilted QUAD.
            pair_cases = [
                (
                    "KSEXT +J1 and +DY (constructive)",
                    f"S: KSEXT, L=0.04, K2={k2}, J1={j1}, DY={dy}, N_SLICES=16\nTEST: LINE=(S)",
                    True,
                ),
                (
                    "KSEXT +J1 and -DY (cancels)",
                    f"S: KSEXT, L=0.04, K2={k2}, J1={j1}, DY={-dy}, N_SLICES=16\nTEST: LINE=(S)",
                    False,
                ),
                (
                    "tilted QUAD and KSEXT +DY",
                    (
                        f"Q: QUAD, L=0.02, K1=0.1, TILT={tilt_skew:.16e}\n"
                        f"S: KSEXT, L=0.02, K2={2 * k2}, DY={dy}, N_SLICES=16\nTEST: LINE=(Q, S)"
                    ),
                    True,
                ),
                (
                    "tilted QUAD and KSEXT -DY",
                    (
                        f"Q: QUAD, L=0.02, K1=0.1, TILT={tilt_skew:.16e}\n"
                        f"S: KSEXT, L=0.02, K2={2 * k2}, DY={-dy}, N_SLICES=16\nTEST: LINE=(Q, S)"
                    ),
                    False,
                ),
                (
                    "tilted QUAD and SEXT +DY",
                    (
                        f"Q: QUAD, L=0.02, K1=0.1, TILT={tilt_skew:.16e}\n"
                        f"S: SEXT, L=0.02, K2={2 * k2}, DY={dy}\nTEST: LINE=(Q, S)"
                    ),
                    True,
                ),
                (
                    "tilted QUAD and SEXT -DY",
                    (
                        f"Q: QUAD, L=0.02, K1=0.1, TILT={tilt_skew:.16e}\n"
                        f"S: SEXT, L=0.02, K2={2 * k2}, DY={-dy}\nTEST: LINE=(Q, S)"
                    ),
                    False,
                ),
                (
                    "tilted QUAD and MULT(O2) +DY",
                    (
                        f"Q: QUAD, L=0.02, K1=0.1, TILT={tilt_skew:.16e}\n"
                        f"S: MULT, L=0.02, ORDER=2, KNL={2 * k2 * 0.02}, DY={dy}, N_SLICES=16\nTEST: LINE=(Q, S)"
                    ),
                    True,
                ),
                (
                    "tilted QUAD and MULT(O2) -DY",
                    (
                        f"Q: QUAD, L=0.02, K1=0.1, TILT={tilt_skew:.16e}\n"
                        f"S: MULT, L=0.02, ORDER=2, KNL={2 * k2 * 0.02}, DY={-dy}, N_SLICES=16\nTEST: LINE=(Q, S)"
                    ),
                    False,
                ),
            ]
            for label, insert, constructive in pair_cases:
                c_int, _, _, _, k_trk = run_twiss_and_track(mode, insert)
                if constructive and k_trk < 4e-3:
                    raise RuntimeError(f"Expected constructive tracked coupling for {label}, got {k_trk}")
                if not constructive and k_trk > 1e-4:
                    raise RuntimeError(f"Expected cancelling tracked coupling for {label}, got {k_trk}")
                if abs(c_int - k_trk) > 2e-3:
                    defect = True
                print(
                    f"{mode} {label:32s}: couplingIntegral={c_int:.6e}, "
                    f"tracked |kappa|={k_trk:.6e} (eigen-tunes of 4x4 tracked map)"
                )

            # Vertical closed-orbit feed-down: VKICK drives y_co at a centered KSEXT.
            # Effective skew gradient is J1 + K2*(0 - y_co) = J1 - K2*y_co.
            vk = 2.0e-4
            _, _, _, y_co, _ = run_twiss_and_track(
                mode,
                f"S: KSEXT, L=0.04, K2={k2}, N_SLICES=16\nTEST: LINE=(S)",
                vkick=vk,
                use_closed_orbit=True,
            )
            j1_match = k2 * y_co  # J1 = +K2*y_co cancels the vertical-orbit feed-down.
            for label, j1_val, constructive in (
                ("KSEXT y_co and +J1 (cancels)", j1_match, False),
                ("KSEXT y_co and -J1 (constructive)", -j1_match, True),
            ):
                c_int, _, _, y_mid, k_trk = run_twiss_and_track(
                    mode,
                    f"S: KSEXT, L=0.04, K2={k2}, J1={j1_val:.16e}, N_SLICES=16\nTEST: LINE=(S)",
                    vkick=vk,
                    use_closed_orbit=True,
                )
                if constructive and k_trk < 2e-3:
                    raise RuntimeError(f"Expected constructive orbit coupling for {label}, got {k_trk}")
                if not constructive and k_trk > 1e-4:
                    raise RuntimeError(f"Expected cancelling orbit coupling for {label}, got {k_trk}")
                if abs(c_int - k_trk) > 2e-3:
                    defect = True
                print(
                    f"{mode} {label:32s}: y={y_mid:.4e} m, couplingIntegral={c_int:.6e}, "
                    f"tracked |kappa|={k_trk:.6e} (eigen-tunes of 4x4 tracked map)"
                )
        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

