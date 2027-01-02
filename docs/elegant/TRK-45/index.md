---
title: "TRK-45: Element division repeats a one-sided RFCA end-focus lens at every piece"
hide:
  - toc
---

# TRK-45 — Element division repeats a one-sided RFCA end-focus lens at every piece

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`copy_element`, mad_parse.c:567–568](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L567-L568)<br>[mad_parse.c:588–589](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L588-L589)<br>[mad_parse.c:594–597](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L594-L597)<br>[mad_parse.c:609–612](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L609-L612)<br>[`trackRfCavityWithWakes`, simple_rfca.c:1292–1296](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1292-L1296)<br>[simple_rfca.c:1350–1353](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1350-L1353)<br>[`rfcaLgTrackParticle`, rfcaLinearGain.h:157–162](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L157-L162)<br>[203–207](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/rfcaLinearGain.h#L203-L207)<br>[simple_rfca.c:1611–1616](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1611-L1616)<br>[1664–1668](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1664-L1668)<br>[compute_matrices.c:1927–1929](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L1927-L1929)<br>[`rf_cavity_matrix`, compute_matrices.c:3129–3134](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3129-L3134)<br>[elegant.c:1132–1133](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegant.c#L1132-L1133)<br>[`divide_elements` manual, elegant.tex:3182–3207](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3182-L3207)<br>[parameter table, track_data.c:608–609](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L608-L609)<br>[release notes, elegant.tex:13615–13617](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L13615-L13617) |

Dividing an RFCA with divide_elements while only END1_FOCUS or only END2_FOCUS is enabled copies that end lens to every piece, placing lenses at internal boundaries inside the uniform accelerating field. Subdividing a cavity preserves the undivided element's field, which focuses only at its physical end. For electrons entering a 0.7 m, 12 MV static-field cavity at 20 MeV/c split into four pieces, a parallel ray at x = 1 mm exits with entrance focusing at x = 0.4947 mm and slope x′ = −0.9116 mrad instead of 0.7651 mm and −0.2677 mrad. With exit focusing, x′ is 1.223 mrad instead of 0.2678 mrad. With both lenses or neither, the static-field result is unaffected.

Run `python TRK-45.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-45.py"

    [Download TRK-45.py](TRK-45.py)

    ```python
    """TRK-45: Element division repeats a one-sided RFCA end-focus lens at every piece

    Dividing an RFCA with divide_elements while only END1_FOCUS or only END2_FOCUS is enabled copies
    that end lens to every piece, placing lenses at internal boundaries inside the uniform accelerating
    field. Subdividing a cavity preserves the undivided element's field, which focuses only at its
    physical end. For electrons entering a 0.7 m, 12 MV static-field cavity at 20 MeV/c split into four
    pieces, a parallel ray at x = 1 mm exits with entrance focusing at x = 0.4947 mm and slope x′ =
    −0.9116 mrad instead of 0.7651 mm and −0.2677 mrad. With exit focusing, x′ is 1.223 mrad instead
    of 0.2678 mrad. With both lenses or neither, the static-field result is unaffected.

    The script tracks four electrons at 20 MeV/c through a 0.7 m, 12 MV RFCA with a static field
    (FREQ=0) and kick tracking, divided by divide_elements into two and four pieces of 16 kicks each.
    The expected result is the undivided cavity with the same total number of kicks, which has the
    identical kick sequence and only the physical end lenses; a Python model of Elegant's kick
    algorithm checks it independently, and the same model with the lens on every piece predicts the
    divided output. Divided cavities with no lens or with both lenses are the controls.
    """

    import numpy as np
    from _elegant import modes, particles, run, verdict

    ME_MEV = 0.51099906  # SDDS constants.h electron rest energy, as Elegant uses it
    LENGTH, VOLT = 0.7, 12e6  # m, V: a 17.14 MV/m gradient
    P_MEV = 20.0  # MeV/c, entrance momentum
    KICKS = 16  # RF kicks per divided piece
    X0 = np.array([1e-3, 5e-4, -5e-4, -1e-3])  # m; four particles so that Pelegant tracks them
    RTOL, ATOL = 2e-12, 1e-15  # rounding of the per-kick length and voltage


    def elegant(mode: str, pieces: int, end1: int, end2: int, divide: bool) -> np.ndarray:
        """Exit (x, x', p) of every particle, rows by particle ID.

        divide=True splits the cavity with divide_elements into `pieces` pieces of KICKS kicks each;
        divide=False tracks it undivided with pieces*KICKS kicks, the same kick sequence.
        """
        kicks = KICKS if divide else KICKS * pieces
        lattice = (
            f"R: RFCA,L={LENGTH!r},VOLT={VOLT!r},FREQ=0,PHASE=90,N_KICKS={kicks},"
            f"END1_FOCUS={end1},END2_FOCUS={end2}\n"
            "BL: LINE=(R)\n"
        )
        division = f"&divide_elements name=R, divisions={pieces} &end\n" if divide else ""
        commands = (
            division + "&run_setup lattice=lattice.lte, use_beamline=BL, "
            f"p_central_mev={P_MEV!r}, output=out.sdds &end\n"
            "&run_control &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        beam = {"x": X0, "p": np.full(len(X0), P_MEV / ME_MEV), "particleID": np.arange(1, 5)}
        result = run({"lattice.lte": lattice, "run.ele": commands}, mode, {"beam.sdds": beam})
        out = particles(result["out.sdds"])
        if len(out["x"]) != len(X0):
            raise SystemExit(f"{mode}: particles were lost")
        return np.column_stack([out["x"], out["xp"], out["p"]])


    def model(pieces: int, end1: int, end2: int, every_piece: bool, finite_beta: bool) -> np.ndarray:
        """Elegant's RFCA kick tracking at FREQ=0 (simple_rfca.c), in Python.

        Each kick of length l = L/(pieces*KICKS) is: entrance lens on the first kick of a piece,
        drift l/2, energy gain dgamma = VOLT/(pieces*KICKS mc^2) at constant transverse momentum
        (add_to_particle_energy), drift l/2, exit lens on the last kick of a piece. The lens law is
        x' -> x' - x/f with 1/f = dgamma/(2 gamma l) or the finite-beta dgamma/(2 beta^2 gamma l)
        at the entrance (gamma before the gain) and minus the same at the exit (gamma after it).
        every_piece=False applies the lenses only at the cavity's physical ends; every_piece=True
        applies them on every piece.
        """
        n = pieces * KICKS
        step, dgamma = LENGTH / n, VOLT / (1e6 * ME_MEV) / n

        def lens(g: float) -> float:
            return float(dgamma / (2 * g * step) / ((1 - 1 / g**2) if finite_beta else 1))

        rows = []
        for x in X0:
            xp, p = 0.0, P_MEV / ME_MEV
            for k in range(n):
                gamma = np.hypot(p, 1)
                first = k % KICKS == 0 if every_piece else k == 0
                last = k % KICKS == KICKS - 1 if every_piece else k == n - 1
                if end1 and first:
                    xp -= x * lens(gamma)
                x += xp * step / 2
                pz = p / np.sqrt(1 + xp**2)
                gamma1 = gamma + dgamma
                xp *= pz / np.sqrt(pz**2 + gamma1**2 - gamma**2)
                p = np.sqrt(gamma1**2 - 1)
                x += xp * step / 2
                if end2 and last:
                    xp += x * lens(gamma1)
            rows.append((x, xp, p))
        return np.array(rows)


    def close(a: np.ndarray, b: np.ndarray) -> bool:
        return bool(np.allclose(a[:, :2], b[:, :2], rtol=RTOL, atol=ATOL)) and bool(
            np.allclose(a[:, 2], b[:, 2], rtol=2e-14, atol=0)
        )


    defect = False
    for mode in modes():
        for divisions in (2, 4):
            for end1, end2, label in (
                (1, 0, "entrance only"),
                (0, 1, "exit only"),
                (1, 1, "both (control)"),
                (0, 0, "neither (control)"),
            ):
                divided = elegant(mode, divisions, end1, end2, divide=True)
                undivided = elegant(mode, divisions, end1, end2, divide=False)
                # Isolate lens placement from lens strength by accepting whichever law undivided
                # Elegant follows.
                law = next(
                    (b for b in (False, True) if close(undivided, model(divisions, end1, end2, False, b))),
                    None,
                )
                # The undivided cavity with the same kicks is the expected result; the Python model
                # with lenses only at the physical ends reproduces it.
                if law is None:
                    raise SystemExit(f"{mode} {label}: the kick model does not match undivided Elegant")
                repeated = model(divisions, end1, end2, True, law)
                print(
                    f"{mode} {label}, {divisions} pieces, x0=1 mm: observed x={divided[0, 0]:.12g} m "
                    f"x'={divided[0, 1]:.12g}; expected (undivided, same kicks) x={undivided[0, 0]:.12g}"
                    f" m x'={undivided[0, 1]:.12g}; lens-on-every-piece model x={repeated[0, 0]:.12g}"
                    f" m x'={repeated[0, 1]:.12g}"
                )
                if not close(divided, undivided) and not close(divided, repeated):
                    raise SystemExit(
                        f"{mode} {label}: divided output is neither the undivided cavity nor the lens-on-every-piece model"
                    )
                if end1 == end2:
                    # Static field, equal gradient: the copied exit lens of one piece and entrance lens
                    # of the next have equal and opposite strength at the same plane and cancel.
                    if not close(divided, undivided):
                        raise SystemExit(f"{mode} {label}: control fails")
                else:
                    defect |= not close(divided, undivided)
    print(
        f"controls: undivided Elegant equals the end-lens kick model within rtol {RTOL:g}; "
        "no-lens and both-lens divisions equal the undivided cavity"
    )
    verdict(defect)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-04</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-05</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, serial |

