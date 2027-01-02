---
title: "DOC-15: The fast_orbit_feedback manual misdescribes include_rf_phase as a separate scalar loop"
hide:
  - toc
---

# DOC-15 — The fast_orbit_feedback manual misdescribes include_rf_phase as a separate scalar loop

| | |
|---|---|
| Code | [Elegant](../index.md) · Collective effects |
| Priority | P4 |
| Failure | Documentation or example mismatch |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [doc/elegant.tex:3862–3868](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3862-L3868)<br>[doc/elegant.tex:3606–3615](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3606-L3615)<br>[doc/elegant.tex:4008–4014](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L4008-L4014)<br>[src/fast_orbit_feedback.c:1493–1499](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/fast_orbit_feedback.c#L1493-L1499)<br>[src/fast_orbit_feedback.c:2354–2490](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/fast_orbit_feedback.c#L2354-L2490)<br>[src/fast_orbit_feedback.c:125–131](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/fast_orbit_feedback.c#L125-L131) |

The `fast_orbit_feedback` manual's parameter list says that `include_rf_phase` runs a fast scalar loop on the momentum offset projected from the orbit onto the dispersion, δ_est = Σxᵢηᵢ/Σηᵢ², and is not a response-matrix column. Elegant, as the manual's own RF-phase section says, adds a phase column to the fast horizontal response matrix, solves it jointly with the steering correctors and only reports δ_est. In a 22.40 m ring with one corrector and two monitors, the first phase command is −2.466°, as the joint solve predicts, while the parameter's scalar loop gives −0.2222°, 11.10 times less; enabling the phase also raises the first steering command from 3.359 to 119.0 µrad.

Run `python DOC-15.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: DOC-15.py"

    [Download DOC-15.py](DOC-15.py)

    ```python
    """DOC-15: The fast_orbit_feedback manual misdescribes include_rf_phase as a separate scalar loop

    The `fast_orbit_feedback` manual's parameter list says that `include_rf_phase` runs a fast scalar loop on the momentum offset projected from the orbit onto the dispersion, δ_est = Σxᵢηᵢ/Σηᵢ², and is not a response-matrix column. Elegant, as the manual's own RF-phase section says, adds a phase column to the fast horizontal response matrix, solves it jointly with the steering correctors and only reports δ_est. In a 22.40 m ring with one corrector and two monitors, the first phase command is −2.466°, as the joint solve predicts, while the parameter's scalar loop gives −0.2222°, 11.10 times less; enabling the phase also raises the first steering command from 3.359 to 119.0 µrad.

    Setup: `ELEGANT_SOURCE` set to a clone of rtsoliday/elegant; the script reads the manual's LaTeX
    source from it.

    The script reads the include_rf_phase paragraph and the RF-phase prose of the manual, then runs
    fast_orbit_feedback in a 22.4 m ring with two horizontal monitors, one corrector and an RFCA, with
    the RF phase off and on. From the exported steering response, the Twiss dispersion and the
    first-turn orbit recorded by WATCH elements at the monitors, it computes the singular values and
    first commands of the joint two-actuator solve and the phase command of the paragraph's scalar
    loop. The run with the phase off is the control.
    """

    import math
    import os
    import re
    import sys
    from pathlib import Path

    import numpy as np
    from _elegant import modes, run, verdict

    GAIN = 0.25  # steering_Kp and rf_phase_Kp
    PHASE_SCALE = -60_000.0  # rf_phase_response_scale, degrees per unit relative momentum offset
    CONDITIONING = 60_000.0  # frequency_response_scale, the column conditioning factor
    P0 = 1000.0  # m_e c
    FREQUENCY = 24 * 299_792_458 * P0 / math.hypot(P0, 1) / 22.4  # harmonic 24 of the revolution
    RTOL = 5e-12


    def manual():
        """(paragraph says scalar loop, its line, the matrix-column prose line) from doc/elegant.tex."""
        source = os.environ.get("ELEGANT_SOURCE")
        if not source:
            raise RuntimeError("Set ELEGANT_SOURCE to the elegant source checkout")
        text = (Path(source) / "doc/elegant.tex").read_text()
        start = text.index(r"\subsection{fast\_orbit\_feedback")
        end = text.index(r"\subsection", start + 1)
        section = text[start:end]
        item = re.search(
            r"(?m)^\\item \\verb\|include_rf_phase\|[^\n]*\n(?:(?!\\item)[^\n]*\n)*", section
        )
        if item is None:
            raise RuntimeError("The include_rf_phase parameter paragraph is missing")
        scalar = all(
            phrase in item[0]
            for phrase in (
                "a fast scalar loop",
                r"\delta_{\mathrm{est}}",
                "not a response-matrix column",
            )
        )
        line = text.count("\n", 0, start + item.start()) + 1
        prose = (
            text.count("\n", 0, start + section.index("RF-phase energy actuator (fast matrix column)"))
            + 1
        )
        return scalar, line, prose


    def lattice(watch):
        # Eight 2.8 m cells with 45-degree bends; zero-length WATCH elements beside the monitors
        # record the orbit they read.
        w1, w2 = (",W1", ",W2") if watch else ("", "")
        return (
            "F: QUAD,L=0.2,K1=1.7\nD: QUAD,L=0.2,K1=-1.7\nS: DRIF,L=0.3\n"
            f"B: SBEN,L=1.5,ANGLE={math.pi / 4!r}\nHC: HKICK,KICK=0\nBPM1: HMON\nBPM2: HMON\n"
            'W1: WATCH,MODE="centroid",FILENAME="bpm1.sdds"\nW2: WATCH,MODE="centroid",FILENAME="bpm2.sdds"\n'
            f"RF: RFCA,VOLT=500000,PHASE=180,FREQ={FREQUENCY!r}\n"
            "CELL: LINE=(F,S,B,S,D,S)\n"
            f"RING: LINE=(HC,F,S,B,BPM1{w1},S,D,S,CELL,F,BPM2{w2},S,B,S,D,S,5*CELL,RF)\n"
        )


    def feedback(mode, phase):
        watch = mode == "serial"  # Pelegant fails at feedback teardown with these WATCH elements
        commands = (
            "&global_settings echo_namelists=0 &end\n"
            f'&run_setup lattice="lattice.lte",use_beamline="RING",p_central={P0!r},default_order=1,'
            "random_number_seed=713 &end\n"
            "&run_control n_steps=2 &end\n"
            '&twiss_output filename="twiss.sdds",matched=1 &end\n'
            "&bunched_beam n_particles_per_bunch=16,emit_x=0,emit_y=0,sigma_dp=0,sigma_s=0,"
            "centroid[0]=1e-4,centroid[1]=2e-5 &end\n"
            "&fast_orbit_feedback passes_between_updates=1,fixed_length_matrix=1,"
            f"include_rf_phase={phase},rf_phase_response_scale={PHASE_SCALE!r},"
            f"frequency_response_scale={CONDITIONING!r},steering_Kp={GAIN!r},steering_Ki=0,"
            f'rf_phase_Kp={GAIN!r},response_output[0]="response.sdds",'
            'svd_value_output[0]="svd.sdds",output="fofb.sdds" &end\n'
        )
        outputs = ("twiss.sdds", "response.sdds", "svd.sdds", "fofb.sdds")
        if watch:
            outputs += ("bpm1.sdds", "bpm2.sdds")
        return run({"lattice.lte": lattice(watch), "run.ele": commands}, mode, outputs=outputs)


    def fmt(values):
        return "[" + ", ".join(f"{v:.12g}" for v in np.ravel(values)) + "]"


    def column(sdds, name):
        return np.asarray(sdds[0, name])


    def by_name(sdds, key, value, names=("BPM1", "BPM2")):
        table = dict(zip(column(sdds, key).tolist(), column(sdds, value).tolist(), strict=True))
        return np.array([table[n] for n in names])


    def close(label, observed, expected):
        if not np.allclose(observed, expected, rtol=RTOL, atol=5e-15):
            sys.exit(f"{label}: observed {observed}, expected {expected}; invalid comparison")


    scalar, line, prose = manual()
    print(
        f"manual doc/elegant.tex:{line}: include_rf_phase paragraph describes "
        f"{'a separate scalar loop on the projected momentum, not a matrix column' if scalar else 'a matrix column'}; "
        f"doc/elegant.tex:{prose}: RF-phase prose describes a fast matrix column"
    )
    orbit = None
    reproduced = scalar
    for mode in modes():
        for phase in (0, 1):
            out = feedback(mode, phase)
            if mode == "serial" and phase == 0:
                # First-turn orbit at the monitors, which the first feedback step reads.
                orbit = np.array([column(out[f"bpm{k}.sdds"], "Cx")[0] for k in (1, 2)])
                print(f"first-turn orbit at BPM1, BPM2: {fmt(orbit)} m")
            if orbit is None:
                raise RuntimeError("the serial run that records the orbit must come first")
            c = by_name(out["response.sdds"], "BPMName", "HC")  # m/rad, steering column
            eta = by_name(out["twiss.sdds"], "ElementName", "etax")  # m
            svd, fofb = out["svd.sdds"], out["fofb.sdds"]
            n_actuators = int(svd.par("NCorrectors").data[0])
            sigma = np.sort(column(svd, "SingularValue"))[::-1]
            step0 = {k: column(fofb, k)[0] for k in ("MaxCorrX", "xBpmRms")}
            close(f"{mode} phase={phase} xBpmRms", step0["xBpmRms"], math.sqrt(orbit @ orbit / 2))
            if not phase:
                # One steering column: singular value |c|, proportional kick -G c.x/|c|^2.
                close("phase off singular value", sigma, [np.linalg.norm(c)])
                close("phase off kick", step0["MaxCorrX"], abs(GAIN * (c @ orbit) / (c @ c)))
                print(
                    f"{mode} include_rf_phase=0 (control): actuators={n_actuators}, singular values="
                    f"{fmt(sigma)}, steering command={step0['MaxCorrX']:.12g} rad; "
                    f"expected 1 actuator, [|c|]=[{np.linalg.norm(c):.12g}]"
                )
                continue
            # Joint solve: the phase column p = eta/PHASE_SCALE (m/degree) beside c, conditioned by
            # CONDITIONING for the SVD; [c p](kick, phase) = -x by Cramer's rule, times the gain.
            p = eta / PHASE_SCALE
            gram = np.array(
                [[c @ c, CONDITIONING * (c @ p)], [CONDITIONING * (c @ p), CONDITIONING**2 * (p @ p)]]
            )
            joint_sigma = np.sqrt(np.sort(np.linalg.eigvalsh(gram))[::-1])
            det = c[0] * p[1] - c[1] * p[0]
            joint_kick = -GAIN * (orbit[0] * p[1] - orbit[1] * p[0]) / det
            joint_phase = -GAIN * (c[0] * orbit[1] - c[1] * orbit[0]) / det
            # The paragraph's scalar loop: delta_est = sum(x eta)/sum(eta^2), phase -G scale delta.
            delta = (orbit @ eta) / (eta @ eta)
            scalar_phase = -GAIN * PHASE_SCALE * delta
            observed = column(fofb, "DeltaPhase")[0]
            close(f"{mode} deltaEnergyEst", column(fofb, "deltaEnergyEst")[0], delta)
            close(f"{mode} kick", step0["MaxCorrX"], abs(joint_kick))
            print(
                f"{mode} include_rf_phase=1: actuators={n_actuators}, singular values={fmt(sigma)} "
                f"(joint matrix {fmt(joint_sigma)}); steering command={step0['MaxCorrX']:.12g} rad "
                f"(joint {abs(joint_kick):.12g}); DeltaPhase={observed:+.12g} deg, joint solve "
                f"{joint_phase:+.12g} deg, manual's scalar loop {scalar_phase:+.12g} deg "
                f"(delta_est={delta:+.12g})"
            )
            joint = n_actuators == 2 and np.allclose(sigma, joint_sigma, rtol=RTOL)
            joint &= math.isclose(observed, joint_phase, rel_tol=RTOL)
            reproduced &= joint and not math.isclose(observed, scalar_phase, rel_tol=0.1)
    print(f"comparison: rtol={RTOL:g}; the defect is the paragraph's model, not the program")
    verdict(reproduced)

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-11-28</span> | master (`5643c5b1344e`), source inspection |
| Confirmed | <span class="bb-nowrap">`gpt-6.2-sol`</span> | xhigh | <span class="bb-nowrap">2026-12-03</span> | master (`5643c5b1344e`), source with SDDS b756d7609e19, CPU, serial and 3-rank Pelegant |

