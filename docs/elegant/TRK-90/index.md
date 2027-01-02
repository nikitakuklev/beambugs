---
title: "TRK-90: Dividing an RFCA changes its energy gain for standing-wave cavities and for cavities with a shared PHASE_REFERENCE"
hide:
  - toc
---

# TRK-90 — Dividing an RFCA changes its energy gain for standing-wave cavities and for cavities with a shared PHASE_REFERENCE

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [`copy_element` RFCA division, src/mad_parse.c:588–598](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L588-L598)<br>[fiducial and shared-reference setup, src/simple_rfca.c:1017–1085](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1017-L1085)<br>[center phase shift, src/simple_rfca.c:1105–1123](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/simple_rfca.c#L1105-L1123)<br>[`rf_cavity_matrix` slip and gain, src/compute_matrices.c:3084–3103](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/compute_matrices.c#L3084-L3103)<br>[`divide_elements` contract, doc/elegant.tex:3194–3209](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3194-L3209)<br>[RFCA phase and transit-time factor, doc/rfca.tex:185–204](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L185-L204)<br>[kick phase convention, doc/rfca.tex:248–257](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/rfca.tex#L248-L257) |

Splitting an `RFCA` into `N` pieces with `divide_elements` or `element_divisions` divides only length `L` and `VOLT`, phasing each piece independently without intra-cavity offset. For a 1.000 GeV/c electron in a 1.300 GHz half-wavelength crest standing-wave cell, the whole-cavity gain-to-voltage ratio `2/π = 0.6366` rises to `0.9003`, `0.9549` and `0.9745` at `N = 2, 3, 4` (`sinc(π/(2N))`, matching kick tracking and `twiss_output`), and drops to `0.4502` and `0.2436` at `N = 2, 4` with `PHASE_REFERENCE = 5`. For a 1.000 m, 2.856 GHz crest traveling-wave cavity with `PHASE_REFERENCE = 5`, gain-to-voltage drops from `1.000` to `0.5417`, `0.2860` and `0.2402` at `N = 2, 3, 4`. An unshared traveling-wave `RFCA` stays at `1.000`.

Run `python TRK-90.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-90.py"

    [Download TRK-90.py](TRK-90.py)

    ```python
    """TRK-90: Dividing an RFCA changes its energy gain for standing-wave cavities and for cavities with a shared PHASE_REFERENCE

    Splitting an `RFCA` into `N` pieces with `divide_elements` or `element_divisions` divides only length `L` and `VOLT`, phasing each piece independently without intra-cavity offset. For a 1.000 GeV/c electron in a 1.300 GHz half-wavelength crest standing-wave cell, the whole-cavity gain-to-voltage ratio `2/π = 0.6366` rises to `0.9003`, `0.9549` and `0.9745` at `N = 2, 3, 4` (`sinc(π/(2N))`, matching kick tracking and `twiss_output`), and drops to `0.4502` and `0.2436` at `N = 2, 4` with `PHASE_REFERENCE = 5`. For a 1.000 m, 2.856 GHz crest traveling-wave cavity with `PHASE_REFERENCE = 5`, gain-to-voltage drops from `1.000` to `0.5417`, `0.2860` and `0.2402` at `N = 2, 3, 4`. An unshared traveling-wave `RFCA` stays at `1.000`.

    The script tracks six 1 GeV/c electrons through a 1 MV crest RFCA split into 1, 2, 3 and 4 pieces with divide_elements (and element_divisions = 4). It tests a 1.3 GHz half-wavelength standing-wave cell (N_KICKS = 0, N_KICKS = 20 and with PHASE_REFERENCE = 5) and a 1 m, 2856 MHz traveling-wave cavity sharing PHASE_REFERENCE = 5 (self-set and upstream-set) against division invariance and the exact analytic independent-piece formulas. A traveling-wave cavity with default independent phasing serves as the control.
    """

    from __future__ import annotations

    import math

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P_MEV = 1000.0
    ME_MEV = 0.51099906
    P0 = P_MEV / ME_MEV
    C = 299792458.0
    VOLT = 1e6
    XP = np.array([0.0, 1e-5, -1e-5, 2e-5, -2e-5, 3e-5], dtype=float)
    PIDS = np.arange(1, len(XP) + 1, dtype=np.int32)


    def make_beam() -> dict[str, np.ndarray]:
        n = len(XP)
        return {
            "x": np.zeros(n),
            "xp": XP.copy(),
            "y": np.zeros(n),
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": PIDS.copy(),
        }


    def sinc(u: float) -> float:
        return 1.0 if u == 0.0 else math.sin(u) / u


    def run_gain_ratio(
        mode: str,
        lattice: str,
        divisions: int,
        *,
        use_elem_div: bool = False,
    ) -> float:
        """Return on-axis energy gain divided by VOLT."""
        pre = ""
        extra = ""
        if divisions > 1:
            if use_elem_div:
                extra = f", element_divisions={divisions}"
            else:
                pre = f"&divide_elements name=C, divisions={divisions} &end\n"
        deck = (
            f"{pre}"
            f"&run_setup lattice=line.lte, use_beamline=BL, p_central={P0:.17g}, "
            f"output=out.sdds, random_number_seed=12345{extra} &end\n"
            "&run_control n_steps=1, n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track soft_failure=0 &end\n"
        )
        res = run({"line.lte": lattice, "run.ele": deck}, mode=mode, beams={"beam.sdds": make_beam()})
        out = particles(res["out.sdds"])
        if not np.array_equal(out["particleID"], PIDS):
            raise RuntimeError("Unexpected output particleIDs")
        p_out = float(out["p"][0])
        gain_ev = (math.sqrt(p_out**2 + 1.0) - math.sqrt(P0**2 + 1.0)) * ME_MEV * 1e6
        return gain_ev / VOLT


    def main() -> None:
        defect = False
        beta = P0 / math.sqrt(P0**2 + 1.0)

        f_sw = 1.3e9
        l_sw = C / (2.0 * f_sw)  # half-wavelength cell
        u_sw = math.pi * f_sw * l_sw / (beta * C)  # ~ pi/2
        exp_sw = sinc(u_sw)  # 2/pi = 0.636620

        f_tw = 2856e6
        l_tw = 1.0
        omega_tw = 2.0 * math.pi * f_tw
        exp_tw = 1.0

        def lat(length: float, freq: float, sw: int, nk: int, ref: int, *, upstream: bool = False) -> str:
            c = (
                f"C: RFCA, L={length:.17g}, VOLT={VOLT}, FREQ={freq:.17g}, PHASE=90, "
                f"STANDING_WAVE={sw}, N_KICKS={nk}, PHASE_REFERENCE={ref}, "
                "END1_FOCUS=0, END2_FOCUS=0, CHANGE_P0=0\n"
            )
            if upstream:
                r = (
                    f"REF: RFCA, L=0, VOLT=1e-6, FREQ={freq:.17g}, PHASE=90, "
                    f"PHASE_REFERENCE={ref}, END1_FOCUS=0, END2_FOCUS=0, CHANGE_P0=0\n"
                )
                return r + c + "BL: LINE=(REF, C)\n"
            return c + "BL: LINE=(C)\n"

        for mode in modes():
            # Control: traveling wave with default PHASE_REFERENCE=0 is invariant under division.
            lat_ctrl = lat(l_tw, f_tw, 0, 0, 0)
            for n in (1, 2, 4):
                g = run_gain_ratio(mode, lat_ctrl, n)
                print(
                    f"{mode} TW default ref=0 n={n} (control): gain/V={g:.6f} "
                    f"expected={exp_tw:.6f} (division invariance)"
                )
                if not math.isclose(g, exp_tw, rel_tol=0.0, abs_tol=1e-5):
                    raise RuntimeError(f"Control failed: {mode} TW ref=0 n={n} got {g}")

            # 1. Standing wave, N_KICKS=0, default PHASE_REFERENCE=0.
            lat_sw0 = lat(l_sw, f_sw, 1, 0, 0)
            g_sw0_1 = run_gain_ratio(mode, lat_sw0, 1)
            if not math.isclose(g_sw0_1, exp_sw, rel_tol=0.0, abs_tol=1e-5):
                raise RuntimeError(f"SW n=1 baseline mismatch: {g_sw0_1} vs {exp_sw}")
            print(f"{mode} SW N_KICKS=0 n=1 (baseline): gain/V={g_sw0_1:.6f} expected={exp_sw:.6f} (sinc(pi/2)=2/pi)")
            for n, use_ed in ((2, False), (3, False), (4, False), (4, True)):
                g = run_gain_ratio(mode, lat_sw0, n, use_elem_div=use_ed)
                # Independent-piece model: each piece fiducializes its own center to 90 deg -> sinc(u_sw / n).
                faulty = sinc(u_sw / n)
                tag = "element_divisions=4" if use_ed else f"n={n}"
                print(
                    f"{mode} SW N_KICKS=0 {tag}: gain/V={g:.6f} expected={exp_sw:.6f} "
                    f"piece_model={faulty:.6f} (sinc(pi/2n))"
                )
                if abs(g - exp_sw) > 1e-4:
                    if abs(g - faulty) > 5e-4:
                        raise RuntimeError(f"SW N_KICKS=0 {tag} unexpected gain {g}")
                    defect = True

            # 2. Standing wave, N_KICKS=20, default PHASE_REFERENCE=0.
            lat_sw20 = lat(l_sw, f_sw, 1, 20, 0)
            g_sw20_1 = run_gain_ratio(mode, lat_sw20, 1)
            print(f"{mode} SW N_KICKS=20 n=1 (baseline): gain/V={g_sw20_1:.6f} expected={exp_sw:.6f} (20-kick half-wave cell)")
            for n in (2, 4):
                g = run_gain_ratio(mode, lat_sw20, n)
                print(
                    f"{mode} SW N_KICKS=20 n={n}: gain/V={g:.6f} expected={g_sw20_1:.6f} "
                    "(division invariance)"
                )
                defect |= abs(g - g_sw20_1) > 1e-3

            # 3. Standing wave with shared PHASE_REFERENCE=5, N_KICKS=0.
            lat_sw_ref = lat(l_sw, f_sw, 1, 0, 5)
            for n in (1, 2, 4):
                g = run_gain_ratio(mode, lat_sw_ref, n)
                # Piece j=0..n-1 sees phase 90 deg + j*pi/n; sum_j cos(j*pi/n) == 1, so gain/V = sinc(u_sw/n)/n.
                faulty = sinc(u_sw / n) / n
                print(
                    f"{mode} SW PHASE_REFERENCE=5 n={n}: gain/V={g:.6f} expected={exp_sw:.6f} "
                    f"piece_model={faulty:.6f} (sinc(pi/2n)/n)"
                )
                if n == 1:
                    if abs(g - exp_sw) > 1e-5:
                        raise RuntimeError(f"SW ref=5 n=1 mismatch: {g}")
                elif abs(g - exp_sw) > 1e-4:
                    if abs(g - faulty) > 5e-4:
                        raise RuntimeError(f"SW ref=5 n={n} unexpected gain {g}")
                    defect = True

            # 4. Traveling wave with shared PHASE_REFERENCE=5 (self-set and upstream-set).
            for label, upstream in (("TW PHASE_REFERENCE=5", False), ("TW upstream PHASE_REFERENCE=5", True)):
                lat_tw_ref = lat(l_tw, f_tw, 0, 0, 5, upstream=upstream)
                for n in (1, 2, 3, 4):
                    g = run_gain_ratio(mode, lat_tw_ref, n)
                    # Piece j arrives j*L/(n*beta*c) after piece 0 without k*z wave-phase shift.
                    # For upstream reference at z=0, piece j arrives at (j+0.5)*L/(n*beta*c).
                    if upstream:
                        faulty = sum(math.cos(omega_tw * (j + 0.5) * l_tw / (n * beta * C)) for j in range(n)) / n
                        exp_u = math.cos(omega_tw * 0.5 * l_tw / (beta * C))  # single undivided cavity at center
                    else:
                        faulty = sum(math.cos(omega_tw * j * l_tw / (n * beta * C)) for j in range(n)) / n
                        exp_u = exp_tw
                    print(
                        f"{mode} {label} n={n}: gain/V={g:.6f} expected={exp_u:.6f} "
                        f"piece_model={faulty:.6f} (independent-piece phase sum)"
                    )
                    if n == 1:
                        if abs(g - exp_u) > 1e-4:
                            raise RuntimeError(f"{label} n=1 mismatch: {g} vs {exp_u}")
                    elif abs(g - exp_u) > 1e-4:
                        if abs(g - faulty) > 5e-4:
                            raise RuntimeError(f"{label} n={n} unexpected gain {g} vs {faulty}")
                        defect = True

            # 5. Standing wave Twiss/matrix Pref_output (CHANGE_P0=1): analytic matrix shares the shift.
            lat_twi = (
                f"C: RFCA, L={l_sw:.17g}, VOLT={VOLT}, FREQ={f_sw:.17g}, PHASE=90, "
                "STANDING_WAVE=1, CHANGE_P0=1, END1_FOCUS=0, END2_FOCUS=0\nBL: LINE=(C)\n"
            )
            for n in (1, 4):
                pre = f"&divide_elements name=C, divisions={n} &end\n" if n > 1 else ""
                deck = (
                    f"{pre}&run_setup lattice=line.lte, use_beamline=BL, p_central={P0:.17g} &end\n"
                    "&twiss_output filename=twi.sdds, matched=0, beta_x=1, beta_y=1 &end\n"
                )
                res = run({"line.lte": lat_twi, "run.ele": deck}, mode=mode, outputs=("twi.sdds",))
                pf = float(res["twi.sdds"][0, "pCentral0"][-1])
                g_twi = (math.sqrt(pf**2 + 1.0) - math.sqrt(P0**2 + 1.0)) * ME_MEV * 1e6 / VOLT
                faulty = sinc(u_sw / n)
                print(
                    f"{mode} SW twiss_output n={n}: gain/V={g_twi:.6f} expected={exp_sw:.6f} "
                    f"piece_model={faulty:.6f} (rf_cavity_matrix)"
                )
                if n == 1 and abs(g_twi - exp_sw) > 1e-5:
                    raise RuntimeError(f"SW twiss n=1 mismatch: {g_twi}")
                if n > 1 and abs(g_twi - exp_sw) > 1e-4:
                    defect = True

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial and 3-rank Pelegant (SDDS 49c8c828c60e) |

