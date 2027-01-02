"""IO-09: MAD8 and SAD export ignore field-selected KQUAD and KSEXT strengths

Translating a KQUAD or KSEXT specified by pole-tip field B and bore radius BORE with elegantto's MAD8 or SAD output writes the inactive stored normalized strength instead of the selected field. With the default stored zero, the exported magnet has no quadrupole focusing or sextupole strength; a stale nonzero value can reverse the quadrupole's focusing sign. For electrons at momentum 1500 mc, B = 0.09000 T and BORE = 0.01200 m correspond to normalized gradient K₁ = 2.933 m⁻², but MAD8 writes zero and changes R₂₁, the slope response to position, from −0.8418 m⁻¹ to zero. Native tracking and an independent rigidity calculation agree; equivalent explicit-strength controls export correctly.

Setup: `elegantto` of the Elegant build on `PATH`; the script exports lattices with it.

The script derives quadrupole and sextupole strengths from electron magnetic rigidity at momentum 1500 mc, then compares native small-ray responses with MAD8 and SAD serialization at that reference momentum. It tracks the MAD8 quadrupole representation and checks equivalent explicit strengths, stale strengths and zero-field controls in fresh native processes.
"""

import re
import subprocess
import tempfile
from pathlib import Path

from _diagnostics import conversion_defect
from _elegant import verdict
from _refmomentum import CHARGE, MASS, RAYS, C, close, quadrupole_slope, response, track

MASS_MEV = 0.51099906  # electron rest energy in the executable's SDDS constants, MeV


def export(lattice, mode, order, p0):
    with tempfile.TemporaryDirectory(prefix="elegant-export-repro-") as tmp:
        work = Path(tmp)
        (work / "lattice.lte").write_text(lattice + "\nUSE,BL\n")
        result = subprocess.run(
            ["elegantto", "lattice.lte", "output.txt", f"-{mode}={p0 * MASS_MEV * 1e-3!r}"],
            cwd=work,
            capture_output=True,
            text=True,
            check=False,
            timeout=290,
        )
        log = result.stdout + result.stderr
        if result.returncode or re.search("warning|unsupported", log, re.IGNORECASE):
            raise RuntimeError(f"elegantto -{mode} failed or issued a diagnostic:\n{log}")
        text = (work / "output.txt").read_text()
        match = re.search(rf"\bK{order}=([^,\s)]+)", text)
        if match is None:
            raise RuntimeError(f"Missing K{order} in {mode} output")
        return float(match[1]), text


def main():
    p0, length, bore, field = 1500.0, 0.3, 0.012, 0.09
    # B*rho = P/|q| = p0*m*c/|q|; K1 = (B/a)/(B*rho).
    rigidity = p0 * MASS * C / CHARGE
    k1 = field / (bore * rigidity)
    defect = False
    cases = (
        ("field/default", f"B={field},BORE={bore}", k1, 0.0),
        ("field/stale", f"B={field},BORE={bore},K1=-1.25", k1, -1.25),
        ("explicit control", f"K1={k1:.17g}", k1, k1),
        ("zero field control", f"B=0,BORE={bore}", 0.0, 0.0),
        ("zero field/stale", f"B=0,BORE={bore},K1=-1.25", 0.0, -1.25),
        ("zero bore control", f"B={field},BORE=0,K1=0.75", 0.75, 0.75),
    )
    for label, specification, physical, stored in cases:
        lattice = (
            f"Q: KQUAD,L={length},{specification},N_SLICES=96,INTEGRATION_ORDER=6,"
            "EDGE1_EFFECTS=0,EDGE2_EFFECTS=0,SYNCH_RAD=0,ISR=0\nBL: LINE=(Q)\n"
        )
        native = response(track(lattice, p0, rays=RAYS)["particles"])
        expected = quadrupole_slope(physical, length)
        close(native, expected, rtol=2e-12, atol=1e-18)
        mad_k, text = export(lattice, "mad8", 1, p0)
        sad_kl, _ = export(lattice, "sad", 1, p0)
        defect |= conversion_defect(mad_k, physical, stored, rtol=4e-15)
        defect |= conversion_defect(sad_kl, physical * length, stored * length, rtol=4e-15)
        target = response(track(text, p0, rays=RAYS)["particles"])
        close(target, quadrupole_slope(mad_k, length), rtol=2e-12, atol=1e-18)
        print(
            f"{label}: native R21={native:.16g} expected={expected:.16g} m^-1; "
            f"MAD8 K1={mad_k:.16g} expected={physical:.16g} m^-2; "
            f"SAD K1L={sad_kl:.16g} expected={physical * length:.16g} m^-1; "
            f"target R21={target:.16g}; diagnostics=none "
            "(K1=(B/BORE)/(p0*m*c/|q|), R21=-sqrt(K1)*sin(sqrt(K1)*L))"
        )

    b2, a2, l2 = 0.003, 0.02, 0.2
    # B_y = (B/a^2)*x^2 and K2 = d^2(B_y)/dx^2 /(B*rho).
    k2 = 2 * b2 / (a2**2 * rigidity)
    for label, specification, stored in (
        ("sextupole/field", f"B={b2},BORE={a2}", 0.0),
        ("sextupole/field/stale", f"B={b2},BORE={a2},K2=-7", -7.0),
        ("sextupole/explicit control", f"K2={k2:.17g}", k2),
    ):
        lattice = f"S: KSEXT,L={l2},{specification},N_SLICES=96,INTEGRATION_ORDER=6,SYNCH_RAD=0,ISR=0\nBL: LINE=(S)\n"
        native = response(track(lattice, p0, rays=RAYS)["particles"], order=2)
        close(native, -k2 * l2 / 2, rtol=2e-12)
        for mode, factor in (("mad8", 1), ("sad", l2)):
            observed, _ = export(lattice, mode, 2, p0)
            defect |= conversion_defect(observed, k2 * factor, stored * factor, rtol=4e-15)
            print(
                f"{label}/{mode}: K2{'L' if mode == 'sad' else ''}={observed:.16g} "
                f"expected={k2 * factor:.16g}; native x^2 coefficient={native:.16g} "
                f"expected={-k2 * l2 / 2:.16g} m^-2; diagnostics=none "
                "(K2=2*B/(BORE^2*Brho), xprime coefficient=-K2*L/2)"
            )
    verdict(defect)


if __name__ == "__main__":
    main()
