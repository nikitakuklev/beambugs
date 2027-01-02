---
title: "IO-12: MAD8 and SAD export delete embedded QUAD KQUAD and KSEXT steering"
hide:
  - toc
---

# IO-12 — MAD8 and SAD export delete embedded QUAD KQUAD and KSEXT steering

| | |
|---|---|
| Code | [Elegant](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [src/convert_to_mad8.c:88–105](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L88-L105)<br>[src/convert_to_mad8.c:137–146](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L137-L146)<br>[src/convert_to_mad8.c:147–176](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L147-L176)<br>[src/convert_to_mad8.c:283–298](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L283-L298)<br>[src/convert_to_mad8.c:329–338](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L329-L338)<br>[src/convert_to_mad8.c:339–362](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L339-L362)<br>[src/convert_to_mad8.c:182–183](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L182-L183)<br>[367–368](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/convert_to_mad8.c#L367-L368)<br>[src/track_data.c:377–378](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L377-L378)<br>[src/track_data.c:1266–1267](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1266-L1267)<br>[src/track_data.c:1166–1167](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1166-L1167)<br>[src/track_data.c:479–480](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L479-L480)<br>[src/track_data.c:1153–1154](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1153-L1154)<br>[doc/kquad.tex:64–68](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L64-L68)<br>[doc/elegant.tex:9908–9959](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L9908-L9959)<br>[src/elegantto.c:21–30](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/elegantto.c#L21-L30) |

Exporting a QUAD, KQUAD or KSEXT with embedded HKICK or VKICK through elegantto's MAD8 or SAD output retains the host magnet while silently deleting its steering. A 0.6300 m zero-gradient magnet with horizontal and vertical kicks of +0.1700 and −0.2300 mrad matches a closed-form constant-force integral in native tracking, whereas the exported MAD8 model gives zero on-axis deflection. Finite-gradient and zero-kick controls retain the host length and focusing, and dedicated MAD8 correctors preserve the requested kicks. The same writers also silently drop the K1 and J1 quadrupole components of SEXT and KSEXT.

Run `python IO-12.py` with [_slicing.py](../helpers/_slicing.py), [_misalign.py](../helpers/_misalign.py), [_diagnostics.py](../helpers/_diagnostics.py) and [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: IO-12.py"

    [Download IO-12.py](IO-12.py)

    ```python
    """IO-12: MAD8 and SAD export delete embedded QUAD KQUAD and KSEXT steering

    Exporting a QUAD, KQUAD or KSEXT with embedded HKICK or VKICK through elegantto's MAD8 or SAD output retains the host magnet while silently deleting its steering. A 0.6300 m zero-gradient magnet with horizontal and vertical kicks of +0.1700 and −0.2300 mrad matches a closed-form constant-force integral in native tracking, whereas the exported MAD8 model gives zero on-axis deflection. Finite-gradient and zero-kick controls retain the host length and focusing, and dedicated MAD8 correctors preserve the requested kicks. The same writers also silently drop the K1 and J1 quadrupole components of SEXT and KSEXT.

    Setup: `elegantto` of the Elegant build on `PATH`; the script exports lattices with it.

    The script exports both kick signs and zero-kick controls for three host types to MAD8 and SAD, then executes the MAD8 host maps. It compares native orbits with a closed-form constant-force integral and checks finite-gradient focusing and dedicated MAD8 correctors. It also exports SEXT and KSEXT with nonzero K1 and J1 and zero-quadrupole controls, comparing native first-order matrices against the rotated-quadrupole map and the exported MAD8 maps.
    """

    import math
    import re

    from _slicing import close, derivative, linear_rays, native, track

    # isort: split
    # _slicing sets numerical thread limits before importing the native runner and NumPy.
    import numpy as np
    from _misalign import export, quad_map


    def serialized_host(text, mode):
        """Read the generated model and require a host-only line before inferring zero steering."""
        if mode == "mad8":
            definitions = re.findall(r"(?im)^HOST:\s*(QUAD|SEXT),([^\n]+)$", text)
            assignments = [
                line for line in text.splitlines() if ":" in line and "LINE" not in line.upper()
            ]
        else:
            definitions = re.findall(r"(?im)^(QUAD|SEXT)\s+HOST\s*=\s*\(([^)]+)\)", text)
            assignments = [line for line in text.splitlines() if not line.upper().startswith("LINE")]
        if len(definitions) != 1 or len(assignments) != 1:
            raise RuntimeError(f"Expected exactly one exported host definition: {text}")
        element, body = definitions[0]
        coefficients = dict(re.findall(r"([A-Z][A-Z0-9]*)\s*=\s*([+\-0-9.eE]+)", body))
        allowed = {"L", "K1" if element == "QUAD" else "K2", "TILT" if mode == "mad8" else "ROTATE"}
        if set(coefficients) != allowed or not all(
            np.isfinite(float(v)) for v in coefficients.values()
        ):
            raise RuntimeError(f"Unexpected host parameters: {text}")
        if len(re.findall(r"\bHOST\b", text, re.IGNORECASE)) != 2:
            raise RuntimeError(f"Expected the host once in the selected line: {text}")
        return element, {k: float(v) for k, v in coefficients.items()}


    def main():
        length, hk, vk = 0.63, 0.00017, -0.00023
        root = np.sqrt(1 - hk * hk - vk * vk)
        # p_x(z)=HKICK*z/L, p_y(z)=VKICK*z/L. Integrate x'=p_x/p_s exactly.
        exact = np.array([length * hk / (1 + root), hk / root, length * vk / (1 + root), vk / root])
        paraxial = np.array([length * hk / 2, hk, length * vk / 2, vk])
        defects = []
        for kind in ("QUAD", "KQUAD", "KSEXT"):
            strength = "K2=0" if kind == "KSEXT" else "K1=0"
            integration = ",N_SLICES=256,INTEGRATION_ORDER=6" if kind != "QUAD" else ""
            for scale in (1.0, -1.0, 0.0):
                lattice = (
                    f"HOST: {kind},L={length},{strength},HKICK={scale * hk},VKICK={scale * vk}{integration}\n"
                    "BL: LINE=(HOST)\n"
                )
                expected = scale * (paraxial if kind == "QUAD" else exact)
                source = track("native host", lattice, np.zeros((1, 6)))["q"][0, :4]
                close(source, expected, 2e-12 if kind == "QUAD" else 1e-16, "Native force integral")
                for mode in ("mad8", "sad"):
                    text = export(lattice, mode)
                    _, coefficients = serialized_host(text, mode)
                    close(coefficients["L"], length, 0, "Exported host length")
                    if mode == "mad8":
                        target = track("MAD8 target", text, np.zeros((1, 6)), matrix=True)
                        observed = target["q"][0, :4]
                        close(target["R"][[0, 2], [1, 3]], length, 1e-15, "Host drift matrix")
                    else:
                        # Executed serialization contains only L, main strength and roll.
                        # At zero main strength it specifies a drift, whose axial orbit is zero.
                        close(coefficients["K2" if kind == "KSEXT" else "K1"], 0, 0, "SAD strength")
                        observed = np.zeros(4)
                    close(observed, np.zeros(4), 0, "Unsteered target")
                    defects.append(bool(scale and np.max(np.abs(observed - expected)) > 1e-4))
                    print(
                        f"{kind} {mode} kick_scale={scale:g}: native={tuple(map(float, source))} "
                        f"expected={tuple(map(float, expected))} (constant-force integral); "
                        f"target={tuple(map(float, observed))}; host L={coefficients['L']:.16g} expected={length}"
                    )
        # x''+K1*x=HKICK/L: solve the forced oscillator at infinitesimal steering.
        k1, hk = 1.3, 1e-7
        k = np.sqrt(k1)
        expected = np.array(
            [hk * (1 - np.cos(k * length)) / (length * k1), hk * np.sin(k * length) / (length * k)]
        )
        lattice = (
            f"HOST: KQUAD,L={length},K1={k1},HKICK={hk},N_SLICES=128,INTEGRATION_ORDER=6\n"
            "BL: LINE=(HOST)\n"
        )
        source = track("forced oscillator", lattice, np.zeros((1, 6)))["q"][0, :2]
        close(source, expected, 1e-18, "Finite-gradient force integral")
        text = export(lattice, "mad8")
        serialized_host(text, "mad8")
        target = track("focused target", text, np.zeros((1, 6)), matrix=True)
        expected_r21 = -k * np.sin(k * length)
        close(target["R"][1, 0], expected_r21, 3e-15, "Retained host focusing")
        close(target["q"][0, :4], 0, 0, "Missing finite-gradient steering")
        print(
            f"finite-gradient KQUAD: native={tuple(map(float, source))} expected={tuple(map(float, expected))} "
            f"(forced oscillator); MAD8 affine={tuple(map(float, target['q'][0, :2]))}; "
            f"R21={target['R'][1, 0]:.16g} expected={expected_r21:.16g} m^-1"
        )
        correctors = "H: HKICK,L=0,KICK=.00017\nV: VKICK,L=0,KICK=-.00023\nBL: LINE=(H,V)\n"
        source = track("native correctors", correctors, np.zeros((1, 6)))["q"][0, :4]
        target = track("MAD8 correctors", export(correctors, "mad8"), np.zeros((1, 6)))["q"][0, :4]
        close(target, source, 0, "Dedicated MAD8 correctors")
        close(target[[1, 3]], [0.00017, -0.00023], 0, "Requested corrector kicks")
        print(
            f"dedicated MAD8 correctors: slopes={tuple(map(float, target[[1, 3]]))} expected=(0.00017, -0.00023)"
        )
        l_s, k2_s = 0.2, 30.0
        h_ray = 1e-7
        rays = linear_rays(h_ray)
        idx = ([1, 3, 1, 3], [0, 2, 2, 0])
        for kind in ("SEXT", "KSEXT"):
            integration = ",N_SLICES=128,INTEGRATION_ORDER=6" if kind == "KSEXT" else ""
            for k1_s, j1_s in ((0.5, 0.3), (0.0, 0.0)):
                lattice = (
                    f"HOST: {kind},L={l_s},K2={k2_s},K1={k1_s},J1={j1_s}{integration}\n"
                    "BL: LINE=(HOST)\n"
                )
                # H=(px^2+py^2)/2 + K1*(x^2-y^2)/2 + J1*x*y = rotated quadrupole of strength hypot(K1, J1).
                quad_m = quad_map(math.hypot(k1_s, j1_s), l_s, 0.5 * math.atan2(j1_s, k1_s))
                expected_q = quad_m[idx]
                source = track("native sext quad", lattice, rays, matrix=True)
                if kind == "KSEXT":
                    native_q = derivative(source["q"], h_ray)[idx]
                    close(native_q, expected_q, 1e-12, "Native KSEXT K1/J1 Jacobian")
                else:
                    native_q = source["R"][idx]
                    # sextupole_matrix truncates K1/J1 terms at O(L^5).
                    close(native_q, expected_q, 1e-6, "Native SEXT K1/J1 matrix")
                for mode in ("mad8", "sad"):
                    text = export(lattice, mode)
                    _, coefficients = serialized_host(text, mode)
                    close(coefficients["L"], l_s, 0, "Exported sextupole length")
                    close(
                        coefficients["K2"],
                        k2_s * (l_s if mode == "sad" else 1.0),
                        1e-14,
                        "Exported sextupole K2",
                    )
                    if mode == "mad8":
                        target = track("MAD8 sext target", text, np.zeros((1, 6)), matrix=True)
                        observed_q = target["R"][idx]
                    else:
                        # Executed SAD serialization contains only L, K2 and ROTATE; its linear map is a drift.
                        observed_q = np.zeros(4)
                    close(observed_q, np.zeros(4), 0, "Exported sextupole linear focusing")
                    defects.append(bool((k1_s or j1_s) and np.max(np.abs(observed_q - expected_q)) > 1e-2))
                    print(
                        f"{kind} {mode} K1={k1_s:g} J1={j1_s:g}: native (R21,R43,R23,R41)="
                        f"{tuple(map(float, native_q))} expected={tuple(map(float, expected_q))} "
                        f"(rotated-quadrupole map); target={tuple(map(float, observed_q))}; "
                        f"host L={coefficients['L']:.16g} expected={l_s}"
                    )
        native.verdict(any(defects))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, double, serial, one thread |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, double, serial, one thread |
| Confirmed<br><small class="bb-scope">SEXT/KSEXT K1 and J1 omission</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |
| Confirmed<br><small class="bb-scope">SEXT/KSEXT K1 and J1 omission</small> | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source, CPU, double, serial (SDDS 49c8c828c60e) |

