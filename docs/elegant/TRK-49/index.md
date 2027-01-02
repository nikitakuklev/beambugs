---
title: "TRK-49: Native backtracking repeats integrated magnetic steering"
hide:
  - toc
---

# TRK-49 — Native backtracking repeats integrated magnetic steering

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/get_beamline.c:2168–2268](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2168-L2268)<br>[2195–2198](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/get_beamline.c#L2195-L2198)<br>[src/chaosMap.c:61–95](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/chaosMap.c#L61-L95)<br>[src/multipole.c:947–948](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L947-L948)<br>[src/multipole.c:989–990](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L989-L990)<br>[src/multipole.c:1098–1105](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1098-L1105)<br>[src/multipole.c:1490–1493](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1490-L1493)<br>[src/quad_matrix.c:573–581](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/quad_matrix.c#L573-L581)<br>[src/csbend.c:1264–1265](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1264-L1265)<br>[src/csbend.c:1300–1301](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1300-L1301)<br>[src/ccbend.c:509](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L509)<br>[src/track_data.c:3830](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L3830)<br>[doc/elegant.tex:7565–7569](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7565-L7569)<br>[src/track_data.c:4315](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4315)<br>[src/track_data.c:4300](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4300)<br>[doc/elegant.tex:1779–1786](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L1779-L1786) |

Native backtracking through QUAD, KQUAD, KSEXT, DQCOR, CSBEND or CCBEND keeps the forward sign of integrated steering. A conservative forward traversal followed by its inverse restores the input particle. Instead, a 0.6000 m zero-gradient KQUAD with normalized steering impulses of 1.700×10⁻⁴ and −1.100×10⁻⁴ adds another equal impulse on the backward traversal, giving round-trip momentum errors of 3.400×10⁻⁴ and −2.200×10⁻⁴. Negating the backward steering restores the input, while zero-steering and dedicated-corrector controls pass. The affine action of the analytic maps has the same sign error.

Run `python TRK-49.py` with [_elegant.py](../helpers/_elegant.py) and [_slicing.py](../helpers/_slicing.py) in the same directory.

??? example "Reproducer: TRK-49.py"

    [Download TRK-49.py](TRK-49.py)

    ```python
    """TRK-49: Native backtracking repeats integrated magnetic steering

    Native backtracking through QUAD, KQUAD, KSEXT, DQCOR, CSBEND or CCBEND keeps the forward sign of integrated steering. A conservative forward traversal followed by its inverse restores the input particle. Instead, a 0.6000 m zero-gradient KQUAD with normalized steering impulses of 1.700×10⁻⁴ and −1.100×10⁻⁴ adds another equal impulse on the backward traversal, giving round-trip momentum errors of 3.400×10⁻⁴ and −2.200×10⁻⁴. Negating the backward steering restores the input, while zero-steering and dedicated-corrector controls pass. The affine action of the analytic maps has the same sign error.

    The script composes forward and native backward tracking, comparing with identity and opposite-steering inverse controls. Independent quadrature checks the forward constant-field trajectory, and analytic affine maps and a dedicated corrector provide additional controls.
    """

    import numpy as np
    from _elegant import verdict
    from _slicing import bend, canonical, close, discrepancy, straight, track
    from scipy.integrate import quad


    def main():
        failures = []
        q = np.array([[0.0011, 0.0004, -0.0008, -0.0007, 0.0, 0.08]])
        for kind in ("KQUAD", "KSEXT", "QUAD", "DQCOR"):
            kicks = np.array([0.00017, 0 if kind == "QUAD" else -0.00011])
            initial = np.zeros((1, 6)) if kind == "QUAD" else q
            for slices in (16, 64):
                lat = straight(kind, vk=kicks[1], slices=slices)
                fwd = track(kind, lat, initial, matrix=True)
                back = track(kind, lat, fwd["q"], reverse=True)
                value = (
                    back["q"][0, [1, 3]]
                    if kind == "QUAD"
                    else (canonical(back["q"]) - canonical(initial))[0]
                )
                failed = discrepancy(value, np.zeros(2), 2 * kicks, 3e-14)
                failures.append(failed)
                if kind != "QUAD":
                    qi = canonical(initial)[0]
                    total = 1 + initial[0, 5]
                    # A constant force makes q(u)=q_in+u*K; integrate the exact non-paraxial
                    # slope q/sqrt((1+delta)^2-|q|^2).
                    displacement = np.array(
                        [
                            quad(
                                lambda u, j=j, qi=qi, kicks=kicks, total=total: (
                                    0.6
                                    * (qi[j] + u * kicks[j])
                                    / np.sqrt(total**2 - np.dot(qi + u * kicks, qi + u * kicks))
                                ),
                                0,
                                1,
                                epsabs=1e-16,
                                epsrel=1e-13,
                            )[0]
                            for j in (0, 1)
                        ]
                    )
                    close(
                        fwd["q"][0, [0, 2]] - initial[0, [0, 2]],
                        displacement,
                        2e-15,
                        "Continuous field quadrature",
                    )
                fixed = track(
                    kind,
                    straight(kind, hk=-kicks[0], vk=-kicks[1], slices=slices),
                    fwd["q"],
                    reverse=True,
                )
                error = close(fixed["q"] if failed else back["q"], initial, 5e-13, "Inverse control")
                print(
                    f"{kind} slices={slices}: roundtrip impulse={value.tolist()} expected=[0, 0] "
                    f"(inverse transport); inverse control max error={error:.4g}"
                )
            lat = straight(kind, hk=0, vk=0, strength=8 if kind == "KSEXT" else 1.3, slices=64)
            fwd = track(kind, lat, q)
            back = track(kind, lat, fwd["q"], reverse=True)
            close(back["q"], q, 5e-13, "Nonzero body, zero steering")
        for expand in (0, 1):
            for steering in (False, True):
                hk, vk = (0.00017, -0.00011) if steering else (0, 0)
                lat = bend(hk=hk, vk=vk, expand=expand)
                initial = np.zeros((1, 6))
                fwd = track("bend", lat, initial)
                back = track("bend", lat, fwd["q"], reverse=True)
                fixed = track("bend", bend(hk=-hk, vk=-vk, expand=expand), fwd["q"], reverse=True)
                failed = not np.allclose(back["q"], initial, rtol=0, atol=2e-12)
                error = close(
                    fixed["q"] if failed else back["q"], initial, 2e-12, "Bend inverse control"
                )
                if steering:
                    failures.append(failed)
                else:
                    close(back["q"], initial, 2e-12, "Zero-steering bend inverse")
                print(
                    f"CSBEND expand={expand} steering={int(steering)}: roundtrip slopes="
                    f"{back['q'][0, [1, 3]].tolist()} expected=[0, 0] (inverse transport); inverse control max error={error:.4g}"
                )
        for kind in ("QUAD", "KQUAD", "KSEXT", "DQCOR", "CSBEND"):
            # The bend's affine composition omits T*C*C, about 1e-9 at 0.17 mrad; 0.17 urad makes it 1e-15.
            lat = bend(hk=1.7e-7, vk=-1.1e-7) if kind == "CSBEND" else straight(kind, vk=0)
            fwd = track(kind, lat, np.zeros(6), matrix=True)
            rev = track(kind, lat, np.zeros(6), reverse=True, matrix=True)
            residual = rev["C"] + rev["R"] @ fwd["C"]
            failures.append(not np.allclose(residual[:4], 0, rtol=0, atol=2e-12))
            print(
                f"{kind} analytic affine roundtrip={residual[:4].tolist()} expected=[0, 0, 0, 0] (Cback+Rback*Cforward)"
            )
        lat = "Q: EKICKER,L=0,HKICK=0.00017,VKICK=-0.00011\nBL: LINE=(Q)\n"
        fwd = track("corrector", lat, q)
        back = track("corrector", lat, fwd["q"], reverse=True)
        error = close(back["q"], q, 2e-13, "Dedicated corrector inverse")
        print(
            f"controls: continuous-field forward quadrature and zero-steering bodies pass; EKICKER roundtrip max error={error:.4g}"
        )
        verdict(any(failures))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, double, serial, one thread |
| Confirmed | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-06</span> | master (`0355dd6aca12`), source with SDDS a3f730a14c49, CPU, double, serial, one thread |

