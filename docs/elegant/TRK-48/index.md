---
title: "TRK-48: Automatic element division repeats integrated magnetic steering"
hide:
  - toc
---

# TRK-48 — Automatic element division repeats integrated magnetic steering

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Source | [src/mad_parse.c:567–635](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/mad_parse.c#L567-L635)<br>[src/track_data.c:377–378](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L377-L378)<br>[src/track_data.c:1166–1167](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1166-L1167)<br>[src/track_data.c:1266–1267](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1266-L1267)<br>[src/track_data.c:1960–1961](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L1960-L1961)<br>[src/track_data.c:4111–4114](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4111-L4114)<br>[src/load_parameters.c:667–668](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/load_parameters.c#L667-L668)<br>[src/vary.c:792–794](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/vary.c#L792-L794)<br>[src/multipole.c:1380–1381](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1380-L1381)<br>[src/csbend.c:1264–1265](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1264-L1265)<br>[src/csbend.c:1300–1301](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1300-L1301)<br>[doc/elegant.tex:3182–3223](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L3182-L3223)<br>[doc/elegant.tex:7555–7557](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L7555-L7557)<br>[doc/kquad.tex:64–68](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/kquad.tex#L64-L68)<br>[src/track_data.c:4315](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/track_data.c#L4315) |

Automatically dividing a QUAD, KQUAD, KSEXT, DQCOR or CSBEND copies its full integrated steering into every piece instead of splitting HKICK and VKICK, or XKICK and YKICK for CSBEND, across the pieces. Dividing a 0.6000 m zero-gradient KQUAD into five pieces changes its requested normalized horizontal impulse from 1.700×10⁻⁴ to 8.500×10⁻⁴. Analytic affine maps also repeat the steering. Explicit pieces carrying one fifth of each kick recover the original total impulse; zero-steering controls pass.

Run `python TRK-48.py` with [_elegant.py](../helpers/_elegant.py) and [_slicing.py](../helpers/_slicing.py) in the same directory.

??? example "Reproducer: TRK-48.py"

    [Download TRK-48.py](TRK-48.py)

    ```python
    """TRK-48: Automatic element division repeats integrated magnetic steering

    Automatically dividing a QUAD, KQUAD, KSEXT, DQCOR or CSBEND copies its full integrated steering into every piece instead of splitting HKICK and VKICK, or XKICK and YKICK for CSBEND, across the pieces. Dividing a 0.6000 m zero-gradient KQUAD into five pieces changes its requested normalized horizontal impulse from 1.700×10⁻⁴ to 8.500×10⁻⁴. Analytic affine maps also repeat the steering. Explicit pieces carrying one fifth of each kick recover the original total impulse; zero-steering controls pass.

    The script compares native division with the sum of integrated straight-magnet impulses and explicitly allocated bend pieces. It checks both division commands, affine maps and zero-steering controls.
    """

    import numpy as np
    from _elegant import verdict
    from _slicing import bend, canonical, close, discrepancy, straight, track


    def main():
        failures = []
        q = np.zeros((1, 6))
        for kind in ("KQUAD", "KSEXT", "QUAD", "DQCOR"):
            kicks = np.array([0.00017, 0 if kind == "QUAD" else -0.00011])
            for n in (1, 3, 5):
                lat = straight(kind, vk=kicks[1], slices=30 // n)
                obs = track(kind, lat, q, divisions=n, matrix=True)
                impulse = obs["q"][0, [1, 3]] if kind == "QUAD" else canonical(obs["q"])[0]
                # A uniform integrated field adds K once, independent of drift quadrature.
                if n == 1:
                    close(impulse, kicks, 3e-14, "Undivided impulse")
                    affine = obs["C"][[1, 3]]
                else:
                    failures.append(discrepancy(impulse, kicks, n * kicks, 3e-14))
                    piece = straight(
                        kind, length=0.6 / n, hk=kicks[0] / n, vk=kicks[1] / n, slices=30 // n
                    ).splitlines()[0]
                    control = track(
                        kind, piece + "\nBL: LINE=(" + ",".join(["Q"] * n) + ")\n", q, matrix=True
                    )
                    # Concatenating pieces changes C by ~1e-12, so explicit K/N pieces are the reference.
                    failures.append(
                        discrepancy(obs["C"][[1, 3]], control["C"][[1, 3]], n * affine, 3e-14)
                    )
                    control_impulse = (
                        control["q"][0, [1, 3]] if kind == "QUAD" else canonical(control["q"])[0]
                    )
                    close(control_impulse, kicks, 3e-14, "Allocated impulse")
                    command = track(
                        kind, lat, q, before=f"&divide_elements name=Q, divisions={n} &end\n"
                    )
                    close(command["q"], obs["q"], 2e-13, "Division command equivalence")
                print(
                    f"{kind} pieces={n}: impulse={impulse.tolist()} expected={kicks.tolist()} "
                    f"(sum of allocated kicks); affine C2={obs['C'][1]:.16g}"
                )
            zero = track(kind, straight(kind, hk=0, vk=0), q, divisions=5)
            close(zero["q"][:, :4], 0, 1e-15, "Zero-steering control")
        for expand in (0, 1):
            base = track("bend", bend(expand=expand), q, matrix=True)
            auto = track("bend", bend(expand=expand), q, divisions=3, matrix=True)
            # Equal field requires K_piece/theta_piece=K/theta. Preserve 66 total steps
            # for the physical control; match the copier's 23 per piece for the automatic division.
            copies = []
            for allocated, slices in ((True, 22), (True, 23), (False, 23)):
                factor = 3 if allocated else 1
                piece = bend(
                    length=0.2,
                    angle=0.015,
                    hk=0.00017 / factor,
                    vk=-0.00011 / factor,
                    slices=slices,
                    expand=expand,
                ).splitlines()[0]
                copies.append(track("bend", piece + "\nBL: LINE=(Q,Q,Q)\n", q, matrix=True))
            error = close(copies[0]["q"], base["q"], 2e-12, "Equal-field bend pieces")
            failures.append(discrepancy(auto["q"], copies[1]["q"], copies[2]["q"], 2e-12))
            failures.append(discrepancy(auto["C"], copies[1]["C"], copies[2]["C"], 2e-12))
            print(
                f"CSBEND expand={expand} pieces=3: xprime={auto['q'][0, 1]:.16g} "
                f"expected={base['q'][0, 1]:.16g} (equal-field pieces); allocated max error={error:.4g}"
            )
        by_length = track(
            "length selector",
            straight("KQUAD"),
            q,
            before="&divide_elements name=Q, maximum_length=0.21 &end\n",
        )
        failures.append(
            discrepancy(canonical(by_length["q"])[0], [0.00017, -0.00011], [0.00051, -0.00033], 3e-14)
        )
        print(
            "controls: explicit K/N pieces, zero steering and both division commands pass; maximum_length selects three pieces"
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

