---
title: "TRK-103: Off-centre aperture_data windows are mirrored or rotated inside rolled KQUAD, KSEXT, CSBEND and CCBEND"
hide:
  - toc
---

# TRK-103 — Off-centre aperture_data windows are mirrored or rotated inside rolled KQUAD, KSEXT, CSBEND and CCBEND

| | |
|---|---|
| Code | [Elegant](../index.md) · Tracking |
| Priority | P2 |
| Failure | Wrong physics |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-01 on Elegant commit [`d67483e`](https://github.com/rtsoliday/elegant/commit/d67483e7887f), committed 2026-12-22 |
| Tags | <span class="bb-tag">partly-source-only</span> [?](../../methodology.md#tags) |
| Source | [aperture setup, src/multipole.c:1865–1924](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1865-L1924)<br>[order of subtraction and un-rotation, src/multipole.c:1926–1970](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1926-L1970)<br>[multipole caller, src/multipole.c:1166](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/multipole.c#L1166)<br>[CSBEND internal roll and setup, src/csbend.c:1275–1290](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L1275-L1290)<br>[CSRCSBEND internal roll and setup, src/csbend.c:3050–3071](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/csbend.c#L3050-L3071)<br>[CCBEND internal roll, src/ccbend.c:522–533](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L522-L533)<br>[CCBEND setup, src/ccbend.c:601](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/ccbend.c#L601)<br>[LGBEND setup, src/lgbend.c:441–443](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/lgbend.c#L441-L443)<br>[GPU limit check, src/gpu/gpu_cuda_runtime.cu:2327–2342](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L2327-L2342)<br>[GPU contour check, src/gpu/gpu_cuda_runtime.cu:3521–3535](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L3521-L3535)<br>[GPU LGBEND local aperture, src/gpu/gpu_cuda_runtime.cu:4230–4242](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/src/gpu/gpu_cuda_runtime.cu#L4230-L4242)<br>[aperture_input columns, doc/elegant.tex:1200–1208](https://github.com/rtsoliday/elegant/blob/d67483e7887f14cefe78f2aab327086bc31641a4/doc/elegant.tex#L1200-L1208) |

In `checkMultAperture`, the laboratory `aperture_data` center (`xCenter`, `yCenter`) is subtracted from particle coordinates before the element's computational roll is undone. Any nonzero roll—user `TILT` on `KQUAD`, `KSEXT`, `CSBEND`, or `CCBEND`, or the internal π roll of negative-angle `CSBEND` (`MALIGN_METHOD=0`) and `CCBEND`—rotates the interior aperture center by that angle in the laboratory frame. With `xCenter` = +3.000 mm and 5.000 mm half-widths (window −2.000 to +8.000 mm), straight rays at −1.000, +1.000, +4.000, +6.000, and +7.500 mm lie inside the window; a π roll loses +4.000, +6.000, and +7.500 mm, `TILT` = π/2 loses +6.000 and +7.500 mm, and `TILT` = π/4 loses +7.500 mm. Untilted elements, centered apertures, and negative `CSBEND` with `MALIGN_METHOD=1` preserve the window.

Run `python TRK-103.py` with [_elegant.py](../helpers/_elegant.py) in the same directory.

??? example "Reproducer: TRK-103.py"

    [Download TRK-103.py](TRK-103.py)

    ```python
    """TRK-103: Off-centre aperture_data windows are mirrored or rotated inside rolled KQUAD, KSEXT, CSBEND and CCBEND

    In `checkMultAperture`, the laboratory `aperture_data` center (`xCenter`, `yCenter`) is subtracted
    from particle coordinates before the element's computational roll is undone. Any nonzero roll—user
    `TILT` on `KQUAD`, `KSEXT`, `CSBEND`, or `CCBEND`, or the internal π roll of negative-angle `CSBEND`
    (`MALIGN_METHOD=0`) and `CCBEND`—rotates the interior aperture center by that angle in the
    laboratory frame. With `xCenter` = +3.000 mm and 5.000 mm half-widths (window −2.000 to +8.000 mm),
    straight rays at −1.000, +1.000, +4.000, +6.000, and +7.500 mm lie inside the window; a π roll loses
    +4.000, +6.000, and +7.500 mm, `TILT` = π/2 loses +6.000 and +7.500 mm, and `TILT` = π/4 loses
    +7.500 mm. Untilted elements, centered apertures, and negative `CSBEND` with `MALIGN_METHOD=1`
    preserve the window.

    The script tracks eight straight rays across an off-centre `aperture_data` window (+3 mm center,
    5 mm half-width) through rolled `KQUAD`, `KSEXT`, `CSBEND`, and `CCBEND` elements in serial Elegant
    (and 3-rank Pelegant with `--mpi`), including both `xCenter` and `yCenter` on negative `CSBEND`.
    Untilted elements, positive bends, negative `CSBEND` with `MALIGN_METHOD=1`, and a centered
    asymmetric 5×2 mm window inside a π/2-rolled `KQUAD` serve as controls.
    """

    from __future__ import annotations

    import math
    import sys

    import numpy as np
    from _elegant import modes, particles, run, verdict

    P0 = 2000.0
    # Aperture window centered at +3 mm with 5 mm half-width -> lab window (-2, +8) mm.
    CENTER = 3e-3
    HALF = 5e-3
    # Eight rays along the tested axis; exact lab-frame survivors are IDs 3..7 (-1, +1, +4, +6, +7.5 mm).
    POSITIONS = np.array([-6e-3, -4e-3, -1e-3, 1e-3, 4e-3, 6e-3, 7.5e-3, 9e-3])
    EXPECTED_IDS = [3, 4, 5, 6, 7]


    def aperture_sdds(xc: float, yc: float, xh: float, yh: float) -> str:
        return (
            "SDDS1\n"
            "&column name=s,type=double,units=m &end\n"
            "&column name=xHalfAperture,type=double,units=m &end\n"
            "&column name=yHalfAperture,type=double,units=m &end\n"
            "&column name=xCenter,type=double,units=m &end\n"
            "&column name=yCenter,type=double,units=m &end\n"
            "&data mode=ascii &end\n"
            "2\n"
            f"0.0 {xh!r} {yh!r} {xc!r} {yc!r}\n"
            f"1.0 {xh!r} {yh!r} {xc!r} {yc!r}\n"
        )


    def survivors(
        mode: str,
        elem_def: str,
        *,
        xc: float = CENTER,
        yc: float = 0.0,
        xh: float = HALF,
        yh: float = HALF,
        axis: str = "x",
        coords: np.ndarray | None = None,
    ) -> list[int]:
        if coords is None:
            n = len(POSITIONS)
            x = POSITIONS if axis == "x" else np.zeros(n)
            y = POSITIONS if axis == "y" else np.zeros(n)
        else:
            n = len(coords)
            x, y = coords[:, 0], coords[:, 1]
        beam = {
            "x": x,
            "xp": np.zeros(n),
            "y": y,
            "yp": np.zeros(n),
            "t": np.zeros(n),
            "p": np.full(n, P0),
            "particleID": np.arange(1, n + 1),
        }
        lte = f"M: {elem_def}\nBL: LINE=(M)\n"
        ele = (
            "&global_settings echo_namelists=0 &end\n"
            f"&run_setup lattice=lattice.lte,use_beamline=BL,p_central={P0!r},output=out.sdds &end\n"
            "&aperture_input input=ap.sdds &end\n"
            "&run_control n_steps=1,n_passes=1 &end\n"
            "&sdds_beam input=beam.sdds &end\n"
            "&track &end\n"
        )
        res = run(
            {"lattice.lte": lte, "run.ele": ele, "ap.sdds": aperture_sdds(xc, yc, xh, yh)},
            mode,
            {"beam.sdds": beam},
        )
        out = particles(res["out.sdds"])
        return [int(pid) for pid in out["particleID"]]


    def main() -> None:
        defect = False
        print(
            f"aperture_data center=+{CENTER * 1e3:g} mm, half-width={HALF * 1e3:g} mm "
            f"(lab window (-2, +8) mm); rays (mm)={np.round(POSITIONS * 1e3, 1).tolist()}, "
            f"expected survivors={EXPECTED_IDS}"
        )
        for mode in modes():
            # Lab-frame intent check: centered asymmetric window (5 mm x 2 mm) in a pi/2-rolled KQUAD
            # keeps (4 mm, 0) and drops (0, 4 mm), confirming aperture_data is in the lab frame.
            asym_coords = np.array([[4e-3, 0.0], [-4e-3, 0.0], [0.0, 4e-3], [0.0, -4e-3]])
            asym_ids = survivors(
                mode,
                f"KQUAD,L=0.2,K1=0,N_SLICES=8,TILT={math.pi / 2!r}",
                xc=0.0,
                yc=0.0,
                xh=5e-3,
                yh=2e-3,
                coords=asym_coords,
            )
            if asym_ids != [1, 2]:
                sys.exit(f"{mode} centered asymmetric lab-frame control failed: got {asym_ids}")
            print(
                f"{mode} control centered 5x2 mm window in KQUAD TILT=pi/2: "
                f"survivors={asym_ids} expected=[1, 2] (lab frame)"
            )

            # Unrolled controls (all give EXPECTED_IDS).
            controls = [
                ("KQUAD TILT=0", "KQUAD,L=0.2,K1=0,N_SLICES=8"),
                ("KSEXT TILT=0", "KSEXT,L=0.2,K2=0,N_SLICES=8"),
                ("CSBEND +1mrad method=0", "CSBEND,L=0.2,ANGLE=1e-3,N_SLICES=8,MALIGN_METHOD=0"),
                ("CSBEND -1mrad method=1", "CSBEND,L=0.2,ANGLE=-1e-3,N_SLICES=8,MALIGN_METHOD=1"),
                (
                    "CCBEND +1mrad",
                    "CCBEND,L=0.2,ANGLE=1e-3,N_SLICES=8,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,EDGE_ORDER=0",
                ),
            ]
            for label, edef in controls:
                obs = survivors(mode, edef)
                if obs != EXPECTED_IDS:
                    sys.exit(f"{mode} control {label}: observed={obs} expected={EXPECTED_IDS}")
            print(f"{mode} controls (untilted KQUAD/KSEXT, +CSBEND, -CSBEND method=1, +CCBEND): all {EXPECTED_IDS}")

            # Defect cases: any nonzero computational roll (internal pi or user TILT) rotates xCenter/yCenter.
            cases = [
                ("CSBEND -1mrad method=0 (xCenter)", "CSBEND,L=0.2,ANGLE=-1e-3,N_SLICES=8,MALIGN_METHOD=0", "x"),
                ("CSBEND -1mrad method=0 (yCenter)", "CSBEND,L=0.2,ANGLE=-1e-3,N_SLICES=8,MALIGN_METHOD=0", "y"),
                (
                    "CCBEND -1mrad (xCenter)",
                    "CCBEND,L=0.2,ANGLE=-1e-3,N_SLICES=8,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,EDGE_ORDER=0",
                    "x",
                ),
                ("KQUAD TILT=pi/4", f"KQUAD,L=0.2,K1=0,N_SLICES=8,TILT={math.pi / 4!r}", "x"),
                ("KQUAD TILT=pi/2", f"KQUAD,L=0.2,K1=0,N_SLICES=8,TILT={math.pi / 2!r}", "x"),
                ("KQUAD TILT=pi", f"KQUAD,L=0.2,K1=0,N_SLICES=8,TILT={math.pi!r}", "x"),
                ("KSEXT TILT=pi/2", f"KSEXT,L=0.2,K2=0,N_SLICES=8,TILT={math.pi / 2!r}", "x"),
                (
                    "CSBEND +1mrad TILT=pi/2 method=1",
                    f"CSBEND,L=0.2,ANGLE=1e-3,N_SLICES=8,MALIGN_METHOD=1,TILT={math.pi / 2!r}",
                    "x",
                ),
                (
                    "CCBEND +1mrad TILT=pi/2",
                    f"CCBEND,L=0.2,ANGLE=1e-3,N_SLICES=8,OPTIMIZE_FSE=0,OPTIMIZE_DX=0,EDGE_ORDER=0,TILT={math.pi / 2!r}",
                    "x",
                ),
            ]
            for label, edef, axis in cases:
                xc, yc = (CENTER, 0.0) if axis == "x" else (0.0, CENTER)
                obs = survivors(mode, edef, xc=xc, yc=yc, axis=axis)
                print(f"{mode} {label}: survivors={obs} expected={EXPECTED_IDS}")
                defect |= obs != EXPECTED_IDS

        verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial |
| Confirmed | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |
| Confirmed | <span class="bb-nowrap">`gemini-4-neon-xhigh`</span> |  | <span class="bb-nowrap">2027-01-01</span> | master (`d67483e7887f`), source with SDDS 49c8c828c60e, CPU, serial and 3-rank Pelegant |

