---
title: "TRK-04: Coarse-slicing DKD warning attributes element method overrides to the command"
hide:
  - toc
---

# TRK-04 — Coarse-slicing DKD warning attributes element method overrides to the command

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P5 |
| Failure | Documentation or example mismatch |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L118-L138`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L118-L138)<br>[`madl_etrck.mad#L1656-L1671`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1656-L1671)<br>[`madl_etrck.mad#L2512-L2527`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L2512-L2527)<br>[`madl_etrck.mad#L1626-L1650`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L1626-L1650)<br>[`mad_cmd_track.rst#L137-L146`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_cmd_track.rst#L137-L146) |

When `track` warns that a gradient is integrated too coarsely under the `DKD` model,
the message attributes the kept method to `"command (DKD)"` even when `method` is set on the
element. For a 1 m `sbend` (`k1 = 0.09` m⁻², `nslice = 1`, `mthtol = false`), setting element
`method = 2` with command `model = 'DKD', method = 8`, or element `model = 'DKD', method = 2` with
command `model = 'TKT', method = 8`, prints `"for method 2 of the command (DKD)"` instead of
`"of the element"`. The tracked map and recommended `nslice = 15` use method 2 as documented. When
the effective model is `TKT`, the warning prints `"of the element"`.

Run `python TRK-04.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-04.py"

    [Download TRK-04.py](TRK-04.py)

    ```python
    """TRK-04: Coarse-slicing DKD warning attributes element method overrides to the command

    When `track` warns that a gradient is integrated too coarsely under the `DKD` model, the message
    attributes the kept method to `"command (DKD)"` even when `method` is set on the element. For a 1 m
    `sbend` (`k1 = 0.09` m⁻², `nslice = 1`, `mthtol = false`), setting element `method = 2` with command
    `model = 'DKD', method = 8`, or element `model = 'DKD', method = 2` with command `model = 'TKT',
    method = 8`, prints `"for method 2 of the command (DKD)"` instead of `"of the element"`. The tracked
    map and recommended `nslice = 15` use method 2 as documented. When the effective model is `TKT`, the
    warning prints `"of the element"`.

    The script tracks an order-1 damap through a 1 m `sbend` (`k1 = 0.09` m⁻², `angle = 0.01`,
    `nslice = 1`, `mthtol = false`) for both misattributed `DKD` element overrides and three control
    cases (command `DKD` method 2, element `TKT` method 2 under command `DKD` method 8, and command
    `DKD` method 8). It verifies that the tracked transfer matrices and recommended `nslice = 15`
    (`ceil(sqrt(0.09) / 0.02)`) match method 2 while checking the attribution phrase in each warning.
    """

    from __future__ import annotations

    import math
    import re
    import sys

    import _madng

    # Expected recommendation: phase sqrt(|k1|)*l = sqrt(0.09)*1 = 0.3, method-2 bound 0.02 (mthtol=false).
    K1, L_SBEND, BND_M2 = 0.09, 1.0, 0.02
    EXPECTED_NSLICE = math.ceil(math.sqrt(K1) * L_SBEND / BND_M2)  # 15

    SCRIPT = r"""
    local function trial(id, cm, cn, em, en)
      local b = MAD.element.sbend(id, { l=1, k1=0.09, angle=0.01, fringe=0, model=em, method=en })
      io.stderr:write("== " .. id .. "\n")
      local _, m = MAD.track {
        sequence = MAD.sequence { b },
        beam = MAD.beam { particle='proton', energy=50 },
        model = cm, method = cn, nslice = 1, mthtol = false, mapdef = 1, save = false,
      }
      local mat = m[1]:get1()
      MAD.utility.printf("%s_wgrd = %.17g\n", id, m.wgrd or 0)
      MAD.utility.printf("%s_R21 = %.17g\n", id, mat:get(2, 1))
      return mat
    end

    local m_mixed  = trial("mixed",    "DKD", 8, nil,   2)
    local m_locdkd = trial("localDKD", "TKT", 8, "DKD", 2)
    local m_cmd2   = trial("cmdDKD2",  "DKD", 2, nil,   nil)
    trial("localTKT", "DKD", 8, "TKT", 2)
    local m_cmd8   = trial("cmdDKD8",  "DKD", 8, nil,   nil)

    MAD.utility.printf("diff_mixed_cmd2 = %.17g\n", (m_mixed - m_cmd2):maxabs())
    MAD.utility.printf("diff_locdkd_cmd2 = %.17g\n", (m_locdkd - m_cmd2):maxabs())
    MAD.utility.printf("diff_mixed_cmd8 = %.17g\n", (m_mixed - m_cmd8):maxabs())
    """

    ATTR_RE = re.compile(r"for method (\d+) of the (.+?) \(k1:")


    def extract_warnings(stderr: str) -> dict[str, str]:
        sections: dict[str, str] = {}
        current = None
        for line in stderr.splitlines():
            if line.startswith("== "):
                current = line[3:].strip()
                sections[current] = ""
            elif current is not None and line.strip():
                sections[current] = (sections[current] + " " + line.strip()).strip()
        return sections


    def attribution(warn_text: str) -> str:
        m = ATTR_RE.search(warn_text)
        return f"method {m.group(1)} of the {m.group(2).strip()}" if m else "(no warning)"


    def main() -> None:
        print(_madng.mad_version())
        res = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(res["stdout"])
        warns = extract_warnings(res["stderr"])

        # Controls: maps match DKD method 2 (and differ from DKD method 8), nslice=15, control warnings exact.
        c_maps = (
            o["diff_mixed_cmd2"] == 0.0 and o["diff_locdkd_cmd2"] == 0.0 and o["diff_mixed_cmd8"] > 1e-3
        )
        c_nslice = (
            all(
                int(o[f"{k}_wgrd"]) == EXPECTED_NSLICE
                for k in ("mixed", "localDKD", "cmdDKD2", "localTKT")
            )
            and int(o["cmdDKD8_wgrd"]) == 0
        )
        w_cmd2 = attribution(warns["cmdDKD2"])
        w_loctkt = attribution(warns["localTKT"])
        w_cmd8 = attribution(warns["cmdDKD8"])
        c_cmd2 = (
            w_cmd2 == "method 2 of the command (DKD)"
            and f"nslice={EXPECTED_NSLICE}" in warns["cmdDKD2"]
        )
        c_loctkt = (
            w_loctkt == "method 2 of the element" and f"nslice={EXPECTED_NSLICE}" in warns["localTKT"]
        )
        c_cmd8 = w_cmd8 == "(no warning)"

        print("Control cases:")
        print(
            f"element method=2 map vs DKD/2 and DKD/8: observed maxabs {o['diff_mixed_cmd2']:.3g} (vs DKD/2), "
            f"{o['diff_mixed_cmd8']:.4g} (vs DKD/8), expected 0 vs DKD/2 and >0 vs DKD/8 "
            f"(element method=2 overrides command method=8), {'agrees' if c_maps else 'off'}"
        )
        print(
            f"recommended nslice (ceil(sqrt(0.09)/0.02)): observed {int(o['mixed_wgrd'])}, "
            f"expected {EXPECTED_NSLICE} (method-2 bound 0.02 at mthtol=false), "
            f"{'agrees' if c_nslice else 'off'}"
        )
        print(
            f"command DKD/2 (inherited on element): observed {w_cmd2!r}, "
            f"expected 'method 2 of the command (DKD)' (manual track method rule), "
            f"{'agrees' if c_cmd2 else 'off'}"
        )
        print(
            f"command DKD/8, element TKT/2: observed {w_loctkt!r}, "
            f"expected 'method 2 of the element' (manual track method rule), "
            f"{'agrees' if c_loctkt else 'off'}"
        )
        print(
            f"command DKD/8 (no element override): observed {w_cmd8!r}, "
            f"expected '(no warning)' (phase 0.3 <= method-8 bound 0.7), "
            f"{'agrees' if c_cmd8 else 'off'}"
        )
        if not (c_maps and c_nslice and c_cmd2 and c_loctkt and c_cmd8):
            sys.exit("A control case failed; the comparison is invalid.")

        # Defect cases: element method=2 overrides under effective DKD model.
        print("Element method overrides under DKD:")
        defect = False
        for key, label in (
            ("mixed", "command DKD/8, element method=2"),
            ("localDKD", "command TKT/8, element model='DKD', method=2"),
        ):
            obs = attribution(warns[key])
            exp = "method 2 of the element"
            agrees = obs == exp
            defect = defect or not agrees
            print(
                f"{label}: observed {obs!r}, expected {exp!r} "
                f"(manual distinguishes element overrides from command DKD), "
                f"{'agrees' if agrees else 'off'}"
            )

        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

