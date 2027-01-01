---
title: "TRK-21: An rfcavity without freq in a zero-length sequence sets particle pt to NaN"
hide:
  - toc
---

# TRK-21 — An `rfcavity` without `freq` in a zero-length sequence sets particle `pt` to NaN

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_etrck.mad#L3267-L3276`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_etrck.mad#L3267-L3276)<br>[`madl_dynmap.mad#L1526-L1551`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_dynmap.mad#L1526-L1551)<br>[`mad_gen_elements.rst#L546`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_elements.rst#L546)<br>[`mad_phy_dynmap.rst#L81-L83`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_phy_dynmap.rst#L81-L83) |

In a sequence of zero length, a thin `rfcavity` with its default `freq=0` and zero
voltage sets the energy deviation `pt` of every tracked particle to NaN. When `freq` is omitted,
`track` computes it from the harmonic number divided by the sequence length, producing 0/0, and the
kick adds zero times `sin(NaN)` to `pt`. At zero voltage the kick vanishes, so a 3 GeV/c electron
entering at `pt = 10⁻³` should leave with `pt = 10⁻³`, as it does when `freq=100` MHz is set or
when the sequence has length 1 m. No warning is printed and the particle is not marked as lost.

Run `python TRK-21.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-21.py"

    [Download TRK-21.py](TRK-21.py)

    ```python
    """TRK-21: An `rfcavity` without `freq` in a zero-length sequence sets particle `pt` to NaN

    In a sequence of zero length, a thin `rfcavity` with its default `freq=0` and zero voltage sets the
    energy deviation `pt` of every tracked particle to NaN. When `freq` is omitted, `track` computes it
    from the harmonic number divided by the sequence length, producing 0/0, and the kick adds zero
    times `sin(NaN)` to `pt`. At zero voltage the kick vanishes, so a 3 GeV/c electron entering at
    `pt = 10⁻³` should leave with `pt = 10⁻³`, as it does when `freq=100` MHz is set or when the
    sequence has length 1 m. No warning is printed and the particle is not marked as lost.

    The script tracks a 3 GeV/c electron through a thin, zero-voltage `rfcavity` in sequences of length
    0 and 1 m, with `freq=0` and `freq=100` MHz. Without voltage the kick is zero for any frequency, so
    `pt` must remain `10⁻³`. The 1 m sequence and the cavity with explicit `freq=100` MHz are the
    control cases.
    """

    import sys

    import _madng

    PT0 = 1e-3  # entry pt, with t = 0.02 m

    SCRIPT = r"""
    local beam, sequence, track in MAD
    local rfcavity in MAD.element
    local printf in MAD.utility
    local b = beam { particle='electron', pc=3 }
    local function run (key, l, freq)
      local e = rfcavity 'rf' { at=0, volt=0, freq=freq }
      local s = sequence { l=l, refer='entry', e }
      local _, m = track { sequence=s, beam=b, X0={t=0.02, pt=1e-3}, save=false }
      printf("%s_n = %d\n%s_pt = %.17g\n", key, m.npar, key, m[1].pt)
    end
    run('metre_default', 1, 0)
    run('zero_freq100' , 0, 100)
    run('zero_default' , 0, 0)
    """


    def main() -> None:
        print(_madng.mad_version())
        run = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(run["stdout"], finite=False)  # the claim is a NaN

        def show(key, label):
            pt, n = o[f"{key}_pt"], o[f"{key}_n"]
            ok = n == 1 and pt == PT0
            print(
                f"{label}: observed pt = {pt:.4g}, {n:.0f} tracked, "
                f"expected pt = {PT0:g} (no voltage, no kick), {'agrees' if ok else 'off'}"
            )
            return ok

        print("Control cases:")
        controls = [
            show("metre_default", "rfcavity, 0 MV, freq=0, sequence of 1 m"),
            show("zero_freq100", "rfcavity, 0 MV, freq=100 MHz, sequence of 0 m"),
        ]
        if not all(controls):
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("Sequence of zero length without frequency:")
        ok = show("zero_default", "rfcavity, 0 MV, freq=0, sequence of 0 m")
        print(f"Messages on stderr: {run['stderr'].strip() or 'none'}")
        _madng.verdict(not ok)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed<br><small class="bb-scope">also `rfmultipole`, `crabcavity`, `harmon` and nonzero voltage</small> | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

