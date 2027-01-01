---
title: "IO-05: sequence:misalign applies a per-index table without a list part as empty uniform misalignment"
hide:
  - toc
---

# IO-05 — `sequence:misalign` applies a per-index table without a list part as empty uniform misalignment

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Silent wrong result |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_sequence.mad#L1245-L1330`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1245-L1330)<br>[`madl_sequence.mad#L1237-L1243`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_sequence.mad#L1237-L1243)<br>[`mad_gen_sequence.rst#L221-L225`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_sequence.rst#L221-L225) |

Passing a sparse per-index table such as `{[3] = {dx = 5e-3}}` to `sequence:misalign` silently drops
the offset and erases existing alignment errors on all filtered elements. `misalign` selects uniform
versus per-index mode by testing `#mis == 0`, so tables omitting index 1 (`$start`, never
misaligned) can enter the uniform branch, where absent `dx`–`dpsi` fields overwrite every filtered
element with an empty table. In a 10 m line with a 1 m quadrupole (normalized gradient k₁ = 0.8 m⁻²)
at index 3, `{[3] = {dx = 5e-3}}` leaves an on-axis ray at horizontal exit position x = 0 instead of
19.31 mm. Populating index 1 (such as `{[1] = false, [3] = {dx = 5e-3}}`) applies the offset.

Run `python IO-05.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-05.py"

    [Download IO-05.py](IO-05.py)

    ```python
    """IO-05: `sequence:misalign` applies a per-index table without a list part as empty uniform misalignment

    Passing a sparse per-index table such as `{[3] = {dx = 5e-3}}` to `sequence:misalign` silently drops
    the offset and erases existing alignment errors on all filtered elements. `misalign` selects uniform
    versus per-index mode by testing `#mis == 0`, so tables omitting index 1 (`$start`, never
    misaligned) can enter the uniform branch, where absent `dx`–`dpsi` fields overwrite every filtered
    element with an empty table. In a 10 m line with a 1 m quadrupole (normalized gradient k₁ = 0.8 m⁻²)
    at index 3, `{[3] = {dx = 5e-3}}` leaves an on-axis ray at horizontal exit position x = 0 instead of
    19.31 mm. Populating index 1 (such as `{[1] = false, [3] = {dx = 5e-3}}`) applies the offset.

    The script builds a 10 m line whose third element is a 1 m, `k1 = 0.8 m^-2` quadrupole at `s = 4 m`,
    applies `misalign` with `{[3] = {dx = 5e-3}}` (both on a clean line and after setting `dx = 3e-3` on
    element 5), and tracks an on-axis ray with `misalign = true`. Controls apply the same offset via
    `{[1] = false, [3] = {dx = 5e-3}}`, via permanent element placement `misalign = {dx = 5e-3}`, and
    via a dense index-2..5 table whose Lua length is nonzero.
    """

    import math
    import sys

    import _madng

    K1 = 0.8
    L_QUAD = 1.0
    L_DRIFT = 5.0
    DX = 5e-3

    SCRIPT = r"""
    local sequence, quadrupole in MAD.element
    local beam, track in MAD
    local printf in MAD.utility

    local function out (k, v) printf("%s = %.17g\n", k, v) end
    local function mkseq (q2_place)
      return sequence 'line' { l=10, refer='entry',
        quadrupole 'q1' { l=1, at=1, k1=0 },
        quadrupole 'q2' { l=1, at=4, k1=0.8, misalign=q2_place },
        quadrupole 'q3' { l=1, at=6, k1=0 },
        quadrupole 'q4' { l=1, at=8, k1=0 } }
    end
    local function end_x (s, use_err)
      local t = track { sequence=s, beam=beam {}, X0={ 0, 0, 0, 0, 0, 0 }, misalign=use_err }
      return t[#t].x
    end

    -- Control 1: permanent placement on q2 (independent code path)
    local s_place = mkseq { dx=5e-3 }
    out("ctrl_place_x", end_x(s_place, false))

    -- Control 2: index 1 filled so #algn > 0
    local s_idx1 = mkseq()
    local t_idx1 = { [1]=false, [3]={ dx=5e-3 } }
    out("ctrl_idx1_len", #t_idx1)
    s_idx1:misalign(t_idx1)
    out("ctrl_idx1_q2dx", (s_idx1:ealign(3) and s_idx1:ealign(3).dx) or 0)
    out("ctrl_idx1_x", end_x(s_idx1, true))

    -- Control 3: index 1 omitted, yet LuaJIT gives # == 5 for keys 2..5
    local s_2to5 = mkseq()
    local t_2to5 = { [2]=false, [3]={ dx=5e-3 }, [4]=false, [5]=false }
    out("ctrl_2to5_len", #t_2to5)
    s_2to5:misalign(t_2to5)
    out("ctrl_2to5_x", end_x(s_2to5, true))

    -- Defect 1: sparse per-index table {[3] = {dx = 5e-3}} has # == 0
    local s_sparse = mkseq()
    local t_sparse = { [3]={ dx=5e-3 } }
    out("sparse_len", #t_sparse)
    s_sparse:misalign(t_sparse)
    out("sparse_q2dx", (s_sparse:ealign(3) and s_sparse:ealign(3).dx) or 0)
    out("sparse_x", end_x(s_sparse, true))

    -- Defect 2: pre-existing alignment error on q4 (index 5) is erased
    local s_erase = mkseq()
    s_erase:misalign({ dx=3e-3 }, { 5, 5, 'idx' })
    out("erase_before_q4dx", s_erase:ealign(5).dx)
    s_erase:misalign({ [3]={ dx=5e-3 } })
    out("erase_after_q2dx", (s_erase:ealign(3) and s_erase:ealign(3).dx) or 0)
    out("erase_after_q4dx", (s_erase:ealign(5) and s_erase:ealign(5).dx) or 0)
    """


    def main() -> None:
        print(_madng.mad_version())
        o = _madng.parse_kv(_madng.run_mad(SCRIPT)["stdout"])

        # Paraxial thick-quadrupole displacement + 5 m drift (exact drift has a 5.5e-6 px^2 correction):
        # x_exit = dx*(1 - cos(w*L)) + L_drift * dx*w*sin(w*L), w = sqrt(k1)
        w = math.sqrt(K1)
        x_paraxial = DX * (1.0 - math.cos(w * L_QUAD)) + L_DRIFT * DX * w * math.sin(w * L_QUAD)
        x_exact_ref = o["ctrl_place_x"]

        print("Control cases:")
        controls = [
            (
                "element placement q2 exit x [m]",
                x_exact_ref,
                x_paraxial,
                "paraxial thick-quad + 5 m drift",
            ),
            ("{[1]=false, [3]={dx=5e-3}} q2 dx [m]", o["ctrl_idx1_q2dx"], DX, "specified offset"),
            (
                "{[1]=false, [3]={dx=5e-3}} exit x [m]",
                o["ctrl_idx1_x"],
                x_exact_ref,
                "placement control",
            ),
            (
                "{[2..5]} (no index 1, #=5) exit x [m]",
                o["ctrl_2to5_x"],
                x_exact_ref,
                "placement control",
            ),
            (
                "pre-existing q4 dx before sparse call [m]",
                o["erase_before_q4dx"],
                3e-3,
                "initial alignment error",
            ),
        ]
        # First control compared to paraxial formula within 1e-4 relative; exact controls within 1e-12
        ctrl_bad = _madng.report(controls[:1], rtol=1e-4, atol=0) or _madng.report(
            controls[1:], rtol=0, atol=1e-12
        )
        if ctrl_bad:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")

        print(
            f"Lua lengths: #{{[1]=false,[3]=...}}={o['ctrl_idx1_len']:g}, #{{[2..5]}}={o['ctrl_2to5_len']:g}, #{{[3]=...}}={o['sparse_len']:g}"
        )
        print("Sparse per-index table {[3]={dx=5e-3}}:")
        cases = [
            ("sparse q2 dx [m]", o["sparse_q2dx"], DX, "entry for index 3"),
            ("sparse exit x [m]", o["sparse_x"], x_exact_ref, "placement control"),
            ("sparse overwrites q2 dx [m]", o["erase_after_q2dx"], DX, "entry for index 3"),
            (
                "sparse preserves untouched q4 dx [m]",
                o["erase_after_q4dx"],
                3e-3,
                "index 5 absent from sparse table",
            ),
        ]
        defect = _madng.report(cases, rtol=0, atol=1e-12)
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

