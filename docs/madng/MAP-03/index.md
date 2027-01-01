---
title: "MAP-03: Parametric pinv reads past its selection array"
hide:
  - toc
---

# MAP-03 — Parametric `pinv` reads past its selection array

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_damap.mad#L645-L665`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_damap.mad#L645-L665)<br>[`madl_damap.mad#L48`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_damap.mad#L48)<br>[`madl_damap.mad#L1352`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_damap.mad#L1352)<br>[`madl_damap.mad#L128-L140`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_damap.mad#L128-L140)<br>[`mad_tpsa_minv.c#L190-L194`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa_minv.c#L190-L194)<br>[`mad_ctpsa_minv.c#L19-L20`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_ctpsa_minv.c#L19-L20)<br>[`mad_tpsa_minv.c#L43-L58`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa_minv.c#L43-L58)<br>[`mad_tpsa.h#L214`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_tpsa.h#L214)<br>[`mad_ctpsa.h#L280`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_ctpsa.h#L280) |

Calling `damap:pinv` or `cdamap:pinv` on a map with np > 0 parameters causes
`mad_tpsa_pminv` (or `mad_ctpsa_pminv`) to read np integers past its selection array. The Lua
wrappers allocate nv slots (the number of variables), while `check_minv` indexes
`select[0 .. nv + np − 1]` as declared in the C header. Placing the allocated buffer flush against
an unreadable guard page triggers SIGSEGV on real and complex 4D maps for np = 1 and np = 3,
whereas allocating nv + np slots succeeds with zero residual. Maps with np = 0 are unaffected, and
computed coefficients stay unchanged because `minv` repeats the parameter check unconditionally.

Run `python MAP-03.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-03.py"

    [Download MAP-03.py](MAP-03.py)

    ```python
    """MAP-03: Parametric `pinv` reads past its selection array

    Calling `damap:pinv` or `cdamap:pinv` on a map with np > 0 parameters causes `mad_tpsa_pminv` (or
    `mad_ctpsa_pminv`) to read np integers past its selection array. The Lua wrappers allocate nv slots
    (the number of variables), while `check_minv` indexes `select[0 .. nv + np − 1]` as declared in the
    C header. Placing the allocated buffer flush against an unreadable guard page triggers SIGSEGV on
    real and complex 4D maps for np = 1 and np = 3, whereas allocating nv + np slots succeeds with zero
    residual. Maps with np = 0 are unaffected, and computed coefficients stay unchanged because `minv`
    repeats the parameter check unconditionally.

    Setup: Requires Linux x86-64; the script uses `mmap` and `mprotect` via LuaJIT FFI to place the
    `int_arr` selection buffer flush against a `PROT_NONE` guard page.

    For real (`damap`) and complex (`cdamap`) 4D maps with np = 0, 1, and 3 parameters, the script
    computes a reference partial inverse, replaces the `int_arr` upvalue of `pinv` with a guard-page
    allocator, and re-runs `pinv`. Controls verify that np = 0 and an explicit nv + np slot allocation
    complete with zero residual against the reference, while the stock nv-slot allocation faults with
    `error:SIGSEGV` for np > 0.
    """

    import mmap
    import platform
    import sys

    import _madng

    CASE_TEMPLATE = r"""
    local ffi = require 'ffi'
    ffi.cdef [[
    void *mmap(void *addr, size_t len, int prot, int flags, int fd, long off);
    int   mprotect(void *addr, size_t len, int prot);
    ]]
    local PS = {pagesize}
    -- PROT_READ|PROT_WRITE = 3, MAP_PRIVATE|MAP_ANONYMOUS = 0x22 on Linux x86-64
    local raw = ffi.C.mmap(nil, 2*PS, 3, 0x22, -1, 0)
    assert(ffi.cast('intptr_t', raw) ~= -1, "mmap failed")
    local base = ffi.cast('char*', raw)
    assert(ffi.C.mprotect(base + PS, PS, 0) == 0, "mprotect failed") -- second page: PROT_NONE

    local nv, np, mo = 4, {np}, 3
    local nn = nv + np
    local ctor = '{kind}' == 'complex' and MAD.cdamap or MAD.damap
    local M = ctor {{ nv=nv, np=np, mo=mo, po=1 }}

    local x, px, y, py = M[1], M[2], M[3], M[4]
    M[1] = x + 0.1*x*x + 0.2*y*px
    M[2] = px + 0.3*x*x
    M[3] = y + 0.05*x*px
    M[4] = py
    if np > 0 then M[1] = M[1] + 0.01*M[nv+1] end
    local sel = {{ true, true, false, false }}
    local R0 = M:pinv(sel)

    -- Intercept MR.pinv / MC.pinv's int_arr allocator and place the buffer right before the guard page.
    local f = M.pinv
    local found = false
    for i=1,20 do
      local name = debug.getupvalue(f, i)
      if name == nil then break end
      if name == 'int_arr' then
        debug.setupvalue(f, i, function (n)
          local alloc = '{slots}' == 'nn' and nn or n
          io.write(string.format("req = %d\nalloc = %d\n", n, alloc))
          io.flush()
          local p = ffi.cast('int*', base + PS - 4*alloc)
          for j=0,alloc-1 do p[j] = 0 end
          return p
        end)
        found = true
      end
    end
    assert(found, "int_arr upvalue not found")

    local R = M:pinv(sel)
    local d = 0
    for i=1,nv do d = math.max(d, (R[i] - R0[i]):norm()) end
    io.write(string.format("max_diff = %.17g\n", d))
    """


    def run_case(kind: str, np: int, slots: str) -> dict:
        script = CASE_TEMPLATE.format(pagesize=mmap.PAGESIZE, kind=kind, np=np, slots=slots)
        return _madng.run_mad(script, check=False)


    def main() -> None:
        if sys.platform != "linux" or platform.machine() not in ("x86_64", "AMD64"):
            sys.exit(f"Linux x86-64 required (got {sys.platform} / {platform.machine()}).")
        print(_madng.mad_version())

        control_specs = [
            ("real", 0, "nv"),
            ("real", 1, "nn"),
            ("real", 3, "nn"),
            ("complex", 0, "nv"),
            ("complex", 1, "nn"),
            ("complex", 3, "nn"),
        ]
        print("Control cases:")
        for kind, np, slots in control_specs:
            res = run_case(kind, np, slots)
            if res["returncode"] != 0:
                sys.exit(f"Control {kind} np={np} ({slots}) failed unexpectedly:\n{res['log']}")
            kv = _madng.parse_kv(res["stdout"])
            diff = kv["max_diff"]
            ok = diff == 0.0
            print(
                f"{kind:7s} np={np} ({slots}-slot buffer, requested {int(kv['req'])}): "
                f"exit {res['returncode']}, max_diff {diff:.3e}, expected exit 0 and 0 diff, "
                f"{'agrees' if ok else 'off'}"
            )
            if not ok:
                sys.exit("A control case disagrees with its reference; the comparison is invalid.")

        defect_specs = [
            ("real", 1, "nv"),
            ("real", 3, "nv"),
            ("complex", 1, "nv"),
            ("complex", 3, "nv"),
        ]
        print("Stock nv-slot allocation against guard page:")
        reproduced = True
        for kind, np, slots in defect_specs:
            res = run_case(kind, np, slots)
            kv = _madng.parse_kv(res["stdout"])
            segv = res["returncode"] != 0 and "error:SIGSEGV" in res["stderr"]
            reproduced = reproduced and segv
            status = "SIGSEGV" if segv else f"exit {res['returncode']}"
            print(
                f"{kind:7s} np={np} (nv-slot buffer, requested {int(kv['req'])}, nn={4 + np}): "
                f"observed {status}, expected exit 0 (C contract requires nn={4 + np} slots), "
                f"{'off' if segv else 'agrees'}"
            )
        _madng.verdict(reproduced)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source read (src/madl_damap.mad, src/mad_tpsa_minv.c) |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

