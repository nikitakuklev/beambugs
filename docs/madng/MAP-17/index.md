---
title: "MAP-17: damap:write appends .dat while damap:read does not, so the same filename fails or reads a different file"
hide:
  - toc
---

# MAP-17 — `damap:write` appends `.dat` while `damap:read` does not, so the same filename fails or reads a different file

| | |
|---|---|
| Code | [MAD-NG](../index.md) · GTPSA, maps and normal forms |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Tags | <span class="bb-tag">contract-unsettled</span> [?](../../methodology.md#tags) |
| Source | [`madl_damap.mad#L1284-L1305`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_damap.mad#L1284-L1305)<br>[`madl_damap.mad#L1311-L1319`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_damap.mad#L1311-L1319)<br>[`madl_gutil.mad#L296-L320`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gutil.mad#L296-L320)<br>[`mad_mod_miscfuns.rst#L31-L33`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_miscfuns.rst#L31-L33)<br>[`madl_gtpsa.mad#L2061`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gtpsa.mad#L2061)<br>[`madl_gtpsa.mad#L2089`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gtpsa.mad#L2089)<br>[`madl_matrix.mad#L3271`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L3271)<br>[`madl_matrix.mad#L3309`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_matrix.mad#L3309)<br>[`mad_mod_diffmap.rst#L281-L285`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_diffmap.rst#L281-L285) |

`damap:write(file)` appends `.dat` to a filename that does not end with it, while
`damap:read(file)` opens the name as given, so a map cannot be read back under the name it was
written with. Writing a map with coefficient −1.125 via `m:write('scan.out')` creates
`scan.out.dat`, so `m:read('scan.out')` stops with `unable to open DA map file in read mode`. If an
older map with coefficient 2.75 already exists at `scan.out`, `read` silently returns 2.75 instead of
−1.125. Both `write` and `read` append `.dat` for a GTPSA and for a matrix. Passing `scan.out.dat`
to `damap:read` returns the right map.

Run `python MAP-17.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: MAP-17.py"

    [Download MAP-17.py](MAP-17.py)

    ```python
    """MAP-17: `damap:write` appends `.dat` while `damap:read` does not, so the same filename fails or reads a different file

    `damap:write(file)` appends `.dat` to a filename that does not end with it, while `damap:read(file)`
    opens the name as given, so a map cannot be read back under the name it was written with. Writing a
    map with coefficient −1.125 via `m:write('scan.out')` creates `scan.out.dat`, so
    `m:read('scan.out')` stops with `unable to open DA map file in read mode`. If an older map with
    coefficient 2.75 already exists at `scan.out`, `read` silently returns 2.75 instead of −1.125. Both
    `write` and `read` append `.dat` for a GTPSA and for a matrix. Passing `scan.out.dat` to
    `damap:read` returns the right map.

    The script writes a map with coefficient −1.125 under the name `scan.out`, reads it back under that
    name, then places an older map with coefficient 2.75 in a file named exactly `scan.out` and repeats
    the write and the read. The expected coefficient is the one just written. Reading `scan.out.dat`, and
    the write and read of a GTPSA and of a matrix under one name, are the control cases.
    """

    import sys

    import _madng

    NEW, OLD = -1.125, 2.75

    SCRIPT = r"""
    local damap, matrix in MAD
    local printf, fileexists in MAD.utility
    local new, old = damap{nv=4, mo=3}, damap{nv=4, mo=3}
    new[4]:set('2010', -1.125)
    old[4]:set('2010',  2.75)
    local function read (k, name)
      local ok, m = pcall(new.read, new, name)
      printf("%s_ok = %d\n", k, ok and 1 or 0)
      if ok then printf("%s = %.17g\n", k, m[4]:get'2010')
      else print(k..' message: '..tostring(m):match('[^\n]*')) end
    end

    new[4]:write('series') ; printf("series = %.17g\n", new[4]:read('series'):get'2010')
    matrix{{1,2},{3,4}}:write('table') ; printf("table = %.17g\n", matrix(2):read('table'):get(2,2))

    new:write('scan.out')
    printf("literal = %d\nappended = %d\n", fileexists'scan.out' and 1 or 0, fileexists'scan.out.dat' and 1 or 0)
    read('fresh', 'scan.out')
    read('fresh_dat', 'scan.out.dat')
    -- An open file is used as is, so the older map lands in the file named exactly scan.out.
    local f = assert(io.open('scan.out', 'w')) ; old:write(f) ; f:close()
    new:write('scan.out')
    read('reused', 'scan.out')
    read('reused_dat', 'scan.out.dat')
    """


    def main() -> None:
        print(_madng.mad_version())
        run = _madng.run_mad(SCRIPT)
        o = _madng.parse_kv(run["stdout"])
        written = "coefficient written"
        print("Control cases:")
        controls = _madng.report(
            [
                ("GTPSA, write and read of 'series'", o["series"], NEW, written),
                ("matrix, write and read of 'table'", o["table"], 4, "element (2,2) written"),
                ("damap, read of 'scan.out.dat'", o["fresh_dat"], NEW, written),
                ("damap, read of 'scan.out.dat' beside 'scan.out'", o["reused_dat"], NEW, written),
            ],
            rtol=0,
            atol=0,
        )
        if controls:
            sys.exit("A control case disagrees with its expected value; the comparison is invalid.")
        print("damap, write and read of 'scan.out':")
        cases = [("read completes (1 = yes, 0 = no)", o["fresh_ok"], 1, "same name as in write")]
        if "reused" in o:
            cases.append(("read beside an older file 'scan.out'", o["reused"], NEW, written))
        defect = _madng.report(cases, rtol=0, atol=0)
        print(
            f"files after the first write: scan.out {o['literal']:.0f}, scan.out.dat {o['appended']:.0f}"
        )
        print(*(line for line in run["stdout"].splitlines() if " message: " in line), sep="\n")
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-6`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-31</span> | master (`78b2387e982b`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

