---
title: "IO-03: MADX:load aborts on option, exit, remove and move statements"
hide:
  - toc
---

# IO-03 — `MADX:load` aborts on `option`, `exit`, `remove` and `move` statements

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Lattices, I/O and pymadng |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`madl_madx.mad#L440-L480`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L440-L480)<br>[`madl_madx.mad#L733-L738`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L733-L738)<br>[`madl_madx.mad#L849-L868`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L849-L868)<br>[`madl_object.mad#L478-L495`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_object.mad#L478-L495)<br>[`madl_object.mad#L431-L446`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_object.mad#L431-L446)<br>[`madl_gfunc.mad#L191-L195`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gfunc.mad#L191-L195)<br>[`madl_madx.mad#L663-L678`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_madx.mad#L663-L678)<br>[`madl_gfunc.mad#L263-L270`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/madl_gfunc.mad#L263-L270)<br>[`mad_gen_madx.rst#L83-L86`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_gen_madx.rst#L83-L86)<br>[`madh_madx.mad#L35-L42`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/help/madh_madx.mad#L35-L42) |

Loading a MAD-X file with `MADX:load` aborts on `option`, `exit`, `remove` and `move` statements
instead of skipping them with the documented `unsupported command, ignored` warning. Outside a
sequence, the translator checks only whether the command name exists in `MADX` and emits
`<cmd> :setvar { ... }` without checking whether that member is an element or sequence. Because
`MADX` already holds the table `option`, the keyword string `exit`, and inherited methods `remove`
and `move`, executing the translated chunk fails with a missing `setvar` method or an object-type
error before later definitions load. Unsupported commands absent from `MADX`, such as `twiss`,
`use`, `call` and `stop`, are skipped cleanly with a warning.

Run `python IO-03.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: IO-03.py"

    [Download IO-03.py](IO-03.py)

    ```python
    """IO-03: `MADX:load` aborts on `option`, `exit`, `remove` and `move` statements

    Loading a MAD-X file with `MADX:load` aborts on `option`, `exit`, `remove` and `move` statements
    instead of skipping them with the documented `unsupported command, ignored` warning. Outside a
    sequence, the translator checks only whether the command name exists in `MADX` and emits
    `<cmd> :setvar { ... }` without checking whether that member is an element or sequence. Because
    `MADX` already holds the table `option`, the keyword string `exit`, and inherited methods `remove`
    and `move`, executing the translated chunk fails with a missing `setvar` method or an object-type
    error before later definitions load. Unsupported commands absent from `MADX`, such as `twiss`,
    `use`, `call` and `stop`, are skipped cleanly with a warning.

    The script runs `MADX:load` on a small MAD-X lattice containing each colliding command followed by
    `aftercmd = 17;`, using unsupported commands absent from `MADX` (`use`, `twiss`, `call`, `stop`)
    and a valid element update (`q, k1=0.7;`) as controls. By the manual, all unsupported commands
    should warn and allow `aftercmd = 17` to load.
    """

    import sys

    import _madng

    DEFS = """\
    q: quadrupole, l=0.2, k1=0.1;
    s: sequence, l=5, refer=entry;
    q, at=1;
    endsequence;
    """
    EDITS = "seqedit, sequence=s; flatten; "

    CASES = [
        (
            "controls",
            DEFS + 'use, sequence=s; twiss; call, file="missing.str"; stop;\naftercmd=17;\n',
            0.1,
        ),
        ("update", DEFS + "q, k1=0.7;\naftercmd=17;\n", 0.7),
        ("option", "option, -echo, -info;\n" + DEFS + "aftercmd=17;\n", 0.1),
        ("exit", DEFS + "exit;\naftercmd=17;\n", 0.1),
        ("remove", DEFS + EDITS + "remove, element=q; endedit;\naftercmd=17;\n", 0.1),
        ("move", DEFS + EDITS + "move, element=q, by=0.5; endedit;\naftercmd=17;\n", 0.1),
    ]

    RUNNER = r"""
    local MADX in MAD
    local ok, err = pcall(function() MADX:load("in.seq", "out.mad", {reload=true}) end)
    local after = MADX:raw_get("aftercmd")
    local k1 = ok and MADX.s[2].k1 or -1
    print(string.format("ok = %d", ok and 1 or 0))
    print(string.format("after_set = %d", after ~= nil and 1 or 0))
    print(string.format("aftercmd = %.17g", after or 0))
    print(string.format("k1 = %.17g", k1))
    if not ok then
      io.write("ERR: ", err:match("^[^\n]*"), "\n")
    end
    for line in io.lines("out.mad") do
      if line:find("setvar", 1, true) then
        io.write("GEN: ", line, "\n")
      end
    end
    """


    def run_case(source: str) -> tuple[bool, float | None, float, str, str, str]:
        res = _madng.run_mad(RUNNER, files={"in.seq": source})
        vals = _madng.parse_kv(res["stdout"])
        err = next((ln[5:] for ln in res["stdout"].splitlines() if ln.startswith("ERR: ")), "")
        gen = next((ln[5:] for ln in res["stdout"].splitlines() if ln.startswith("GEN: ")), "")
        after = vals["aftercmd"] if vals["after_set"] else None
        return bool(vals["ok"]), after, vals["k1"], err, gen, res["stderr"]


    def main() -> None:
        print(_madng.mad_version())
        print("Control cases:")
        for label, source, want_k1 in CASES[:2]:
            ok, after, k1, err, gen, stderr = run_case(source)
            good = ok and after == 17.0 and abs(k1 - want_k1) < 1e-12
            if label == "controls":
                good = good and "unsupported command, ignored" in stderr
            after_txt = "nil" if after is None else f"{after:g}"
            print(
                f"{label}: observed ok={ok}, aftercmd={after_txt}, k1={k1:g}"
                f"{f', generated={gen!r}' if gen else ''}, "
                f"expected ok=True, aftercmd=17, k1={want_k1:g} (manual: ignore unknown commands, apply updates), "
                f"{'agrees' if good else 'off'}"
            )
            if not good:
                sys.exit(f"Control case {label!r} failed: {err or stderr}")

        print("Colliding MAD-X commands:")
        defect = False
        for label, source, _ in CASES[2:]:
            ok, after, _, err, gen, _ = run_case(source)
            good = ok and after == 17.0
            defect = defect or not good
            after_txt = "nil" if after is None else f"{after:g}"
            print(
                f"{label}: observed ok={ok}, aftercmd={after_txt}, generated={gen!r}, error={err!r}, "
                f"expected ok=True, aftercmd=17 (manual: warn 'unsupported command, ignored'), "
                f"{'agrees' if good else 'off'}"
            )
        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-fable-5-2`</span> | medium | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

