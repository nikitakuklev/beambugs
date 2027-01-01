---
title: "TRK-02: Linux JIT diagnostics abort on a LuaJIT core/library version mismatch"
hide:
  - toc
---

# TRK-02 — Linux JIT diagnostics abort on a LuaJIT core/library version mismatch

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`ljit_vmdef.lua#L3`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_vmdef.lua#L3)<br>[`linux/libluajit.a`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.libs/blob/b4857531cc926226962a747f274cb14b80b583a5/linux/libluajit.a)<br>[`mad_main.c#L826-L846`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_main.c#L826-L846)<br>[`ljit_v.lua#L63`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_v.lua#L63)<br>[`ljit_dump.lua#L59`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_dump.lua#L59)<br>[`ljit_p.lua#L45`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_p.lua#L45)<br>[`ljit_bc.lua#L45`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_bc.lua#L45)<br>[`mad_mod_extern.rst#L346-L352`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_extern.rst#L346-L352)<br>[`mad_mod_extern.rst#L378-L382`](https://github.com/MethodicalAcceleratorDesign/MAD-NG.docs/blob/757cbadc7c4c517c2fb9c4157e50d99466d65848/refman/source/mad_mod_extern.rst#L378-L382)<br>[`tests/utests/luacore.lua#L252-L256`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/tests/utests/luacore.lua#L252-L256) |

On Linux, `mad` linked with its prebuilt LuaJIT archive cannot run its embedded JIT
diagnostics. The archive reports a LuaJIT version other than the one that the embedded module
`ljit_vmdef`, the table of bytecode and trace names, asserts when it loads. The documented options
`-jv`, `-jdump` and `-jp` therefore exit with status 1 and `LuaJIT core/library version mismatch`
before the script runs, and `-bl` prints the same error in place of the bytecode listing. `require`
fails in the same way for `ljit_v`, `ljit_dump`, `ljit_p`, `ljit_bc` and `ljit_vmdef`. Scripts run
normally without these options, with the JIT compiler on.

Run `python TRK-02.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-02.py"

    [Download TRK-02.py](TRK-02.py)

    ```python
    """TRK-02: Linux JIT diagnostics abort on a LuaJIT core/library version mismatch

    On Linux, `mad` linked with its prebuilt LuaJIT archive cannot run its embedded JIT diagnostics. The
    archive reports a LuaJIT version other than the one that the embedded module `ljit_vmdef`, the table
    of bytecode and trace names, asserts when it loads. The documented options `-jv`, `-jdump` and `-jp`
    therefore exit with status 1 and `LuaJIT core/library version mismatch` before the script runs, and
    `-bl` prints the same error in place of the bytecode listing. `require` fails in the same way for
    `ljit_v`, `ljit_dump`, `ljit_p`, `ljit_bc` and `ljit_vmdef`. Scripts run normally without these
    options, with the JIT compiler on.

    The script runs a short loop under `-jv`, `-jdump`, `-jp` and `-bl`, and loads each of the five
    modules with `require` in its own process. Each run should print its diagnostic or return the module
    table. The control cases are `mad -q -e`, the version and status that the `jit` library reports, and
    the same loop without a diagnostic option.
    """

    from __future__ import annotations

    import os
    import re
    import subprocess
    import sys

    import _madng

    LOOP = "local s = 0\nfor i = 1, 100 do s = s + i end\nprint('sum', s)\n"
    MODULES = ("ljit_v", "ljit_dump", "ljit_p", "ljit_bc", "ljit_vmdef")


    def evaluate(code: str) -> tuple[int, str]:
        """Exit status and stdout of `mad -q -e code`."""
        done = subprocess.run(
            [str(_madng.binary()), "-q", "-e", code],
            env=dict(os.environ, **_madng.THREADS),
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        return done.returncode, done.stdout.strip()


    def first_line(text: str) -> str:
        """First line of an error message, without the path of the executable."""
        line = next((ln.strip() for ln in text.splitlines() if ln.strip()), "")
        return line.removeprefix(f"{_madng.binary()}: ")


    def show(label: str, observed: str, expected: str, ok: bool) -> bool:
        print(f"{label}: observed {observed}, expected {expected}, {'agrees' if ok else 'off'}")
        return ok


    def main() -> None:
        print(_madng.mad_version())
        print("Control cases:")
        status, text = evaluate("print(123)")
        controls = [
            show(
                "mad -e 'print(123)'",
                f"exit {status}, {text!r}",
                "exit 0, '123'",
                status == 0 and text == "123",
            )
        ]
        status, text = evaluate("print(jit.version, jit.status())")
        running = status == 0 and re.match(r"LuaJIT 2\.1\.\d+\ttrue", text) is not None
        controls.append(
            show(
                "jit.version, jit.status()",
                " ".join(text.split()[:3]),
                "LuaJIT 2.1, JIT on",
                running,
            )
        )
        plain = _madng.run_mad(LOOP, check=False)
        ran = plain["returncode"] == 0 and "5050" in plain["stdout"]
        controls.append(show("loop script", f"exit {plain['returncode']}", "exit 0, loop runs", ran))
        if not all(controls):
            sys.exit("A control case failed; the comparison is invalid.")

        print("JIT diagnostics:")
        good = []
        for flag, shows in (
            ("-jv", "list of the traces"),
            ("-jdump", "bytecode, IR and machine code of the traces"),
            ("-jp", "profile"),
            ("-bl", "bytecode listing"),
        ):
            run = _madng.run_mad(LOOP, args=(flag,), check=False)
            error = first_line(run["stderr"]) if "mismatch" in run["stderr"] else ""
            ok = run["returncode"] == 0 and not error
            observed = f"exit {run['returncode']}" + (f" ({error})" if error else "")
            good.append(show(f"mad {flag}", observed, f"exit 0 with the {shows}", ok))
        for module in MODULES:  # one process each: a failed load leaves a marker in package.loaded
            text = evaluate(f"local ok, e = pcall(require, '{module}') print(ok, ok or e)")[1]
            observed = first_line(text.removeprefix("false").strip()) or text
            good.append(show(f"require '{module}'", observed, "module table", text.startswith("true")))
        _madng.verdict(not all(good))


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | MAD-NG.libs master (`ac60582fe7aa`), MAD-NG 1.2.0 (8f11e76977dd) linked with MAD-NG.libs ac60582fe7aa, Linux x86_64, CPU, serial |
| Confirmed | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | MAD-NG.libs master (`ac60582fe7aa`), MAD-NG 1.2.0 (8f11e76977dd) linked with MAD-NG.libs ac60582fe7aa, Linux x86_64, CPU, serial |

