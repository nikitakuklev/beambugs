---
title: "TRK-03: Failed mad -b exits with status 0"
hide:
  - toc
---

# TRK-03 — Failed `mad -b` exits with status 0

| | |
|---|---|
| Code | [MAD-NG](../index.md) · Tracking and runtime |
| Priority | P4 |
| Failure | Crash or API hazard |
| Evidence | Probe-pinned |
| Last reproduced | 2026-12-31 on MAD-NG release [v1.2.0](https://github.com/MethodicalAcceleratorDesign/MAD-NG/tree/v1.2.0) (`78b2387`) |
| Source | [`mad_main.c#L904-L919`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_main.c#L904-L919)<br>[`mad_main.c#L1030-L1031`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_main.c#L1030-L1031)<br>[`mad_main.c#L1114-L1115`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_main.c#L1114-L1115)<br>[`mad_main.c#L1185`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/mad_main.c#L1185)<br>[`ljit_bcsave.lua#L47-L55`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_bcsave.lua#L47-L55)<br>[`ljit_bcsave.lua#L60-L68`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_bcsave.lua#L60-L68)<br>[`ljit_bcsave.lua#L392`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_bcsave.lua#L392)<br>[`ljit_bcsave.lua#L546-L549`](https://github.com/MethodicalAcceleratorDesign/MAD-NG/blob/78b2387e982bf27306c1aaff260aa912333939a9/src/ljit_bcsave.lua#L546-L549) |

When `mad -b` fails through an uncaught Lua error in `ljit_bcsave`, `mad` prints the
error to stderr and writes no output file, then exits with status 0 instead of 1. `dobytecode`
prints the `lua_pcall` failure and returns −1 to skip running remaining arguments as scripts, and
`main` treats only positive statuses as `EXIT_FAILURE`. This affects `mad -b -F name` on a missing
input, `mad -b -t obj -o windows -a mips` on a valid script, and `mad -bl` when `ljit_vmdef` fails
to load. Failures routed through `ljit_bcsave`'s `check` helper, such as `mad -b` on a missing input
without `-F`, exit with status 1.

Run `python TRK-03.py` with [_madng.py](../helpers/_madng.py) in the same directory.

??? example "Reproducer: TRK-03.py"

    [Download TRK-03.py](TRK-03.py)

    ```python
    """TRK-03: Failed `mad -b` exits with status 0

    When `mad -b` fails through an uncaught Lua error in `ljit_bcsave`, `mad` prints the error to
    stderr and writes no output file, then exits with status 0 instead of 1. `dobytecode` prints the
    `lua_pcall` failure and returns −1 to skip running remaining arguments as scripts, and `main` treats
    only positive statuses as `EXIT_FAILURE`. This affects `mad -b -F name` on a missing input,
    `mad -b -t obj -o windows -a mips` on a valid script, and `mad -bl` when `ljit_vmdef` fails to
    load. Failures routed through `ljit_bcsave`'s `check` helper, such as `mad -b` on a missing input
    without `-F`, exit with status 1.

    The script runs `mad -b` in a temporary directory on three failing invocations that raise uncaught
    Lua errors (`-b -F name` on a missing file, `-b -t obj -o windows -a mips` on a valid file, and
    `-bl` on a valid file). Each failing run must exit with a nonzero status and write no output file.
    Compiling a valid Lua file (exit 0 with output) and compiling a missing file without `-F` (exit 1,
    no output) are the control cases.
    """

    from __future__ import annotations

    import os
    import subprocess
    import sys
    import tempfile
    from pathlib import Path

    import _madng


    def first_err(text: str, binary_str: str) -> str:
        line = next((ln.strip() for ln in text.splitlines() if ln.strip()), "")
        return line.removeprefix(f"{binary_str}: ")


    def run_cli(program: Path, work: Path, args: list[str]) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [str(program), *args],
            cwd=work,
            env=dict(os.environ, **_madng.THREADS),
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )


    def main() -> None:
        print(_madng.mad_version())
        program = _madng.binary()

        with tempfile.TemporaryDirectory(prefix="madng-trk03-") as tmp:
            work = Path(tmp)
            (work / "good.lua").write_text("return 42\n")

            # Control 1: valid compilation succeeds with exit 0 and writes output.
            ok_res = run_cli(program, work, ["-b", "good.lua", "good.raw"])
            ok_wrote = (work / "good.raw").is_file() and (work / "good.raw").stat().st_size > 0
            ctrl1 = ok_res.returncode == 0 and ok_wrote

            # Control 2: missing input without -F goes through ljit_bcsave check() -> os.exit(1).
            miss_res = run_cli(program, work, ["-b", "nonexistent.lua", "miss.raw"])
            miss_absent = not (work / "miss.raw").exists()
            miss_err = first_err(miss_res.stderr, str(program))
            ctrl2 = miss_res.returncode == 1 and miss_absent and bool(miss_err)

            print("Control cases:")
            print(
                f"-b good.lua good.raw: observed exit {ok_res.returncode} "
                f"(output {'written' if ok_wrote else 'missing'}), expected exit 0 with output "
                f"(valid bytecode save), {'agrees' if ctrl1 else 'off'}"
            )
            print(
                f"-b nonexistent.lua miss.raw: observed exit {miss_res.returncode} ({miss_err}), "
                f"expected exit 1 with no output (ljit_bcsave check() calls os.exit(1)), "
                f"{'agrees' if ctrl2 else 'off'}"
            )
            if not (ctrl1 and ctrl2):
                sys.exit("A control case failed; the comparison is invalid.")

            # Failing -b cases that raise an uncaught Lua error in ljit_bcsave -> dobytecode returns -1.
            cases = [
                (
                    "-b -F name nonexistent.lua out_f.raw",
                    ["-b", "-F", "name", "nonexistent.lua", "out_f.raw"],
                    "out_f.raw",
                    "readfile assert(io.open) failure",
                    True,
                ),
                (
                    "-b -t obj -o windows -a mips good.lua out_pe.obj",
                    ["-b", "-t", "obj", "-o", "windows", "-a", "mips", "good.lua", "out_pe.obj"],
                    "out_pe.obj",
                    "bcsave_peobj assert(ai.p) failure",
                    True,
                ),
                (
                    "-bl good.lua",
                    ["-bl", "good.lua"],
                    None,
                    "bclist error when ljit_vmdef fails to load",
                    False,
                ),
            ]

            print("Uncaught Lua errors in bytecode mode:")
            defect = False
            for label, args, out_name, derivation, must_error in cases:
                res = run_cli(program, work, args)
                err = first_err(res.stderr, str(program))
                out_absent = out_name is None or not (work / out_name).exists()
                if must_error and (not err or not out_absent):
                    sys.exit(f"Trigger {label!r} did not fail as expected (stderr={err!r}).")
                if err:
                    agrees = res.returncode != 0
                    defect = defect or not agrees
                    out_note = (
                        "" if out_name is None else f", output {'absent' if out_absent else 'present'}"
                    )
                    print(
                        f"{label}: observed exit {res.returncode}{out_note} ({err}), "
                        f"expected nonzero exit ({derivation}), {'agrees' if agrees else 'off'}"
                    )
                else:
                    print(
                        f"{label}: observed exit {res.returncode} (no error; bytecode listed), "
                        f"expected exit 0 when ljit_vmdef matches, agrees"
                    )

        _madng.verdict(defect)


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.3-astra`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |
| Confirmed | <span class="bb-nowrap">`claude-opus-5-5`</span> | xhigh | <span class="bb-nowrap">2026-12-12</span> | 1.2.0 (`8f11e76977dd`), source (Linux x86_64, GCC 14.4.1, -O3 -march=x86-64-v3), CPU, double, serial |

