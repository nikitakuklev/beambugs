---
title: "OPT-39: Short TPSAInterface.pminv! destinations with parameters terminate Julia"
hide:
  - toc
---

# OPT-39 — Short `TPSAInterface.pminv!` destinations with parameters terminate Julia

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2027-01-02 on GTPSA commit [`9dc78c1`](https://github.com/bmad-sim/GTPSA.jl/commit/9dc78c1e2b1e), committed 2026-12-28 |
| Pull request | [[gh:https://github.com/bmad-sim/GTPSA.jl/pull/188]], fix |
| Discussed in | [[gh:https://github.com/bmad-sim/GTPSA.jl/issues/102]]<br>[[gh:https://github.com/bmad-sim/GTPSA.jl/issues/180]] |
| Source | [`src/tpsainterface.jl:70-76`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/tpsainterface.jl#L70-L76)<br>[`src/low.jl:84-85`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low.jl#L84-L85)<br>[`src/low_level/rtpsa.jl:2177-2199`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low_level/rtpsa.jl#L2177-L2199)<br>[`src/low_level/ctpsa.jl:3007-3029`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low_level/ctpsa.jl#L3007-L3029)<br>[`rtpsa.jl:2181`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low_level/rtpsa.jl#L2181)<br>[`ctpsa.jl:3011`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/low_level/ctpsa.jl#L3011)<br>[`src/methods.jl:532-544`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L532-L544)<br>[`src/methods.jl:481-503`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/methods.jl#L481-L503)<br>[`src/tpsainterface.jl:69`](https://github.com/bmad-sim/GTPSA.jl/blob/9dc78c1e2b1e472d247bfa79d8cdb2aa4bf94f34/src/tpsainterface.jl#L69)<br>[`TPSAInterface.jl/src/TPSAInterface.jl:520-527`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/TPSAInterface.jl#L520-L527)<br>[`:510-518`](https://github.com/bmad-sim/TPSAInterface.jl/blob/fcb35cf571065a9fc0ea4a450a4c80aa5db981c6/src/TPSAInterface.jl#L510-L518) |

GTPSA's `TPSAInterface.pminv!` checks the input map length but not the destination length, passing an output vector shorter than nv + np (nv variables, np parameters) to the native partial inverter, which reads nv + np destination entries. For the six-variable map x → x + pₓ + kpₓ²/2 (position x, canonical momentum pₓ, parameter k) with all other rows identity, inverting all six variables into a six-entry destination with one parameter, or a seven-entry destination with three parameters, terminates Julia with a segmentation fault or throws a spurious descriptor mismatch, for real and complex coefficients. Full nv + np destinations, parameter-free maps and `inv!` return the exact inverse x = X − Pₓ − kPₓ²/2. GTPSA's low-level partial-inverse docstrings state that nv output entries suffice.

Run `python OPT-39.py` with [_scibmad.py](../helpers/_scibmad.py) in the same directory.

??? example "Reproducer: OPT-39.py"

    [Download OPT-39.py](OPT-39.py)

    ```python
    """OPT-39: Short `TPSAInterface.pminv!` destinations with parameters terminate Julia

    GTPSA's `TPSAInterface.pminv!` checks the input map length but not the destination length, passing an output vector shorter than nv + np (nv variables, np parameters) to the native partial inverter, which reads nv + np destination entries. For the six-variable map x → x + pₓ + kpₓ²/2 (position x, canonical momentum pₓ, parameter k) with all other rows identity, inverting all six variables into a six-entry destination with one parameter, or a seven-entry destination with three parameters, terminates Julia with a segmentation fault or throws a spurious descriptor mismatch, for real and complex coefficients. Full nv + np destinations, parameter-free maps and `inv!` return the exact inverse x = X − Pₓ − kPₓ²/2. GTPSA's low-level partial-inverse docstrings state that nv output entries suffice.

    Setup: `SCIBMAD_JULIA` set to a Julia launcher for an environment containing GTPSA and TPSAInterface; the script runs each case as a child process of itself through the launcher.

    The script first verifies controls in one Julia process: full nv + np destinations for `TPSAInterface.pminv!` with zero, one and three parameters, fixed `GTPSA.inv!` and `TPSAInterface.inv!` for both full and short destinations (real and complex), and a five-entry `inv!` guard. It then runs the four short-destination `TPSAInterface.pminv!` cases (np = 1 with length 6 and np = 3 with length 7, real and complex), each in its own child process with identical descriptors asserted beforehand, and marks reproduction on a signal-11 segmentation fault in native `mad_tpsa_pminv` / `mad_ctpsa_pminv` or a spurious native descriptor mismatch.
    """

    import os
    import re
    import resource
    import subprocess
    import sys
    from pathlib import Path

    from _scibmad import run_julia

    _PROGRAM = r'''
    using GTPSA, Printf
    import TPSAInterface as TI

    mode = ENV["SCIBMAD_REPRO_CASE"]

    # Six variables (x, px, y, py, z, pz), total order 3, np parameters of order 1.
    # F maps x -> x + px + (1/2) k px^2 (with k = first parameter, or 1 when np = 0) and leaves
    # all other variables and parameters unchanged. Solving X = x + px + (1/2) k px^2, Px = px
    # gives the exact polynomial inverse x = X - Px - (1/2) k Px^2, px = Px.
    function make_case(np, complex_coefficients)
        d = np == 0 ? Descriptor(6, 3) : Descriptor(6, 3; np=np, po=1, ko=1, to=3)
        z = vars(d)
        p = prms(d)
        k = np == 0 ? 1.0 : p[1]
        f = vcat(z, p)
        f[1] = z[1] + z[2] + 0.5 * k * z[2]^2
        expected = copy.(f)
        expected[1] = z[1] - z[2] - 0.5 * k * z[2]^2
        if complex_coefficients
            f = complex.(f)
            expected = complex.(expected)
        end
        return f, expected
    end

    inverse_error(out, expected) = maximum(GTPSA.normTPS(out[i] - expected[i]) for i in 1:6)

    if mode == "controls"
        println("ENV Julia=", VERSION, " GTPSA=", pkgversion(GTPSA),
                " TPSAInterface=", pkgversion(TI), " threads=", Threads.nthreads())
        for c in (false, true), np in (0, 1, 3)
            f, expected = make_case(np, c)
            out = zero.(f)
            TI.pminv!(out, f, (1, 2, 3, 4, 5, 6))
            err = inverse_error(out, expected)
            @assert err < 1e-14
            @printf("FULL TI.pminv! np=%d complex=%s destination_length=%d coefficient_error=%.4g expected=0 derivation=exact_inverse_X-Px-k*Px^2/2\n",
                    np, c, length(out), err)
        end
        for c in (false, true), (np, nout) in ((1, 6), (3, 6), (3, 7))
            f, expected = make_case(np, c)
            for (name, fn) in (("GTPSA.inv!", GTPSA.inv!), ("TI.inv!", TI.inv!))
                out = zero.(f[1:nout])
                fn(out, f)
                err = inverse_error(out, expected)
                @assert err < 1e-14
                @printf("FIXED %s np=%d complex=%s destination_length=%d coefficient_error=%.4g expected=0 derivation=exact_inverse_X-Px-k*Px^2/2\n",
                        name, np, c, nout, err)
            end
        end
        f, _ = make_case(1, false)
        guard = try
            GTPSA.inv!(zero.(f[1:5]), f)
            "returned"
        catch e
            replace(sprint(showerror, e), '\n' => ' ')
        end
        @assert guard != "returned"
        println("GUARD GTPSA.inv! destination_length=5 Julia_error=", guard)
    else
        complex_coefficients = endswith(mode, "complex")
        np, nout = startswith(mode, "short") ? (1, 6) : (3, 7)
        f, expected = make_case(np, complex_coefficients)
        out = zero.(f[1:nout])
        @assert all(t -> t.d == first(f).d, vcat(f, out))
        println("ENTER TI.pminv! mode=", mode, " nv=6 np=", np, " input_length=", length(f),
                " destination_length=", nout, " descriptors_identical=true")
        flush(stdout)
        result = try
            TI.pminv!(out, f, (1, 2, 3, 4, 5, 6))
            @sprintf("RETURNED coefficient_error=%.4g", inverse_error(out, expected))
        catch e
            "THREW " * replace(sprint(showerror, e), '\n' => ' ')
        end
        println(result)
    end
    println("CASE COMPLETED")
    '''

    _SHORT_CASES = ("short-real", "short-complex", "partial-real", "partial-complex")


    def _run_case(case: str) -> subprocess.CompletedProcess:
        env = os.environ.copy()
        env["SCIBMAD_REPRO_CASE"] = case
        return subprocess.run(
            [sys.executable, str(Path(__file__).resolve()), "--case"],
            env=env, capture_output=True, text=True, check=False, timeout=300,
        )


    def main() -> None:
        """Classify each short TI.pminv! case; propagate setup and control failures."""
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        controls = _run_case("controls")
        if controls.returncode != 0 or "CASE COMPLETED" not in controls.stdout:
            raise RuntimeError(f"controls failed ({controls.returncode})\n{controls.stdout}{controls.stderr}")
        for line in controls.stdout.splitlines():
            if line != "CASE COMPLETED":
                print(f"controls {line}", flush=True)

        defect = False
        for case in _SHORT_CASES:
            result = _run_case(case)
            output = result.stdout + result.stderr
            entered = "ENTER TI.pminv! " in result.stdout
            if not entered:
                raise RuntimeError(f"{case}: failed before TI.pminv! ({result.returncode})\n{output}")
            entry = next(line for line in result.stdout.splitlines() if line.startswith("ENTER TI.pminv! "))
            meta = entry[len("ENTER TI.pminv! "):]

            if result.returncode != 0 and (
                "Segmentation fault" in output
                or "signal 11" in output
                or result.returncode in (-11, 139)
            ) and re.search(r"mad_c?tpsa_pminv", output):
                defect = True
                print(f"{case} {meta} exit={result.returncode} observed=segmentation_fault_in_native_pminv "
                      "expected=exact_inverse_or_Julia_length_error "
                      "derivation=exact_inverse_X-Px-k*Px^2/2", flush=True)
            elif result.returncode == 0 and "CASE COMPLETED" in result.stdout:
                outcome = next(
                    line for line in result.stdout.splitlines()
                    if line.startswith(("RETURNED ", "THREW "))
                )
                if outcome.startswith("THREW ") and "descriptors differ" in outcome:
                    defect = True
                    print(f"{case} {meta} exit=0 observed=spurious_descriptor_mismatch_from_oob_read "
                          f"detail={outcome[len('THREW '):]} "
                          "expected=exact_inverse_or_Julia_length_error "
                          "derivation=exact_inverse_X-Px-k*Px^2/2", flush=True)
                elif outcome.startswith("RETURNED "):
                    err = float(outcome.split("=")[1])
                    defect |= err >= 1e-14
                    print(f"{case} {meta} exit=0 {outcome}", flush=True)
                else:
                    print(f"{case} {meta} exit=0 observed=rejected_with_Julia_error "
                          f"detail={outcome[len('THREW '):]}", flush=True)
            else:
                raise RuntimeError(f"{case}: execution failed ({result.returncode})\n{output}")
        print("DEFECT REPRODUCED" if defect else "NOT REPRODUCED", flush=True)


    if __name__ == "__main__":
        if sys.argv[1:] == ["--case"]:
            try:
                run_julia(_PROGRAM)
            except subprocess.CalledProcessError as exc:
                sys.exit(128 - exc.returncode if exc.returncode < 0 else exc.returncode)
        elif sys.argv[1:]:
            raise ValueError("Run without arguments")
        else:
            main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-10-28</span> | GTPSA 1.5.6 (`a5790a7deaa6`), source and disassembly of the installed GTPSA_jll 1.7.1+0 library; no short-destination call executed |
| Confirmed | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | GTPSA 1.5.6 (`a5790a7deaa6`), Julia 1.13.2, GTPSA_jll 1.7.1+0, Linux x86_64, CPU, Float64 and ComplexF64, one thread |

