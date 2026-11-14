---
title: "OPT-39: Short inv! destinations with parameters terminate Julia"
hide:
  - toc
---

# OPT-39 — Short `inv!` destinations with parameters terminate Julia

| | |
|---|---|
| Code | [SciBmad](../index.md) · Optics and maps |
| Priority | P3 |
| Failure | Crash or API hazard |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on GTPSA release [v1.5.6](https://github.com/bmad-sim/GTPSA.jl/tree/v1.5.6) (`a5790a7`) |
| Discussed in | [[gh:https://github.com/bmad-sim/GTPSA.jl/issues/102]]<br>[[gh:https://github.com/bmad-sim/GTPSA.jl/issues/180]] |
| Source | [`src/methods.jl:532-544`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L532-L544)<br>[`:539`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L539)<br>[`src/low_level/rtpsa.jl:2128-2145`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/low_level/rtpsa.jl#L2128-L2145)<br>[`src/low_level/ctpsa.jl:2958-2975`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/low_level/ctpsa.jl#L2958-L2975)<br>[`methods.jl:519-530`](https://github.com/bmad-sim/GTPSA.jl/blob/a5790a7deaa62c13d3edc168d5f98b15e8a3c490/src/methods.jl#L519-L530) |

GTPSA's public `inv!` accepts a destination vector with only nv entries, nv being the number of variables, when the map to invert also carries np > 0 parameters, and passes it to the native inverse, which reads nv + np destination entries. Inverting the six-variable linear map (x, pₓ) → (x + pₓ, pₓ), with the other variables and one parameter unchanged, into a six-entry destination terminates Julia with a segmentation fault, for real and complex coefficients; with three parameters and seven entries the native library aborts on a false descriptor mismatch. With nv + np entries the same call returns the exact inverse (x − pₓ, pₓ). GTPSA's low-level documentation states that nv entries suffice.

Run `python OPT-39.py` with [_scibmad.py](../helpers/_scibmad.py) in the same directory.

??? example "Reproducer: OPT-39.py"

    [Download OPT-39.py](OPT-39.py)

    ```python
    """OPT-39: Short `inv!` destinations with parameters terminate Julia

    GTPSA's public `inv!` accepts a destination vector with only nv entries, nv being the number of variables, when the map to invert also carries np > 0 parameters, and passes it to the native inverse, which reads nv + np destination entries. Inverting the six-variable linear map (x, pₓ) → (x + pₓ, pₓ), with the other variables and one parameter unchanged, into a six-entry destination terminates Julia with a segmentation fault, for real and complex coefficients; with three parameters and seven entries the native library aborts on a false descriptor mismatch. With nv + np entries the same call returns the exact inverse (x − pₓ, pₓ). GTPSA's low-level documentation states that nv entries suffice.

    Setup: `SCIBMAD_JULIA` set to a Julia launcher, an executable that starts Julia in the SciBmad environment; the script runs each case as a child process of itself, which runs its embedded Julia program through the launcher.

    The script first inverts the map into full nv + np destinations for zero, one and three parameters with real and complex coefficients, compares each result with the exact algebraic inverse and checks that a five-entry destination raises a Julia error. It then runs the four short-destination cases, each in its own process, and counts a case as reproducing only when the process ends after entering `inv!` with the native inverse `mad_tpsa_minv` or `mad_ctpsa_minv` named in its output.
    """

    import os
    import re
    import resource
    import subprocess
    import sys
    from pathlib import Path

    from _scibmad import run_julia

    _PROGRAM = r'''
    using SciBmad, Printf
    mode = ENV["SCIBMAD_REPRO_CASE"]

    # Six variables (x, px, y, py, z, pz), total order 2, np parameters of order 1.
    # F maps x -> x + px and leaves every other variable and parameter unchanged;
    # solving X = x + px, Px = px gives the exact inverse x = X - Px, px = Px.
    # Every term is linear and every constant part is zero, so truncation and the
    # scalar part that inv! ignores cannot change this inverse.
    function make_case(np, complex_coefficients)
        d = Descriptor(6, 2, np, np == 0 ? 0 : 1)
        z = vars(d)
        f = vcat(z, params(d))
        f[1] = z[1] + z[2]
        expected = copy.(z)
        expected[1] = z[1] - z[2]
        if complex_coefficients
            f = complex.(f)
            expected = complex.(expected)
        end
        return f, expected
    end
    inverse_error(out, expected) = maximum(GTPSA.normTPS(out[i] - expected[i]) for i in 1:6)

    if mode == "controls"
        println("ENV Julia=", VERSION, " GTPSA=", pkgversion(GTPSA), " threads=", Threads.nthreads())
        for c in (false, true), np in (0, 1, 3)
            f, expected = make_case(np, c)
            out = zero(f)
            GTPSA.inv!(out, f)
            err = inverse_error(out, expected)
            # x = 1.000 mm, px = 0.2000 mrad leave a 1 m drift at X = 1.200 mm.
            point = vcat([0.0012, 0.0002, 0.0, 0.0, 0.0, 0.0], zeros(np))
            x = real(GTPSA.evaluate(out[1], point))
            @assert err < 1e-14 && abs(x - 0.001) < 1e-17
            @printf("FULL np=%d complex=%s destination_length=%d coefficient_error=%.4g expected=0 recovered_x=%.4g m expected_x=0.001 m derivation=algebraic_inverse_(X-Px,Px)\n",
                    np, c, length(out), err, x)
        end
        f, _ = make_case(1, false)
        guard = try
            GTPSA.inv!(zero(f[1:5]), f)
            "returned"
        catch e
            replace(sprint(showerror, e), '\n' => ' ')
        end
        @assert guard != "returned"
        println("GUARD destination_length=5 Julia_error=", guard)
    else
        complex_coefficients = endswith(mode, "complex")
        np, nout = startswith(mode, "short") ? (1, 6) : (3, 7)
        f, expected = make_case(np, complex_coefficients)
        out = zero(f[1:nout])
        @assert all(t -> t.d == first(f).d, vcat(f, out))
        # The parent counts a process termination only after this marker.
        println("ENTER inv! mode=", mode, " nv=6 np=", np, " input_length=", length(f),
                " destination_length=", nout, " descriptors_identical=true")
        flush(stdout)
        result = try
            GTPSA.inv!(out, f)
            @sprintf("RETURNED coefficient_error=%.4g", inverse_error(out, expected))
        catch e
            "REJECTED Julia_error=" * replace(sprint(showerror, e), '\n' => ' ')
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
        """Classify each short case; propagate setup and control failures."""
        # A segmentation fault must not leave core files in the working directory.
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
            entered = "ENTER inv! " in result.stdout
            if result.returncode != 0 and entered and re.search(r"mad_c?tpsa_minv", output):
                defect = True
                if "Segmentation fault" in output or "signal 11" in output:
                    kind = "segmentation_fault_in_native_minv"
                elif "inconsistent GTPSAs" in output:
                    kind = "native_minv_descriptor_check_abort"
                else:
                    kind = "native_minv_termination"
                entry = next(line for line in result.stdout.splitlines() if line.startswith("ENTER inv! "))
                print(f"{case} {entry[len('ENTER inv! '):]} exit={result.returncode} observed={kind} "
                      "expected=exact_inverse_(X-Px,Px)_or_Julia_length_error "
                      "derivation=algebraic_inverse_of_linear_drift", flush=True)
            elif result.returncode == 0 and "CASE COMPLETED" in result.stdout:
                for line in result.stdout.splitlines():
                    if line.startswith(("RETURNED", "REJECTED", "ENTER")):
                        print(f"{case} {line}", flush=True)
                    if line.startswith("RETURNED"):
                        defect |= float(line.split("=")[1]) >= 1e-14
            else:
                raise RuntimeError(f"{case}: execution failed ({result.returncode})\n{output}")
        print("DEFECT REPRODUCED" if defect else "NOT REPRODUCED", flush=True)


    if __name__ == "__main__":
        if sys.argv[1:] == ["--case"]:
            try:
                run_julia(_PROGRAM)
            except subprocess.CalledProcessError as exc:
                sys.exit(exc.returncode)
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

