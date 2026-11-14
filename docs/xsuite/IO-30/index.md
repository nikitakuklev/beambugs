---
title: "IO-30: Leading-empty filling splits return an invalid bunch selection"
hide:
  - toc
---

# IO-30 — Leading-empty filling splits return an invalid bunch selection

| | |
|---|---|
| Code | [Xsuite](../index.md) · Lattices, particles and I/O |
| Priority | P4 |
| Failure | Silent wrong result |
| Evidence | Reproduced, independently rechecked |
| Last reproduced | 2026-11-13 on xpart release [v0.23.24](https://github.com/xsuite/xpart/tree/v0.23.24) (`4938a85`) |
| Source | [split_filling_pattern](https://github.com/xsuite/xpart/blob/4938a85c97a1d70784723393d5add99332ce0973/xpart/matched_gaussian.py#L239-L273)<br>[shared filling and selection contract](https://github.com/xsuite/xtrack/blob/81c4ad1e396ddeeae3ee5c0cecd5343b9b12398f/xtrack/_filling_pattern.py#L51-L112)<br>[0, N).
The [multibunch generator](https://github.com/xsuite/xpart/blob/4938a85c97a1d70784723393d5add99332ce0973/xpart/matched_gaussian.py#L492-L505) |

Splitting a nonempty binary filling pattern that starts with an empty slot among multiple processes returns −1 and omits the final nonnegative bunch ordinal. A valid partition contains every ordinal from zero through the number of bunches minus one exactly once, as established by direct enumeration and integer conservation. A 72-bunch train split four ways returns 71 valid ordinals and one negative index, an invalid fraction of 1.389%; the multibunch generator rejects that selection. Patterns with slot zero occupied and single-chunk splits return valid selections.

Run `python IO-30.py`.

??? example "Reproducer: IO-30.py"

    [Download IO-30.py](IO-30.py)

    ```python
    """IO-30: Leading-empty filling splits return an invalid bunch selection

    Splitting a nonempty binary filling pattern that starts with an empty slot among multiple processes returns −1 and omits the final nonnegative bunch ordinal. A valid partition contains every ordinal from zero through the number of bunches minus one exactly once, as established by direct enumeration and integer conservation. A 72-bunch train split four ways returns 71 valid ordinals and one negative index, an invalid fraction of 1.389%; the multibunch generator rejects that selection. Patterns with slot zero occupied and single-chunk splits return valid selections.

    Setup: Use --legacy with Xpart 0.23.23 to select its split_scheme API.

    The script compares the helper with direct enumeration of occupied slots and balanced contiguous partitioning. It includes a 72-bunch train, sparse slots, and all binary patterns of lengths one through eight with one through five chunks. A separate indexing control demonstrates that Python negative indexing still covers all physical bunches.
    """

    import argparse
    import itertools
    import os

    for variable in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[variable] = "1"

    import numpy as np
    import xpart as xp
    import xtrack as xt


    def expected_partition(pattern, chunks):
        # Bunch ordinals enumerate occupied slots; their values do not depend on
        # empty slots before, between, or after them. First ranks get the remainder.
        ordinals = [ordinal for ordinal, _ in enumerate(
            slot for slot, occupied in enumerate(pattern) if occupied == 1)]
        quotient, remainder = divmod(len(ordinals), chunks)
        result = []
        start = 0
        for rank in range(chunks):
            stop = start + quotient + (rank < remainder)
            result.append(ordinals[start:stop])
            start = stop
        return result


    def main():
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--legacy", action="store_true")
        args = parser.parse_args()
        split = xp.matched_gaussian.split_scheme if args.legacy else xp.split_filling_pattern
        print(f"RUNTIME xpart={xp.__version__} path={xp.__file__} "
              f"xtrack={xt.__version__} path={xt.__file__} numpy={np.__version__} "
              f"api={split.__name__}; CPU Python/NumPy; no kernels; no RNG")

        def actual_partition(pattern, chunks):
            return [part.tolist() for part in split(np.asarray(pattern), n_chunk=chunks)]

        failures = 0
        cases = (
            ("leading_empty", [0, 1, 0, 1], 2),
            ("occupied_zero_control", [1, 0, 1, 0], 2),
            ("single_chunk_control", [0, 1, 0, 1], 1),
            ("uneven", [0, 0, 1, 1, 0, 1], 2),
            ("more_chunks_than_bunches", [0, 1, 0, 1], 4),
            ("empty_control", [0, 0, 0, 0], 2),
        )
        for name, pattern, chunks in cases:
            actual = actual_partition(pattern, chunks)
            expected = expected_partition(pattern, chunks)
            failures += actual != expected
            print(f"CASE {name}: observed={actual}; expected={expected}; "
                  "derivation=enumerate occupied slots, assign quotient plus "
                  f"remainder to earliest ranks; match={actual == expected}")

        if not args.legacy:
            sparse = [part.tolist() for part in xp.split_filling_pattern(
                filled_slots=[1, 3], num_slots=4, n_chunk=2)]
            expected = [[0], [1]]
            failures += sparse != expected
            print(f"CASE sparse: observed={sparse}; expected={expected}; "
                  "derivation=physical slots 1 and 3 have ordinals 0 and 1; "
                  f"match={sparse == expected}")

        # An LHC-sized 3564-slot ring with a 72-bunch train starting in slot 1.
        pattern = [int(1 <= slot <= 72) for slot in range(3564)]
        actual = actual_partition(pattern, 4)
        expected = expected_partition(pattern, 4)
        flat = list(itertools.chain.from_iterable(actual))
        invalid = [ordinal for ordinal in flat if not 0 <= ordinal < 72]
        missing = sorted(set(range(72)) - set(flat))
        failures += actual != expected
        print(f"CASE train72: observed_ranges={[(p[0], p[-1]) for p in actual]} "
              f"invalid={invalid} missing={missing} valid_count={72 - len(invalid)} "
              f"invalid_fraction={len(invalid) / 72:.3%}; "
              f"expected_ranges={[(p[0], p[-1]) for p in expected]} "
              "invalid=[] missing=[] valid_count=72; "
              "derivation=72 occupied slots / 4 ranks = 18 consecutive ordinals per rank; "
              f"match={actual == expected}")

        occupied = np.flatnonzero(pattern)
        physical = sorted(occupied[flat].tolist())
        expected_physical = occupied.tolist()
        assert physical == expected_physical
        print(f"CASE negative_index_control: observed_physical_count={len(physical)} "
              "missing_physical_slots=[]; expected_physical_count=72 "
              "missing_physical_slots=[]; derivation=Python -1 indexes the last "
              "occupied slot, so valid Python indexing preserves all 72 slots; match=True")

        total = observed_failures = predicted_failures = disagreements = 0
        for length in range(1, 9):
            for pattern in itertools.product((0, 1), repeat=length):
                for chunks in range(1, 6):
                    mismatch = actual_partition(pattern, chunks) != expected_partition(pattern, chunks)
                    # A leading zero adds a zero cumulative count. Subtracting one
                    # creates -1; slicing only N entries then excludes ordinal N-1.
                    predicted = pattern[0] == 0 and any(pattern) and chunks > 1
                    total += 1
                    observed_failures += mismatch
                    predicted_failures += predicted
                    disagreements += mismatch != predicted
        print(f"CASE exhaustive_scope: observed_mismatches={observed_failures}/{total}; "
              f"expected_correct_mismatches=0/{total}; "
              "derivation=every partition must equal direct enumeration; "
              f"source_predicted_mismatches={predicted_failures} "
              f"prediction_disagreements={disagreements}")
        print("DEFECT REPRODUCED" if failures else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

??? example "Reproducer: IO-30-generation.py"

    [Download IO-30-generation.py](IO-30-generation.py)

    ```python
    """IO-30: Generation and slicer scope of leading-empty filling splits

    Setup: Run on Linux so the script can verify loaded prebuilt libraries through /proc/self/maps. Use --legacy with Xpart 0.23.23 to select its filling_scheme API.

    The script generates a 72-bunch train using helper selections and explicit nonnegative selections, then counts physical slots from longitudinal positions. It also checks the slicer’s separate first-slot restriction; the generator verdict counts rejected calls, and the successful-call subtotal is reported explicitly.
    """

    import argparse
    import os
    from pathlib import Path

    for variable in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "NPROC", "PJRT_NPROC",
    ):
        os.environ[variable] = "1"
    os.environ["XSUITE_ALLOW_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_FORCE_KERNEL_COMPILATION"] = "0"
    os.environ["XSUITE_CFFI_FORBID_COMPILE"] = "1"

    import numpy as np
    import xfields as xf
    import xobjects as xo
    import xpart as xp
    import xtrack as xt


    def main():
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--legacy", action="store_true")
        args = parser.parse_args()
        split = xp.matched_gaussian.split_scheme if args.legacy else xp.split_filling_pattern
        keyword = "filling_scheme" if args.legacy else "filling_pattern"
        for module in (xp, xt, xf, xo):
            print(f"PACKAGE {module.__name__} {module.__version__} {module.__file__}")
        print("CONTEXT CPU serial double; seed=12345 before each generation; "
              "prebuilt kernels; compilation forbidden")
        xo.settings.allow_kernel_compilation = False
        xo.settings.force_kernel_compilation = False
        context = xo.ContextCpu(omp_num_threads=0)
        circumference = 26658.8832
        spacing = circumference / 3564
        per_bunch = 16
        line = xt.Line(elements=[xt.LineSegmentMap(
            length=circumference, betx=70.0, bety=80.0, qx=0.31, qy=0.32,
            longitudinal_mode="linear_fixed_qs", qs=0.002, bets=731.27,
        )])
        line.particle_ref = xt.Particles(p0c=7e12, _context=context)
        line.build_tracker(_context=context)

        pattern = np.zeros(3564, dtype=np.int64)
        pattern[1:73] = 1
        occupied_zero = np.zeros(3564, dtype=np.int64)
        occupied_zero[:72] = 1
        direct = [np.arange(rank * 18, (rank + 1) * 18) for rank in range(4)]

        primary_rejections = 0
        for name, filling, selections in (
            ("split_train72", pattern, split(pattern, n_chunk=4)),
            ("explicit_selection_control", pattern, direct),
            ("occupied_zero_control", occupied_zero, split(occupied_zero, n_chunk=4)),
            ("single_chunk_control", pattern, split(pattern, n_chunk=1)),
        ):
            rejected = []
            slots_by_rank = []
            all_slots = []
            for rank, selection in enumerate(selections):
                np.random.seed(12345)
                try:
                    particles = xp.generate_matched_gaussian_multibunch_beam(
                        **{keyword: filling}, bunch_selection=selection,
                        bunch_num_particles=per_bunch, bunch_intensity_particles=2.3e11,
                        nemitt_x=2e-6, nemitt_y=2e-6, sigma_z=0.08,
                        line=line, bucket_length=spacing / 10, bunch_spacing_buckets=10,
                        _context=context,
                    )
                except ValueError as error:
                    if str(error) != "`bunch_selection` contains an index outside the filled bunches":
                        raise
                    rejected.append((rank, str(error)))
                    slots_by_rank.append(None)
                    continue
                # Each center is zeta = -slot * spacing; the observed random
                # displacement is under a quarter spacing, so nearest-slot labels
                # have an unambiguous integer interpretation.
                slots = np.rint(-particles.zeta / spacing).astype(int)
                assert np.max(np.abs(particles.zeta + slots * spacing)) < spacing / 4
                assert np.all(particles.state == 1)
                all_slots.extend(slots.tolist())
                slots_by_rank.append(slots[::per_bunch].tolist())
            counts = {int(slot): all_slots.count(int(slot)) for slot in np.flatnonzero(filling)}
            wrong_counts = {slot: count for slot, count in counts.items() if count != per_bunch}
            if name == "split_train72":
                primary_rejections = len(rejected)
            else:
                assert not rejected and not wrong_counts
            first_slots = [None if slots is None else slots[:2] for slots in slots_by_rank]
            print(f"CASE {name}: observed_rejected_ranks={rejected} "
                  f"generated_particles={len(all_slots)} wrong_slot_counts={wrong_counts} "
                  f"first_two_slots_per_rank={first_slots}; "
                  f"expected_rejected_ranks=[] generated_particles={72 * per_bunch} "
                  "wrong_slot_counts={}; derivation=72 occupied slots, "
                  f"{per_bunch} particles per slot; "
                  f"match={not rejected and not wrong_counts}")

        slicer_results = []
        for name, filling in (("leading_empty", pattern), ("occupied_zero", occupied_zero)):
            try:
                xf.UniformBinSlicer(
                    **{keyword: filling}, zeta_range=(-0.4, 0.4), num_slices=4,
                    bunch_spacing_zeta=spacing, _context=context,
                )
                outcome = "accepted"
            except (ValueError, AssertionError) as error:
                if str(error) != "First slot must be filled":
                    raise
                outcome = f"{type(error).__name__}: {error}"
            slicer_results.append((name, outcome))
        print(f"CASE slicer_scope_control: observed={slicer_results}; "
              "expected=leading_empty rejected with 'First slot must be filled', "
              "occupied_zero accepted; derivation=explicit UniformBinSlicer source precondition")
        libraries = sorted({line.split()[-1] for line in Path("/proc/self/maps").read_text().splitlines()
                            if "/xsuite/lib/" in line and ".so" in line})
        assert libraries, "No prebuilt kernel loaded"
        print(f"KERNEL_LIBRARIES {libraries}")
        print("DEFECT REPRODUCED" if primary_rejections else "NOT REPRODUCED")


    if __name__ == "__main__":
        main()

    ```

## Provenance

| Role | Model | Effort | Date | Code examined |
|---|---|---|---|---|
| Found | <span class="bb-nowrap">`gpt-6-astra`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xpart 0.23.24 (`4938a85c97a1d70784723393d5add99332ce0973`), Xsuite 0.69.0 head source set; Python/NumPy split; CPU serial prebuilt generation; compilation forbidden |
| Confirmed<br><small class="bb-scope">leading-empty multi-chunk ordinal partition and head generation rejection</small> | <span class="bb-nowrap">`gpt-6.1-sol`</span> | xhigh | <span class="bb-nowrap">2026-11-13</span> | xpart 0.23.24 (`4938a85c97a1d70784723393d5add99332ce0973`), Xsuite 0.69.0 head source set; Python/NumPy invariants; CPU serial double prebuilt generation; compilation forbidden |

