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
