# One-bit simulation of pure two-qubit states

Computational supplement to [Josep Escrig](https://orcid.org/0000-0002-0918-8148), *One bit suffices to simulate all local projective measurements on any pure two-qubit state*.

The state is written as `√p |00⟩ + √(1−p) |11⟩`, with `1/2 ≤ p ≤ 1`. The paper gives a construction for every value of p under the numerical enclosures and arithmetic assumptions in Sections 5–8. The [interval map](INTERVALS.md) identifies the construction at each boundary. This repository supplies the numerical witnesses, programs and reference results. The [verification record](VERIFICATION.md) reports all 98 checks for rows 2–12, including the two witness reconciliations. It distinguishes repeated computations from checks of stored evidence.

## Check the data

Run the following command at the repository root with Python 3.11 or later.

```bash
python3 -BSu verify.py
```

This standard-library check verifies file hashes, reconstructs the 14 selection intervals using exact rational endpoints and checks the stored integration trees with 12,549 accepted boxes. It finishes with `PASS for the listed structural checks. No integrals were recomputed.`

## Recompute an interval

Use the [setup instructions](REPRODUCE.md#python-environment-for-local-estimates) on Linux. For example, the following commands list the available checks, compare the selector to Table 1, check the panel boundaries, test several arithmetic reserves and then reintegrate the upper radial block.

```bash
python -Bu replay.py --list
python -Bu replay.py cover
python -Bu replay.py radial-3
```

The [reproduction guide](REPRODUCE.md) also covers the near-Bell calculations, the central intervals, both integration trees, the eight quadrature panels and the sector bound. The numerical tasks use local files. They require no network service or optimizer training.

## What is certified?

A witness supplies data for a sufficient inequality over a region of continuous parameters. A checker uses those data to test the inequality and its margin. The [arithmetic notes](ARITHMETIC.md) specify which assumptions enter the tests. Positive surplus is slack in a sufficient inequality. It does not represent an allowed error in a quantum probability. Repeating a calculation with the same code cannot independently establish all its error bounds.

## Contents and reuse

- [Public parameter tables](data/) and [guide by interval](INTERVALS.md)
- [Local checks](checks/), [certificate inventory](certificates/files.tsv) and [integration evidence](proofs/protocols/)
- [Verification record](VERIFICATION.md) and [reference outputs](results/)

Please cite the [author and work](CITATION.cff) and identify the revision of the supplement used. The [MIT license](LICENSE) applies to the author's software. The paper and the standalone numerical data have no separate reuse license in this distribution. External packages retain their own licenses.
