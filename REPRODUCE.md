# Reproducing the numerical checks

Run the commands below from the repository root in a clean directory on Linux. Keep Python assertions enabled for every check. A nonzero exit status means that the requested check did not complete successfully. Read the [interval map](INTERVALS.md) for what each run covers.

## Quick check

```bash
python3 -BSu verify.py
```

This command uses only the Python standard library. The reference environment is CPython 3.12.16 on Linux x86-64. The manifest covers code, data, reference results and pinned Python dependencies. An optional check compares the table in a separate single-file TeX source containing the label `tab:cover`. For example, with the original source in the parent directory, use

```bash
python3 -BSu verify.py --source ../main.tex
```

The check compares interval boundaries, inclusion flags, the two centre counts and the disk scales. It does not derive all protocol parameters from the text. The supplied table excerpt comes from the manuscript dated 25 December 2026. The SHA-256 of that full single-file source is `dbcacf18a0920e9f214d9fcbb5d74642a1010fb2955b468a30344352f79199f7`.

## Integration trees

The C++ programs require GNU C++ with C++17 support, a linker able to find `libmpfr.so.6` and GMP. The reference compiler is GCC 14.2.0. The verifiers check for MPFR **4.2.2** in the output. Another version may fail the exact comparison. Run the short sample before scheduling the full computation.

```bash
python3 -Bu checks/replay.py --sample -j 2 --csv sample.csv
cmp sample.csv results/sample.csv
```

This recomputes 14 cases with small margins, two per tree and quadrature resolution. A successful sample does not certify the other cases. The following commands run both trees in full. Set the worker count to match the available resources.

```bash
python3 -Bu checks/replay.py -j 8 --csv recomputed.csv
cmp recomputed.csv results/integrals.csv
python3 -BSu verify.py --csv recomputed.csv
```

| Range of p | N = 512 | N = 1024 | N = 2048 | N = 4096 | Total |
|---|---:|---:|---:|---:|---:|
| [0.619, 0.620] | 1,199 | 2,584 | 747 | 0 | 4,530 |
| [0.620, 0.6425] | 6,280 | 1,062 | 113 | 564 | 8,019 |

The reference run took approximately 16.5 minutes with eight workers. Runtime varies by machine. The replay uses the archived inputs, compiles both programs in a temporary directory, and compares all 19 output fields other than elapsed time. The [full run record](results/replay.txt) gives the smallest printed lower bounds and the transcript digest. The expected full CSV SHA-256 is `af3c6415c6ef8339a017fe9d3df3e5834606f701974cb62b8436b1f0f4d4ee93`.

The structural check uses exact rational values of saved binary64 endpoints to rebuild the trees and the affine bounds. The replay repeats the original integration algorithm. Both rely on the written justification of the enclosures and rounding assumptions. Investigate any discrepancy before interpreting it as an error in the theorem.

## Python environment for local estimates

Use a separate environment with the pinned versions for the remaining commands.

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

The calculations from 0.514 to 0.619 also use Bash, GNU core utilities, a C++20 compiler with OpenMP and sanitizer support, and Python's ability to load shared libraries. Both `python` and `python3` should resolve to the activated environment. Use a local filesystem that permits temporary executables and symbolic links. Reserve several GB of temporary space and RAM per process. Jobs may allocate several GB even when only one thread is requested. The reference environment is Linux x86-64, Python 3.12.16 and GCC 14.2.0. Use the same numerical stack for comparisons. Do not pass `-O` to Python or enable fast-math.

## From 0.514 to 0.619

Start with the checks of the data and the recorded partitions.

```bash
python -Bu replay.py --list
python -Bu replay.py cover disks-index central-index controls
```

The program verifies the outer hashes, reconstructs the inputs in a temporary directory, verifies every member and gives each task a clean working copy. A successful command prints a `PASS` line for each completed task. `cover` checks the selector, the public tables, geometric domains and selected reserves. The index tasks read the archived partitions and rerun several local checks. `controls` includes profile, sign and cross-implementation tests. Some historical diagnostics deliberately test regimes where a proposed bound fails. Use the active interval map and the task exit status.

For all the numerical jobs in this interval, including those checks, run the following command. This is a long CPU calculation. The default runs tasks in sequence. A workstation may need days to complete it.

```bash
python -Bu replay.py --full > middle.log 2>&1
```

For scheduling, use the task names in [INTERVALS.md](INTERVALS.md) and run separate commands. Each invocation can start in a clean checkout. For example, the following commands recalculate the extension and the three radial blocks.

```bash
python -Bu replay.py join fields polar
python -Bu replay.py radial-1 radial-2 radial-3
```

The `--full` option covers rows 2–12. The two optional tasks `baseline` and `disk-control` refer to row 1 and an intermediate comparison. Use the separate commands in this guide for the end intervals. A failed job exits with a nonzero status. Keep the output and rerun the affected task on its own. There is no need to redo previously completed tasks.

### Inspecting the witnesses

```bash
python -Bu replay.py --extract expanded
```

Choose a new directory. No files are downloaded. The 28 archives under [certificates](certificates/) contain separate members of one directory tree. Keep all of them. The [inventory](certificates/files.tsv) gives every expanded path, byte count, public digest and source digest. The main entry point isolates the two collections of 1,914 and 1,309 witnesses before executing their original checks. In particular, running an older program directly from a more recent directory can cause a file-pattern search to pick up the wrong set of witnesses. The 481 initial witnesses have a separate directory.

On the first invocation, set `TMPDIR` to an existing writable directory on a larger disk if needed. The replay sets numerical thread limits and removes the temporary trees on normal exit.

## Near maximal entanglement

```bash
python -Bu checks/run.py near-bell
```

The program first executes the [sign correction](results/signs.txt), which covers eight ambiguous cap cells on the meshes used in the paper. It then runs the geometry, margin, equatorial allocation, direct cut and complementary cut programs for the first row. Allow several minutes and several GB of memory. For just the sign checks, run `python -Bu checks/run.py signs`.

The [reference output](results/near_bell.txt) contains 11 successful allocations, 3,614 direct boxes and 1,934 complementary boxes. In the Spanish output, a successful allocation starts with “Reparto válido”. The last two reported margins exceed 0.0001. These margins are slack in sufficient inequalities. They do not measure error in the simulated probabilities.

For the original local driver including the auxiliary tests, use `python -Bu replay.py baseline`. Include the separate sign check when reviewing the first five rows. Historical demonstrations of finitely many measurement choices are ancillary tests.

## Product panels and sectors

```bash
python -Bu checks/run.py panels
python -Bu checks/run.py sectors
```

The panel command checks the derivative bounds and recomputes eight C++ quadratures in a temporary directory using GCC and its signed-overflow sanitizer. It compares each output with the stored panel. The last number of each tuple in the [panel results](results/panels.txt) is the scaled residual margin.

The sector command uses the Arb arithmetic in python-flint. At p = 0.810 the [reference output](results/sectors.txt) reports A < 0.54993, Λ < 0.44967 and S/b > 0.0024. Consult §7 for how the estimates extend to higher p.

## Interpreting the files

Only the documented commands are entry points. The `proofs/` directory preserves the original programs, headers, tree contents and audit records. The main checker uses the tree arithmetic in `checks/hall.py` with the legacy external archive reader removed. Historical auditor files are retained because their hashes are part of the certificate records. The numerical source files retain their original module names. Program output in Spanish is preserved to allow direct comparison.

Use [ARITHMETIC.md](ARITHMETIC.md) for what is assumed in the enclosures and [VERIFICATION.md](VERIFICATION.md) for what was executed for this release.
