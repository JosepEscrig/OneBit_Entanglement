# Verification record

**All listed numerical replays for rows 2–12 passed.** The checks cover the interval from 0.514 to the shared boundary at 0.619. They include 119,379 direct and 3,584 complementary records in the central construction, and 59,483 active radial boxes. All 481 initial witnesses and the two later collections of 1,914 and 1,309 witnesses were checked against their respective data. The arithmetic assumptions in Sections 5–8 remain in force.

Recorded 2026-12-25T22:07+01:00. This supplement is a separate record of checks performed after the manuscript snapshot. The table covers the middle part of the proof with selection intervals in [Table 1](INTERVALS.md). A closed numerical test box may extend to the boundary of the next row.

| Task | Calculation | Result |
|---|---|---|
| `cover` | Table 1, rectangle and panel coverage, file and engine correspondence | Pass |
| `disks-index` | Inherited numerical records, signs, masks and joins | Pass |
| `central-index` | Direct, complementary and radial partitions, prices and radial controls | Pass |
| `controls` | Arithmetic cross-checks, profile tests and supporting estimates | Pass |
| `disks-1` | (0.514, 0.515]  Geometry and 15 equatorial allocations | Pass |
| `disks-2` | (0.515, 0.517]  Geometry and 23 equatorial allocations | Pass |
| `disks-3` | (0.517, 0.518]  Geometry and 25 equatorial allocations | Pass |
| `disks-4` | (0.518, 0.519)  Geometry and 50 equatorial allocations | Pass |
| `join` | [0.519, 0.520]  Prices, large cuts and complementary cuts | Pass |
| `fields` | [0.519, 0.520]  The 41 exterior allocations and 65 interior fields | Pass |
| `polar` | [0.519, 0.520]  Three polar fields | Pass |
| `bands-1` | Supporting geometry and payments for the disk extension | Pass |
| `bands-2` | [0.520, 0.522]  Local geometry, prices, masks, allocations and payments | Pass |
| `cap` | (0.522, 0.5225]  Polar and high-inclination domains | Pass |
| `rectangles` | (0.522, 0.5225]  Remaining rectangles and exterior | Pass |
| `panels-base` | (0.5225, 0.523)  Initial fields and complementary checks | Pass |
| `panels-first` | (0.5225, 0.523)  First 1,914 witness files | Pass |
| `panels-last` | (0.5225, 0.523)  Remaining 1,309 witness files | Pass |
| `central-1` | [0.523, 0.5231]  5,360 direct and 383 complementary records | Pass |
| `central-2` | [0.5231, 0.525]  18,536 direct and 502 complementary records | Pass |
| `central-3` | [0.525, 0.5285]  21,092 direct and 608 complementary records | Pass |
| `central-4` | [0.5285, 0.5375]  27,116 direct and 304 complementary records | Pass |
| `central-5` | [0.5375, 0.540]  5,028 direct and 571 complementary records | Pass |
| `central-6` | [0.540, 0.555]  12,410 direct and 912 complementary records | Pass |
| `central-7` | [0.555, 0.580]  29,837 direct and 304 complementary records | Pass |
| `radial-1` | [0.580, 0.590]  20,760 boxes for the fixed parameter | Pass |
| `radial-2` | [0.590, 0.607]  33,780 boxes for the continuous radial source | Pass |
| `radial-3` | [0.607, 0.619]  4,943 boxes for its upper part | Pass |
| `disk-control` | Additional cross-check for the intermediate disk construction | Pass |

The [run index](results/middle/runs.csv) contains 98 successful check records and the SHA-256 digest of each supplied transcript. Two records reconcile the per-witness logs from the large panel calculations. Each transcript omits the private launch path and replaces temporary path prefixes. For the two panel lists the transcript is the output of the final reconciliation, and its time is the reconciliation time. Timings include overlaps between concurrent jobs. The principal commands use [replay.py](replay.py). Some lower-level messages describe historical ranges or an intermediate reduction, including a partial join. The separate fields and polar checks address the remaining pieces of that join.

## Correspondence with the archived calculations

- The source restoration checked 10,634 distinct files against the applicable manifests. The two input snapshots for the last panel calculation contained 7,348 and 9,158 source files before publication edits. In the public package the inventory lists the digest of each retained file and the nature of any editorial change.
- The two large panel replays used the original single-file checking routines. One process read each list in order. Other workers checked batches from the opposite end. The streams could overlap at the join. A reconciliation checked each file name against an actual successful return. The stopping rule requires a successful result for every name. Repeated evaluations of the same file count once. The exit code for each reconciled list refers to that final check. Both sequential processes were stopped after reconciliation, when every remaining file had already passed on another worker. Each panel ledger records the batch that provided the successful result for that file. Batch ranges use zero-based indices with both endpoints included. The [first witness ledger](results/middle/panels-first.csv) and [second witness ledger](results/middle/panels-last.csv) assign one successful execution per file. The public commands evaluate the lists in their original order.
- The panel check reconstructs the sets of 1,914 and 1,309 witnesses separately. The original 481 direct witnesses are in a third folder. The 5,748 panels are the covering pieces. Witness counts and panel counts serve different purposes.
- Five of the direct runs used disjoint interleaved index lists for load balancing. For a table of length n the five lists are `range(j,n,5)` for j = 0,…,4. The public command evaluates the same records in one sequence. The seven 304-record complementary blocks for tasks 3, 4, 6 and 7 share a single log under `complementary`. The 86 polar rows for task 5 are counted once among the 5,028 direct checks.
- The principal direct and radial drivers call the original local routines and check the recorded outputs. The two active fixed radial blocks are re-evaluated with the undefined-behavior sanitizer. No search for alternative protocols is required.
- The historical full-disk drivers include a few ancillary comparisons. Their public editions omit an obsolete ZIP integrity step and the fitting option documented in [the inventory guide](certificates/README.md). Historical negative examples or intermediate messages about further subdivision are distinct from an unsuccessful final exit.

## Other intervals

The near-Bell [reference run](results/near_bell.txt) and [sign correction](results/signs.txt) cover the lower endpoint. For `0.619 ≤ p ≤ 0.6425`, the [previous full replay](results/replay.txt) compares every accepted box in both integration trees. The reference results for the [eight upper panels](results/panels.txt) and [sector bound](results/sectors.txt) accompany the corresponding commands in [REPRODUCE.md](REPRODUCE.md).

A successful replay means the numerical routine accepted its data under the stated assumptions. The written error estimates still require independent mathematical review. See [ARITHMETIC.md](ARITHMETIC.md) for the scope of the additional rational checks.
