# Reading Table 1

The state is `√p |00⟩ + √(1−p) |11⟩`. The larger squared Schmidt coefficient is `p`, and several verifiers use `q = 2p − 1`. Square brackets include an endpoint and parentheses exclude it. At exactly 1/2 the paper uses the two-sample construction. At 1 the parties can sample locally.

Every row has a selection interval in [intervals.csv](data/intervals.csv). The flags `incl_min` and `incl_max` are 1 for an included endpoint. Numerical bounds may also hold on a closed interval shared with a neighbouring row.

## Available material by row

The state intervals below are the selection rule. Several numerical witnesses also include a shared endpoint. Run named tasks as `python -Bu replay.py TASK`. Use the separate upper-interval commands in [REPRODUCE.md](REPRODUCE.md).

| Row | Schmidt weight p | Paper | Local material and commands |
|---:|---|---|---|
| 1 | [0.500, 0.514] | §5 | [Near-Bell checks](checks/near_bell/) and [sign correction](checks/signs/). The archived local program is also available as `baseline`. |
| 2 | (0.514, 0.515] | §5 | `disks-1` checks the geometry, direct and complementary cuts and 15 equatorial allocations. |
| 3 | (0.515, 0.517] | §5 | `disks-2` includes the 23 equatorial allocations. The supplementary `disk-control` tests an intermediate construction. |
| 4 | (0.517, 0.518] | §5 | `disks-3` includes 25 equatorial allocations. |
| 5 | (0.518, 0.519) | §5 | `disks-4` includes 50 equatorial regions. Also see the [sign estimates](results/signs.txt). |
| 6 | [0.519, 0.522] | §5 | `join`, `fields`, `polar` cover the extension through 0.520. Use `bands-1` and `bands-2` for the inherited geometry and allocations. |
| 7 | (0.522, 0.5225] | §5 | `rectangles` and `cap` cover the pieces below and above the height split at 0.75. |
| 8 | (0.5225, 0.523) | §5 | `panels-base`, `panels-first` and `panels-last` cover the local fields. Use `cover` for the union and mass overlaps. |
| 9 | [0.523, 0.5375) | §6 | `central-1` through `central-4`. [Fourier table](data/fourier_0.523_0.5375.txt), [band factors](data/band_factors_0.523_0.5375.txt), [36 profile rows](data/profile_0.523_0.5375.csv) |
| 10 | [0.5375, 0.555) | §6 | `central-5` and `central-6`. [Fourier table](data/fourier_0.5375_0.555.txt), [29 profile rows](data/profile_0.5375_0.555.csv) |
| 11 | [0.555, 0.580) | §6 | `central-7`. [Fourier table](data/fourier_0.555_0.580.txt), [one profile row](data/profile_0.555_0.580.csv) |
| 12 | [0.580, 0.619) | §6 | `radial-1`, `radial-2`, `radial-3`. The replay changes its integration routine at 0.590 and 0.607. |
| 13 | [0.619, 0.810) | §7 | [Two integration trees](proofs/protocols/) through 0.6425 and [eight quadrature panels](checks/panels/) for the upper part |
| 14 | [0.810, 1] | §7 | [Sector bounds at 0.810](checks/sectors.py). The written continuation argument extends the estimate. |

## Disks and pentagons

In [disks.csv](data/disks.csv), the last three rows use the functions of q defined in §5. The disk parameters specify only part of each source. Reconstructing the remaining local estimates requires the centre coordinates, mark distributions, priority and overlap rules, together with the field or cut bounds for each row. For row 1, always include the correction for cap arcs in the sign checks.

## Correlated directions

The Fourier tables contain 81 rows indexed by `9i + j` with indices from 0 to 8. Use the normalization rule from §6 to replace the constant coefficient in the last column of each band. For rows 10 and 11 the cubic harmonic vanishes. For row 9 compute the ninth band factor by normalization. For rows 10 and 11 all factors equal one.

The profile CSVs contain the **final** lists of rectangles. The first list already includes the two additional rows specified in §6. Adding them again changes the law. Divide the first three columns by 1,000 and the weight numerator by 10,000,000.

The [certificate archives](certificates/) include the 122,963 direct and complementary records and 59,483 radial boxes discussed in §8. The following counts are for the selected calculations. The q variable used internally is `2p−1`.

| Task | p endpoints | Direct | Complementary | Radial |
|---|---|---:|---:|---:|
| `central-1` | 0.523–0.5231 | 5,360 | 383 | |
| `central-2` | 0.5231–0.525 | 18,536 | 502 | |
| `central-3` | 0.525–0.5285 | 21,092 | 608 | |
| `central-4` | 0.5285–0.5375 | 27,116 | 304 | |
| `central-5` | 0.5375–0.540 | 5,028 | 571 | |
| `central-6` | 0.540–0.555 | 12,410 | 912 | |
| `central-7` | 0.555–0.580 | 29,837 | 304 | |
| `radial-1` | 0.580–0.590 | | | 20,760 |
| `radial-2` | 0.590–0.607 | | | 33,780 |
| `radial-3` | 0.607–0.619 | | | 4,943 |
| **Total** | | **119,379** | **3,584** | **59,483** |

The first radial archive contains 26,108 boxes. Its first two blocks have 15,796 and 4,964 boxes, reaching q = 11/61. They cover the fixed part used through q = 0.180. The remaining 5,348 belong to a superseded continuation. Their partition is checked when reading the archive. They are excluded from the count of active numerical replays.

## Integration trees

The transcript labels `lower` and `gap` identify the trees on [0.619, 0.620] and [0.620, 0.6425], respectively. Both contain the common boundary. The label `gap` is a historical file identifier. Both final audits have zero unresolved nodes. The original root files record the status at initialization. The final counts appear in the [first audit](proofs/protocols/extension_0619_0620/evidence/lower_independent_audit.json) and [second audit](proofs/protocols/upper_bridge_062_06425/evidence/gap_independent_audit.json).
