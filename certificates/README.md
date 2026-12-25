# Numerical inputs and local verifiers

All 28 ZIP files are required. Each is a standard archive containing different members of the same relative directory tree. The filenames group the material roughly by type. The files are small enough to track individually. Use [the inventory](files.tsv) for exact locations.

Run `python -Bu replay.py --extract expanded` from the repository root to verify and expand all members. The normal replay prepares its own working directories. Its [task definitions](../replay.py) identify the command for each interval.

## Provenance

The computational source archive has SHA-256 `7d31bd18e0d3c6ad85091560862cf37cd04d81deb5cdc87a96c8ecd50e3f66f1`. The public edition includes the selected data and numerical verifiers, with their original internal path conventions. Dependencies from the historical archive inside it have been unpacked where required. For each member, `files.tsv` records its relative path, uncompressed length, SHA-256 in this release, SHA-256 before editing and one of the following edition labels.

| Label | Meaning |
|---|---|
| `original` | Identical file contents. |
| `inventory` | Rebuilt list of SHA-256 entries for the supplied subset. |
| `excerpt` | Selected sections of a technical note. Original section numbers are retained. |
| `path` | A scratch-directory prefix in a historical log was replaced by a neutral marker. |
| `annotation` | Editorial text removed or replaced. The numerical fields are unchanged. |
| `locator` | Pointer to the corresponding numerical note for a directory lookup. |
| `archive` | Two drivers omit the CRC test of an earlier, superseded ZIP. The optional exploratory fitting command is unavailable. The numerical tests of the selected protocol are unchanged. |

All stored numerical arrays and tabulated direct, complementary and radial witnesses retain their original bytes. The local drivers use nested relative paths. Some also import source from an earlier directory or compile a temporary library. Retaining those paths makes it possible to recompute the inequalities using the original code. Some supporting controls concern earlier parameters. They do not change the active [interval map](../INTERVALS.md).

The archive inventories in the extracted directories cover their respective historical subsets. The top-level `SHA256SUMS` covers the public package. References to old ZIPs, other experiments or exploratory scripts in technical notes and embedded diagnostics are historical. The supported reproduction commands are in [REPRODUCE.md](../REPRODUCE.md).

## Finding a computation after extraction

| Component | Location |
|---|---|
| Active selector and boundary checks | `aud816/indice816.py`, `aud814/baja/empalmes.py` |
| Local geometry below 0.5225 | Directory chain beneath `r807/r791/r790/`. The `disk` helper in `replay.py` resolves the original paths. |
| 0.519–0.520 extension | `aud815/empalme/`, `aud816/ext/`, `aud816/campos/`, `aud816/m/`, `aud816/polo/` |
| Rectangle and panel checks | `r807/r791/r790/estado790.json`, `r807/r791/paneles.csv`, `r807/paneles793.csv`, `r807/datos/` |
| 0.523–0.5375 | `aud814/baja/`, `r807/alta807/`, `aud812/ley/`, `aud812/fusion/`, `aud813/ley/` |
| 0.5375–0.555 | `r807/alta805/`, `r807/motor805/`, `r807/camino804/`, `aud813/alta/` |
| 0.555–0.580 | `aud815/ventana/`, `aud814/relevo/` |
| 0.580–0.619 | `Entangled_ronda_732/`, `aud816/radial/`, `aud815/alto/` |
| Additional error estimates | `quadrature/estimates.md`, `aud813/bolas/Sectores.md` |

For the central calculations, consult `r807/geometria804/Certificado.md`, `r807/alta804/AuditoriaAngular.md`, `r807/alta805/Prueba.md`, `r807/motor805/Media.md`, `r807/comp806/Prueba.md`, `r807/comp806/Cubicos.md`, `r807/alta806/Prueba.md`, `r807/alta806/Relevo.md` and `r807/alta807/Prueba.md`. These records explain the angular estimates, histogram bounds, moment refinements, corner comparisons and numerical guards.
