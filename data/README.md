# Data directory

This directory is intentionally empty in the repository. All datasets are public and must be
downloaded from the Gene Expression Omnibus (GEO).

| File to create | GEO accession | Platform | Size (series matrix) |
|---|---|---|---|
| `GSE65682_series_matrix.txt.gz` | [GSE65682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65682) | GPL13667 (HG-U219) | 107,130,282 bytes |
| `GSE95233_series_matrix.txt.gz` | [GSE95233](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95233) | GPL570 (HG-U133 Plus 2.0) | ~34 MB |
| `GSE57065_series_matrix.txt.gz` | [GSE57065](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57065) | GPL570 (HG-U133 Plus 2.0) | ~19 MB |

## Download

```bash
BASE=https://ftp-trace.ncbi.nlm.nih.gov/geo/series
curl -L -o GSE65682_series_matrix.txt.gz $BASE/GSE65nnn/GSE65682/matrix/GSE65682_series_matrix.txt.gz
curl -L -o GSE95233_series_matrix.txt.gz $BASE/GSE95nnn/GSE95233/matrix/GSE95233_series_matrix.txt.gz
curl -L -o GSE57065_series_matrix.txt.gz $BASE/GSE57nnn/GSE57065/matrix/GSE57065_series_matrix.txt.gz
```

`ftp-trace.ncbi.nlm.nih.gov` is generally faster than `ftp.ncbi.nlm.nih.gov`. For the 107 MB
GSE65682 file, six concurrent range requests complete in roughly 20 minutes from mainland China,
whereas a single connection may take several hours.

## Verification

```bash
# exact expected size for GSE65682
stat -c %s GSE65682_series_matrix.txt.gz     # 107130282

# gzip integrity
gzip -t GSE65682_series_matrix.txt.gz && echo OK
```

If `gzip -t` fails, the file is truncated or chunk boundaries were mis-merged; re-download rather
than attempting to repair.

## Cohort composition (for reference)

- **GSE65682** — 802 samples; 479 carry both a discovery/validation annotation and 28-day mortality
  (263 discovery, 216 internal validation; 114 deaths). Remaining 323 samples are healthy
  volunteers, an ICU-acquired-infection cohort and an abdominal-sepsis cohort without outcome data.
- **GSE95233** — 51 patients with septic shock sampled twice (admission and day 2–3; 102 samples)
  plus 22 healthy volunteers. 28-day mortality 17/51.
- **GSE57065** — 28 patients with septic shock sampled at 0, 24 and 48 h (82 samples) plus
  25 healthy volunteers. No mortality data; SAPS II only.
