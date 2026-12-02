# QC monitor run summary

- QC file: `data/cst_runs.csv`
- Event log: `data/events.csv`

## Data analysed

| Instrument | First run | Last run | Accepted runs | Detectors | Baseline periods |
|---|---|---|---|---|---|
| FACSAria | 2025-01-07 | 2025-12-18 | 217 | 10 | 1 |
| FACSCanto II | 2025-01-07 | 2025-12-18 | 112 | 8 | 2 |
| LSRFortessa | 2025-01-06 | 2025-12-19 | 236 | 12 | 2 |

## Laser-level episodes

1. **LSRFortessa, Red 640**: first flag 2025-06-17, confirmed 2025-06-17 (AF700, APC, APC-Cy7); first instrument QC alert 2025-07-08, 21 days later. See `CAPA_draft_001.md`.

## Single-run excursions on two or more lasers (not escalated)

None.

## QC failures resolved by a same-day rerun

Only the accepted run each day is trended. These deviations should be in the logbook:

- FACSAria, 2025-03-12: 2 attempts; the accepted run passed

## Rule hits

402 rule hits in total, 257 of them trend rules (4-1s, 10x, CUSUM). Hits on a single detector are notices only; see `rule_hits.csv`.
