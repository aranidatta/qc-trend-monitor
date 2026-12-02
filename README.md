# Predictive QC Monitoring for Flow Cytometers

`qc_monitor.py` reads the daily performance-QC results a flow cytometry core already collects (for example, BD CS&T), finds laser-level drift before the instrument's own pass/warning/fail check reacts, and drafts a corrective and preventive action (CAPA) record for the core manager to review.

**The example data in this repository are simulated.** The method has not yet been validated on real instrument records. See [Limitations](#limitations).

## Why

Daily bead-based QC reports pass, warning or failure against fixed thresholds. A degrading laser can pass for weeks while the PMT voltage needed to reach the bead targets rises steadily. By the time a warning appears, failure is often a few runs away. For a shared core, that means a locked instrument, lost bookings and an unplanned service call. The trend is visible in the daily data long before the threshold is crossed.

## Quick start

Requires Python 3.9 or later.

```
pip install -r requirements.txt
python generate_data.py
python qc_monitor.py --qc data/cst_runs.csv --events data/events.csv --warn-v 50 --fail-v 100
```

`generate_data.py` writes a simulated year (2025) of daily QC for a FACSAria, an LSRFortessa and a FACSCanto II. `qc_monitor.py` analyses it and writes results to `out/`.

The results of that run are already in `example_output/`, so you can see what the program produces without running it:

![PMT voltage trend for the LSRFortessa red laser](example_output/episode_001_trend.png)

## Using your own data

Export your daily QC history to a CSV with one row per detector per QC run, then run:

```
python qc_monitor.py --qc my_qc.csv --events my_events.csv --out results
```

### QC file (required)

| Column | Required | Meaning |
|---|---|---|
| `date` | yes | Date of the QC run, YYYY-MM-DD |
| `instrument` | yes | Instrument name, e.g. LSRFortessa |
| `laser` | yes | Laser the detector sits on, e.g. Red 640 |
| `detector` | yes | Detector or parameter name, e.g. APC |
| `pmtv` | yes | PMT voltage set by the QC run (V) |
| `rcv_pct` | yes | Robust CV of the bead peak (%) |
| `qc_result` | yes | The instrument's own verdict: Passed, Passed with warnings or Failed (`cst_result` is also accepted) |
| `run` | no | Attempt number that day (1, 2, ...). The last attempt each day is the one analysed |
| `pmtv_baseline` | no | The instrument's own baseline PMT voltage, used on the trend chart |
| `bead_lot` | no | QC bead lot |

### Event log (strongly recommended)

| Column | Meaning |
|---|---|
| `date` | Date of the event |
| `instrument` | Instrument name, matching the QC file |
| `event` | `Baseline established`, `Service` or `Bead lot change` reset the baseline. Any other text, such as `Deviation`, is kept as a record |
| `detail` | Optional free text |

Blank templates are in `templates/`. If a column is missing or a value cannot be read, the program stops and names the column and row.

## What it does

1. Keeps the accepted QC run for each instrument and day.
2. Sets a baseline from the first 20 accepted runs, and again after every service visit or bead-lot change in the event log. Noise is estimated as a pooled standard deviation across the instrument's detectors, which is far more stable than a 20-run estimate per detector.
3. Converts each PMT voltage and rCV to a z-score against that baseline and applies Westgard-style rules (1-3s, 2-2s, 4-1s, 10x) and a one-sided cumulative sum (CUSUM) that is sensitive to slow, steady drift.
4. Treats a rule on a single detector as a notice only. It raises an episode only when at least half the detectors on one laser (and at least two) drift in the same direction within five runs.
5. For each episode, writes a CAPA draft with the evidence and proposed containment, corrective and preventive actions. The draft is generated from a fixed template, so the same data always gives the same draft. Nothing in it is authorised until a person signs it off.

## Outputs

| File | Contents |
|---|---|
| `summary.md` | Data analysed, episodes found, multi-laser one-day excursions, QC failures resolved by a same-day rerun, data warnings |
| `episodes.csv` | One row per laser-level episode |
| `rule_hits.csv` | Every rule violation, per detector |
| `CAPA_draft_NNN.md` | CAPA draft for each episode |
| `episode_NNN_trend.png` | PMT voltage trend for the affected laser, with the monitor's confirmation and the instrument's own QC alerts |
| `episode_NNN_levey_jennings.png` | Levey-Jennings chart for the first detector to fire |

`--warn-v` and `--fail-v` only draw reference lines on the trend chart. Set them to your instrument's QC thresholds if you know them.

## Results on the simulated year

| Scenario | Instrument QC | Monitor |
|---|---|---|
| LSRFortessa red-laser degradation | 4 runs passed with warnings from 8 Jul, failed 14 Jul | Laser-level drift confirmed 17 Jun, 21 days before the first QC warning |
| FACSAria fluidics fault, 12 Mar | Failed; passed after cleaning and a rerun | Not escalated; listed as a same-day rerun |
| FACSCanto II bead-lot change, Sep | Passed | No episode when the change is logged |
| Same data, bead-lot change left out of the event log | | 2 false episodes on the FACSCanto II |
| Same data, no event log at all | | 4 false episodes |

The last two rows show that the event log is part of the QC system, not a record kept beside it. To reproduce them, delete the `Bead lot change` row from `data/events.csv`, or run without `--events`.

## Limitations

- The 21-day lead time comes from the simulated degradation profile and noise level. It shows the method can detect steady drift before a threshold alarm; it is not an estimate of performance on real instruments.
- The +50 V and +100 V thresholds in the quick start are placeholders, not vendor specifications.
- Rule settings and the five-run, half-the-laser escalation gate are in the settings block at the top of `qc_monitor.py` and may need tuning for a given facility.
- Sort-setup QC (drop-delay beads) is not modelled.
- Validation against retrospective QC records from instruments with documented laser failures is the next step.

## Files

- `qc_monitor.py`: reads your data, runs the analysis and writes all outputs
- `generate_data.py`: simulated data for demonstration and testing
- `templates/`: blank input templates
- `example_output/`: results of the quick-start run on the simulated data
- `requirements.txt`: Python packages needed
- `LICENSE`: MIT license

## Author

Concept and QC design: Arani Datta. Code developed with AI assistance.

Submitted as a poster abstract to the ABRF 2027 Annual Meeting.

## Trademarks

BD, CS&T, FACSAria, LSRFortessa and FACSCanto are trademarks of Becton, Dickinson and Company. This project is not affiliated with or endorsed by BD.

## License

MIT. See `LICENSE`.
