# CAPA DRAFT 001: LSRFortessa, Red 640 laser-level drift

**Status:** DRAFT, machine-generated from QC trend rules. Requires review, root-cause confirmation and sign-off by the core manager. No action below is authorised until approved.

| Field | Entry |
|---|---|
| Instrument | LSRFortessa |
| Affected subsystem | Red 640 laser path (3 of 3 detectors) |
| Trend first flagged | 2025-06-17 |
| Drift confirmed (laser level) | 2025-06-17 |
| Instrument QC status on confirmation date | Passed |
| Data source | Daily performance QC, accepted run per day |

## 1. Description of nonconformance

PMT voltages on the Red 640 detectors moved upward together against the current baseline. By 2025-06-17, AF700 and APC-Cy7 had triggered PMTV trend rules in the same direction, meeting the laser-level threshold (2 of 3 detectors). Detectors on other lasers did not move in concert. The instrument's own QC was still reporting Passed, so no automatic alert had occurred.

## 2. Evidence on confirmation date

| Detector | PMTV (V) | Baseline mean (V) | z | rCV (%) | rCV z |
|---|---|---|---|---|---|
| AF700 | 527.0 | 514.7 | +4.3 | 2.75 | +0.6 |
| APC | 495.5 | 486.9 | +3.0 | 2.56 | +0.9 |
| APC-Cy7 | 606.9 | 602.5 | +1.5 | 3.20 | +1.9 |

PMTV rule hits on this laser, ten runs before first flag to confirmation:

| Date | Detector | Rule |
|---|---|---|
| 2025-06-13 | APC-Cy7 | 1-3s |
| 2025-06-17 | AF700 | 1-3s, CUSUM |
| 2025-06-17 | APC-Cy7 | CUSUM |

## 3. Preliminary assessment

A concerted PMTV shift confined to one laser, with rCV beginning to widen, is consistent with changing laser output or laser-path misalignment. Fluidics or bead problems would be expected to affect all lasers. Confirm before acting: review laser power and current readings in the service log, inspect laser delay and area scaling values, and rule out an unlogged bead-lot or target-value change.

## 4. Containment (proposed)

- Notify users running panels that depend on Red 640 fluorochromes; advise application-specific settings checks before acquisition.
- Run performance QC on this instrument every working day, including unbooked days, until the episode is closed.
- Record in the instrument logbook and attach this draft to the deviation record.

## 5. Corrective action (proposed)

- Open a vendor service request with the trend export attached; request laser power verification.
- If confirmed, schedule laser replacement or realignment, then re-establish the QC baseline and update application settings.

## 6. Preventive action (proposed)

- Retain laser-level trend review in the weekly QC review; escalate on confirmed laser-level drift rather than waiting for instrument QC warnings.
- Review whether other instruments share the same laser model and service age.

## 7. Effectiveness check

- 20 consecutive accepted QC runs after the fix with no trend rule on Red 640 detectors.
- Repeat a bead-based application-settings check for affected panels.

## 8. Comparison with the instrument's own QC

The instrument's QC first reported a warning on 2025-07-08 and failed on 2025-07-14 after 4 warning runs. The trend monitor confirmed the drift 21 days before the instrument's first QC alert.

| Prepared by | Reviewed by | Approved by | Date closed |
|---|---|---|---|
| QC trend monitor (draft) | | | |
