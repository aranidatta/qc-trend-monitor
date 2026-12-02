"""
Synthetic CS&T-style daily performance QC for three BD instruments.

Everything here is SYNTHETIC. Instrument configurations, baselines, noise
levels and CS&T pass/warn/fail thresholds are illustrative assumptions,
not BD specifications and not data from any real core.

Scenarios built in (2025 calendar):
  1. LSRFortessa red laser degrades gradually (May-July), CS&T passes with
     warnings for a few runs, then fails; BD replaces the laser; re-baseline.
  2. FACSCanto II bead-lot change in September (step shift, re-baselined).
  3. FACSAria transient fluidics fault in March: one failed run, rerun after
     cleaning passes (deviation, not drift).
"""
import numpy as np
import pandas as pd

RNG = np.random.default_rng(20251)
START, END = "2025-01-06", "2025-12-19"
PMT_EXPONENT = 7.0          # PMT gain ~ V^k; used to convert laser power loss to PMTV rise
PMTV_SD = 3.0               # day-to-day PMTV noise (V)
RCV_SD = 0.12               # day-to-day rCV noise (%)

# Assumed CS&T-like thresholds (placeholders; confirm against BD documentation)
WARN_DPMTV = 50.0           # PMTV change from CS&T baseline (V) -> "passed with warnings"
FAIL_DPMTV = 100.0          # -> "failed"
FAIL_RCV = 6.0              # rCV (%) -> "failed"

INSTRUMENTS = {
    "LSRFortessa": {
        "usage": 0.95,
        "lasers": {
            "Violet 405": ["BV421", "BV510", "BV605", "BV711"],
            "Blue 488": ["FITC", "PerCP-Cy5.5"],
            "YG 561": ["PE", "PE-CF594", "PE-Cy7"],
            "Red 640": ["APC", "AF700", "APC-Cy7"],
        },
    },
    "FACSAria": {
        "usage": 0.85,
        "lasers": {
            "Violet 405": ["BV421", "BV510"],
            "Blue 488": ["FITC", "PE", "PE-TxRed", "PerCP-Cy5.5", "PE-Cy7"],
            "Red 633": ["APC", "AF700", "APC-Cy7"],
        },
    },
    "FACSCanto II": {
        "usage": 0.45,
        "lasers": {
            "Violet 405": ["V450", "V500"],
            "Blue 488": ["FITC", "PE", "PerCP-Cy5.5", "PE-Cy7"],
            "Red 633": ["APC", "APC-Cy7"],
        },
    },
}

# Fortessa red-laser degradation profile
DEGRADE_START = pd.Timestamp("2025-05-05")
DEGRADE_DAYS = 70
DEGRADE_FLOOR = 0.25        # relative power at end of profile
DEGRADE_SHAPE = 6.0         # slow start, accelerating loss
SERVICE_LAG_DAYS = 3        # lock -> BD laser replacement

CANTO_LOT_CHANGE = pd.Timestamp("2025-09-15")
ARIA_FLUIDICS_DAY = pd.Timestamp("2025-03-12")


def red_laser_power(day):
    t = (day - DEGRADE_START).days
    if t <= 0:
        return 1.0
    x = min(t / DEGRADE_DAYS, 1.0)
    return 1.0 - (1.0 - DEGRADE_FLOOR) * x ** DEGRADE_SHAPE


def schedule(usage):
    days = pd.bdate_range(START, END)
    used = RNG.random(len(days)) < usage
    run_days = set(days[used])
    # weekly run when an instrument was not requested all week (Friday)
    for _, week in pd.Series(days, index=days).groupby(days.to_period("W")):
        if not any(d in run_days for d in week):
            run_days.add(week.iloc[-1])
    return sorted(run_days)


def cst_status(dpmtv, rcv):
    if dpmtv.abs().max() > FAIL_DPMTV or rcv.max() > FAIL_RCV:
        return "Failed"
    if dpmtv.abs().max() > WARN_DPMTV:
        return "Passed with warnings"
    return "Passed"


def main():
    import os
    os.makedirs("data", exist_ok=True)
    rows, events = [], []
    for inst, cfg in INSTRUMENTS.items():
        dets = [(l, d) for l, ds in cfg["lasers"].items() for d in ds]
        base_v = {d: RNG.uniform(420, 640) for _, d in dets}      # CS&T baseline PMTV
        base_rcv = {d: RNG.uniform(2.4, 3.8) for _, d in dets}
        offset = {d: 0.0 for _, d in dets}                          # current target offset (lot)
        bead_lot = "LOT-A1"
        locked_until = None
        replaced = False
        events.append(dict(date=START, instrument=inst, event="Baseline established",
                           detail=f"CS&T baseline, bead lot {bead_lot}"))

        for day in schedule(cfg["usage"]):
            if locked_until is not None and day < locked_until:
                continue
            if locked_until is not None and day >= locked_until:
                events.append(dict(date=day.date(), instrument=inst, event="Service",
                                   detail="BD field service: red laser replaced; new CS&T baseline"))
                base_v = {d: v + RNG.normal(0, 4) for d, v in base_v.items()}
                locked_until, replaced = None, True

            if inst == "FACSCanto II" and day >= CANTO_LOT_CHANGE and bead_lot == "LOT-A1":
                bead_lot = "LOT-B2"
                offset = {d: RNG.normal(0, 7) for _, d in dets}
                events.append(dict(date=day.date(), instrument=inst, event="Bead lot change",
                                   detail="New CS&T bead lot LOT-B2 loaded; lot-specific targets"))

            attempts = [1]
            if inst == "FACSAria" and day == ARIA_FLUIDICS_DAY:
                attempts = [1, 2]

            for attempt in attempts:
                recs = []
                for laser, det in dets:
                    p = 1.0
                    if inst == "LSRFortessa" and laser.startswith("Red") and not replaced:
                        p = red_laser_power(day)
                    v_true = base_v[det] * p ** (-1.0 / PMT_EXPONENT) + offset[det]
                    v = v_true + RNG.normal(0, PMTV_SD)
                    rcv = base_rcv[det] * (1 + 0.35 * (p ** -0.5 - 1)) + RNG.normal(0, RCV_SD)
                    if inst == "FACSAria" and day == ARIA_FLUIDICS_DAY and attempt == 1:
                        rcv += RNG.uniform(3.5, 5.0)      # partial clog: CVs blow out on all lasers
                        v += RNG.normal(0, 8)
                    recs.append(dict(date=day.date(), instrument=inst, run=attempt, laser=laser,
                                     detector=det, pmtv=round(v, 1), pmtv_baseline=round(base_v[det], 1),
                                     rcv_pct=round(rcv, 2), bead_lot=bead_lot))
                df = pd.DataFrame(recs)
                status = cst_status(df.pmtv - df.pmtv_baseline, df.rcv_pct)
                df["cst_result"] = status
                rows.append(df)

                if status == "Failed" and inst == "FACSAria":
                    events.append(dict(date=day.date(), instrument=inst, event="Deviation",
                                       detail="CS&T failed (rCV, all lasers); fluidics cleaned, sample port flushed; rerun"))
                if status == "Failed" and inst == "LSRFortessa" and not replaced:
                    events.append(dict(date=day.date(), instrument=inst, event="Instrument locked",
                                       detail="CS&T failed after reruns/cleaning; BD service called; locked in scheduler"))
                    locked_until = day + pd.Timedelta(days=SERVICE_LAG_DAYS)

    data = pd.concat(rows, ignore_index=True)
    data.to_csv("data/cst_runs.csv", index=False)
    pd.DataFrame(events).to_csv("data/events.csv", index=False)
    print(f"{len(data)} detector rows, {data.groupby(['instrument','date','run']).ngroups} CS&T runs")
    print(data.groupby(["instrument", "cst_result"]).apply(
        lambda g: g.groupby(["date", "run"]).ngroups).unstack(fill_value=0))


if __name__ == "__main__":
    main()
