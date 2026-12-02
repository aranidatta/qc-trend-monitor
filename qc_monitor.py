#!/usr/bin/env python3
"""
Predictive QC monitoring for flow cytometers.

Reads daily performance-QC results (one row per detector per QC run, e.g. from
BD CS&T) and an optional event log, applies statistical trend rules to each
detector, escalates only drift that is confirmed across one laser, and writes:

    rule_hits.csv        every rule violation, per detector
    episodes.csv         laser-level drift episodes
    CAPA_draft_NNN.md    one corrective and preventive action draft per episode
    episode_NNN_*.png    a trend chart and a Levey-Jennings chart per episode
    summary.md           what was analysed, what was found, any data warnings

Usage:
    python qc_monitor.py --qc my_qc.csv
    python qc_monitor.py --qc my_qc.csv --events my_events.csv --out results
    python qc_monitor.py --qc my_qc.csv --warn-v 50 --fail-v 100

Input formats are described in README.md; blank templates are in templates/.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

# ----------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------
BASELINE_N = 20                      # accepted runs used to set each baseline
SD_FLOOR = {"pmtv": 2.0, "rcv_pct": 0.08}
CUSUM_K, CUSUM_H = 0.5, 5.0
TREND_RULES = {"4-1s", "10x", "CUSUM"}
EPISODE_WINDOW_RUNS = 5              # detectors must agree within this many runs
EPISODE_MIN_FRACTION = 0.5           # ...and at least this share of a laser's detectors

REBASELINE_EVENTS = {"Baseline established", "Service", "Bead lot change"}
EVENT_ALIASES = {
    "baseline": "Baseline established", "baseline established": "Baseline established",
    "new baseline": "Baseline established", "service": "Service", "service visit": "Service",
    "bead lot change": "Bead lot change", "bead-lot change": "Bead lot change",
    "new bead lot": "Bead lot change",
}

QC_REQUIRED = ["date", "instrument", "laser", "detector", "pmtv", "rcv_pct", "qc_result"]
QC_ALIASES = {"cst_result": "qc_result", "rcv": "rcv_pct", "pmt_voltage": "pmtv"}
EV_REQUIRED = ["date", "instrument", "event"]

INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#8b5cf6", "#d1457f", "#8a6a3b"]
WARN, CRIT, GOOD = "#fab219", "#d03b3b", "#0ca30c"


class InputError(Exception):
    pass


# ----------------------------------------------------------------------------
# Input
# ----------------------------------------------------------------------------
def _bad_rows(mask, label):
    rows = (np.flatnonzero(mask.to_numpy()) + 2)[:5]          # +2: header line, 1-based
    return f"{label} on row(s) {', '.join(map(str, rows))}{' ...' if mask.sum() > 5 else ''}"


def load_qc(path):
    df = pd.read_csv(path)
    df.columns = [c.strip().lower() for c in df.columns]
    df = df.rename(columns={k: v for k, v in QC_ALIASES.items() if k in df.columns and v not in df.columns})
    missing = [c for c in QC_REQUIRED if c not in df.columns]
    if missing:
        raise InputError(f"{path}: missing column(s): {', '.join(missing)}. "
                         "See templates/qc_template.csv for the expected layout.")
    if "run" not in df.columns:
        df["run"] = 1
    if "bead_lot" not in df.columns:
        df["bead_lot"] = ""
    df["date"] = pd.to_datetime(df["date"], errors="coerce")
    if df["date"].isna().any():
        raise InputError(f"{path}: unreadable date{_bad_rows(df['date'].isna(), '')}. Use YYYY-MM-DD.")
    numeric = ["pmtv", "rcv_pct"] + (["pmtv_baseline"] if "pmtv_baseline" in df.columns else [])
    for c in numeric:
        df[c] = pd.to_numeric(df[c], errors="coerce")
        if df[c].isna().any():
            raise InputError(f"{path}: non-numeric or empty '{c}'{_bad_rows(df[c].isna(), '')}.")
    df["run"] = pd.to_numeric(df["run"], errors="coerce").fillna(1).astype(int)
    for c in ("instrument", "laser", "detector", "qc_result", "bead_lot"):
        df[c] = df[c].fillna("").astype(str).str.strip()
    dupes = df.duplicated(["instrument", "date", "run", "detector"])
    if dupes.any():
        raise InputError(f"{path}: duplicate instrument/date/run/detector{_bad_rows(dupes, '')}.")
    return df


def load_events(path, instruments):
    if path is None:
        return pd.DataFrame(columns=["date", "instrument", "event", "detail"]), [
            "No event log supplied: baselines are never reset, so any service visit or bead-lot "
            "change in this period may appear as drift."]
    ev = pd.read_csv(path)
    ev.columns = [c.strip().lower() for c in ev.columns]
    missing = [c for c in EV_REQUIRED if c not in ev.columns]
    if missing:
        raise InputError(f"{path}: missing column(s): {', '.join(missing)}. "
                         "See templates/events_template.csv.")
    if "detail" not in ev.columns:
        ev["detail"] = ""
    ev["date"] = pd.to_datetime(ev["date"], errors="coerce")
    if ev["date"].isna().any():
        raise InputError(f"{path}: unreadable date{_bad_rows(ev['date'].isna(), '')}. Use YYYY-MM-DD.")
    ev["instrument"] = ev["instrument"].astype(str).str.strip()
    ev["event"] = ev["event"].astype(str).str.strip().map(lambda e: EVENT_ALIASES.get(e.lower(), e))
    warnings = []
    unknown = sorted(set(ev.instrument) - set(instruments))
    if unknown:
        warnings.append(f"Event log names instrument(s) not in the QC file: {', '.join(unknown)}.")
    return ev, warnings


def qc_category(result):
    r = str(result).lower()
    if "fail" in r:
        return "fail"
    if "warn" in r:
        return "warn"
    return "pass"


# ----------------------------------------------------------------------------
# Analysis
# ----------------------------------------------------------------------------
def accepted_runs(data):
    """Keep the last attempt each day (the run the instrument was released on)."""
    last = data.groupby(["instrument", "date"]).run.transform("max")
    return data[data.run == last].copy()


def segments(dates, rebase_dates):
    seg = np.zeros(len(dates), dtype=int)
    for d in sorted(rebase_dates):
        seg[dates >= d] += 1
    return seg


def rules_for_series(z):
    """Return (index, rule, direction) for every violation in one z-scored series."""
    hits = []
    cu_hi = cu_lo = 0.0
    for i in range(len(z)):
        if abs(z[i]) > 3:
            hits.append((i, "1-3s", np.sign(z[i])))
        if i >= 1 and z[i] > 2 and z[i - 1] > 2:
            hits.append((i, "2-2s", 1))
        if i >= 1 and z[i] < -2 and z[i - 1] < -2:
            hits.append((i, "2-2s", -1))
        if i >= 3 and (z[i - 3:i + 1] > 1).all():
            hits.append((i, "4-1s", 1))
        if i >= 3 and (z[i - 3:i + 1] < -1).all():
            hits.append((i, "4-1s", -1))
        if i >= 9 and ((z[i - 9:i + 1] > 0).all() or (z[i - 9:i + 1] < 0).all()):
            hits.append((i, "10x", np.sign(z[i])))
        cu_hi = max(0.0, cu_hi + z[i] - CUSUM_K)
        cu_lo = max(0.0, cu_lo - z[i] - CUSUM_K)
        if cu_hi > CUSUM_H:
            hits.append((i, "CUSUM", 1))
            cu_hi = 0.0
        if cu_lo > CUSUM_H:
            hits.append((i, "CUSUM", -1))
            cu_lo = 0.0
    return hits


def run_monitor(data, events):
    """Baseline, score and apply rules to every detector. Returns (flags, scored, warnings)."""
    acc = accepted_runs(data)
    warnings = []
    acc["segment"] = 0
    for inst in acc.instrument.unique():
        rebase = events[(events.instrument == inst) & events.event.isin(REBASELINE_EVENTS)].date
        mask = acc.instrument == inst
        acc.loc[mask, "segment"] = segments(acc.loc[mask, "date"].values, rebase.values)
    # Pooled within-instrument SD from each detector's baseline window: far more stable
    # than a 20-point SD per detector, which understates noise by chance and floods alarms.
    pooled_sd = {}
    for (inst, seg), g in acc.groupby(["instrument", "segment"]):
        n_runs = g.date.nunique()
        if n_runs < BASELINE_N:
            warnings.append(f"{inst}: only {n_runs} accepted runs from {g.date.min():%Y-%m-%d} "
                            f"before the next baseline reset; the baseline uses fewer than {BASELINE_N} "
                            "runs and is less reliable.")
        for metric in ("pmtv", "rcv_pct"):
            resid = g.sort_values("date").groupby("detector")[metric].apply(
                lambda x: x.iloc[:BASELINE_N] - x.iloc[:BASELINE_N].mean())
            pooled_sd[(inst, seg, metric)] = float(np.sqrt((resid ** 2).sum() /
                                                   max(len(resid) - g.detector.nunique(), 1)))
    flags, scored = [], []
    for (inst, det), g in acc.groupby(["instrument", "detector"]):
        g = g.sort_values("date").reset_index(drop=True)
        for seg, s in g.groupby("segment"):
            s = s.copy()
            for metric in ("pmtv", "rcv_pct"):
                mu = s[metric].iloc[:BASELINE_N].mean()
                sd = max(pooled_sd[(inst, seg, metric)], SD_FLOOR[metric])
                s[f"{metric}_mean"], s[f"{metric}_sd"] = mu, sd
                z = ((s[metric] - mu) / sd).to_numpy()
                s[f"{metric}_z"] = z
                for i, rule, direction in rules_for_series(z):
                    if i < BASELINE_N:
                        continue                      # never flag the baseline window itself
                    r = s.iloc[i]
                    flags.append(dict(date=r.date, instrument=inst, laser=r.laser, detector=det,
                                      metric=metric, rule=rule, direction=int(direction),
                                      value=r[metric], z=round(z[i], 2), segment=seg))
            scored.append(s)
    cols = ["date", "instrument", "laser", "detector", "metric", "rule", "direction", "value", "z", "segment"]
    return pd.DataFrame(flags, columns=cols), pd.concat(scored, ignore_index=True), warnings


def laser_episodes(flags, scored):
    """A laser-level episode = at least half the detectors on one laser (and at least
    two) firing a PMTV trend rule in the same direction within a window of runs.
    Single detectors firing alone stay as notices."""
    eps = []
    trend = flags[flags.rule.isin(TREND_RULES) & (flags.metric == "pmtv")]
    for (inst, laser, direction, seg), g in trend.groupby(["instrument", "laser", "direction", "segment"]):
        dets = scored[(scored.instrument == inst) & (scored.laser == laser)].detector.unique()
        need = max(2, int(np.ceil(EPISODE_MIN_FRACTION * len(dets))))
        run_dates = np.sort(scored[scored.instrument == inst].date.unique())
        for start in np.sort(g.date.unique()):
            pos = np.searchsorted(run_dates, start)
            end = run_dates[min(pos + EPISODE_WINDOW_RUNS - 1, len(run_dates) - 1)]
            hit = g[(g.date >= start) & (g.date <= end)]
            if hit.detector.nunique() >= need:
                first_by_det = hit.groupby("detector").date.min().sort_values()
                eps.append(dict(instrument=inst, laser=laser, direction=int(direction), segment=seg,
                                first_flag=pd.Timestamp(start).normalize(),
                                confirmed=pd.Timestamp(first_by_det.iloc[need - 1]).normalize(),
                                detectors=", ".join(sorted(hit.detector.unique())),
                                n_detectors=hit.detector.nunique(), n_on_laser=len(dets), need=need))
                break
    cols = ["instrument", "laser", "direction", "segment", "first_flag", "confirmed",
            "detectors", "n_detectors", "n_on_laser", "need"]
    return pd.DataFrame(eps, columns=cols).sort_values("confirmed").reset_index(drop=True)


def multi_laser_excursions(flags, episodes, milestones):
    """Single-run 1-3s excursions on two or more lasers the same day: suggests fluidics or beads.
    Hits on a laser that is already inside a drift episode are left out."""
    one = flags[flags.rule == "1-3s"]
    for ep, ms in zip(episodes.itertuples(), milestones):
        inside = ((one.instrument == ep.instrument) & (one.laser == ep.laser)
                  & (one.date >= ep.first_flag) & (one.date <= ms["seg_end"]))
        one = one[~inside]
    out = [dict(instrument=inst, date=date, lasers=g.laser.nunique(), detectors=g.detector.nunique(),
                metrics=", ".join(sorted(g.metric.unique())))
           for (inst, date), g in one.groupby(["instrument", "date"]) if g.laser.nunique() >= 2]
    return pd.DataFrame(out, columns=["instrument", "date", "lasers", "detectors", "metrics"])


def rerun_failures(data):
    """Days where a QC run failed or warned and a later run the same day was accepted."""
    runs = data.groupby(["instrument", "date", "run"]).qc_result.first().map(qc_category).reset_index()
    out = []
    for (inst, date), g in runs.groupby(["instrument", "date"]):
        g = g.sort_values("run")
        if len(g) > 1 and (g.qc_result.iloc[:-1] != "pass").any():
            out.append(dict(instrument=inst, date=date, attempts=len(g), accepted=g.qc_result.iloc[-1]))
    return pd.DataFrame(out, columns=["instrument", "date", "attempts", "accepted"])


def qc_milestones(data, ep, scored):
    """First instrument-QC warning/failure on this instrument from the first flag to the
    end of the episode's baseline segment (i.e. before the next service or reset)."""
    seg_dates = scored[(scored.instrument == ep.instrument) & (scored.segment == ep.segment)].date
    runs = data[(data.instrument == ep.instrument) & (data.date >= ep.first_flag)
                & (data.date <= seg_dates.max())]
    runs = runs.groupby(["date", "run"]).qc_result.first().map(qc_category).reset_index()
    warn = runs[runs.qc_result == "warn"]
    fail = runs[runs.qc_result == "fail"]
    first_alert = runs[runs.qc_result != "pass"].date.min()
    on_conf = runs[runs.date == ep.confirmed].qc_result
    return dict(first_warn=warn.date.min(), first_fail=fail.date.min(), first_alert=first_alert,
                n_warn=len(warn), status_on_confirmation=on_conf.iloc[-1] if len(on_conf) else "not run",
                seg_end=seg_dates.max())


# ----------------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------------
def _style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    loc = mdates.AutoDateLocator()
    ax.xaxis.set_major_locator(loc)
    ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))


def figure_trend(scored, ep, ms, warn_v, fail_v, path):
    s = scored[(scored.instrument == ep.instrument) & (scored.laser == ep.laser) & (scored.segment == ep.segment)]
    use_qc_baseline = "pmtv_baseline" in s.columns
    fig, ax = plt.subplots(figsize=(10, 6), facecolor=SURFACE)
    _style(ax)
    ends = []
    for color, (det, g) in zip(SERIES * 3, s.groupby("detector")):
        g = g.sort_values("date")
        d = g.pmtv - (g.pmtv_baseline if use_qc_baseline else g.pmtv_mean)
        ax.plot(g.date, d, color=color, linewidth=2, label=det)
        ends.append([d.iloc[-1], det, g.date.iloc[-1]])
    ends.sort()
    span = max(abs(e[0]) for e in ends) or 1
    for i in range(1, len(ends)):                       # keep end labels apart
        ends[i][0] = max(ends[i][0], ends[i - 1][0] + 0.06 * span)
    for y, det, x in ends:
        ax.annotate(det, (x, y), xytext=(6, 0), textcoords="offset points", color=INK, fontsize=9, va="center")
    if warn_v is not None:
        ax.axhline(warn_v, color=WARN, linewidth=1.2, linestyle="--", label=f"QC warning threshold (+{warn_v:g} V, as set)")
    if fail_v is not None:
        ax.axhline(fail_v, color=CRIT, linewidth=1.2, linestyle="--", label=f"QC failure threshold (+{fail_v:g} V, as set)")
    ax.axvline(ep.confirmed, color=GOOD, linewidth=1.5, label=f"Monitor confirms laser-level drift: {ep.confirmed:%d %b %Y}")
    if pd.notna(ms["first_warn"]):
        ax.axvline(ms["first_warn"], color=WARN, linewidth=1.5, label=f"First QC warning: {ms['first_warn']:%d %b %Y}")
    if pd.notna(ms["first_fail"]):
        ax.axvline(ms["first_fail"], color=CRIT, linewidth=1.5, label=f"First QC failure: {ms['first_fail']:%d %b %Y}")
    if pd.notna(ms["first_alert"]) and ms["first_alert"] > ep.confirmed:
        lead = (ms["first_alert"] - ep.confirmed).days
        y0, y1 = ax.get_ylim()
        ax.set_ylim(y0 - 0.08 * (y1 - y0), y1)
        y = y0 - 0.03 * (y1 - y0)
        ax.annotate("", xy=(ms["first_alert"], y), xytext=(ep.confirmed, y),
                    arrowprops=dict(arrowstyle="<->", color=INK2, linewidth=1))
        ax.text(ep.confirmed - pd.Timedelta(days=2), y, f"{lead} days earlier", ha="right", va="center",
                fontsize=9, color=INK)
    ax.set_xlim(right=ms["seg_end"] + (ms["seg_end"] - s.date.min()) * 0.06)
    base_txt = "instrument QC baseline" if use_qc_baseline else "monitor baseline mean"
    ax.set_ylabel(f"PMT voltage change from {base_txt} (V)", color=INK2, fontsize=9)
    ax.set_title(f"{ep.instrument}, {ep.laser} detectors: PMT voltage trend", loc="left", color=INK, fontsize=11)
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.1), ncol=3, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def figure_levey_jennings(scored, flags, ep, path):
    """Levey-Jennings chart (SD units) for the episode detector that fired first."""
    f_ep = flags[(flags.instrument == ep.instrument) & (flags.laser == ep.laser) & (flags.metric == "pmtv")
                 & (flags.segment == ep.segment) & flags.rule.isin(TREND_RULES)]
    after = f_ep[f_ep.date >= ep.first_flag].sort_values("date")
    detector = after.detector.iloc[0]
    s = scored[(scored.instrument == ep.instrument) & (scored.detector == detector)
               & (scored.segment == ep.segment)].sort_values("date")
    cap = 8
    fig, ax = plt.subplots(figsize=(10, 5.4), facecolor=SURFACE)
    _style(ax)
    ax.grid(False)
    tr = ax.get_yaxis_transform()
    for k in (1, 2, 3):
        for sign in (1, -1):
            ax.axhline(sign * k, color=INK2 if k == 3 else GRID, linewidth=0.9, linestyle="--" if k == 3 else "-")
        ax.text(1.01, k, f"+{k} SD", transform=tr, fontsize=8, color=INK2, va="center", clip_on=False)
        ax.text(1.01, -k, f"−{k} SD", transform=tr, fontsize=8, color=INK2, va="center", clip_on=False)
    ax.axhline(0, color=INK2, linewidth=1)
    ax.plot(s.date, s.pmtv_z.clip(-cap, cap), color=SERIES[0], linewidth=1.2, marker="o", markersize=3,
            label=f"{detector} PMTV")
    zmap = s.set_index("date").pmtv_z.clip(-cap, cap)
    notices = f_ep[(f_ep.detector == detector) & (f_ep.date < ep.first_flag)].date.unique()
    if len(notices):
        ax.plot(notices, zmap.loc[notices], linestyle="none", marker="o", markersize=9, markerfacecolor="none",
                markeredgecolor=INK2, markeredgewidth=1.2, label="Single-detector notice (not escalated)")
    d0 = after[after.detector == detector].date.iloc[0]
    ax.plot([d0], [zmap.loc[d0]], linestyle="none", marker="o", markersize=10, markerfacecolor="none",
            markeredgecolor=CRIT, markeredgewidth=1.6,
            label=f"First trend rule in episode ({after[after.detector == detector].rule.iloc[0]}), {d0:%d %b %Y}")
    ax.axvline(ep.confirmed, color=GOOD, linewidth=1.5,
               label=f"Laser-level drift confirmed ({ep.detectors}), {ep.confirmed:%d %b %Y}")
    zc = s.pmtv_z.clip(-cap, cap)
    ax.set_ylim(min(-4.2, zc.min() - 0.6), max(4.2, zc.max() + 0.6))
    note = (f"\n(values beyond ±{cap} SD drawn at the edge; maximum {s.pmtv_z.abs().max():.0f} SD)"
            if (s.pmtv_z.abs() > cap).any() else "")
    ax.set_ylabel(f"{detector} PMTV, SD from baseline mean", color=INK2, fontsize=9)
    ax.set_title(f"Levey-Jennings chart, {ep.instrument} {detector} PMT voltage{note}", loc="left",
                 color=INK, fontsize=11)
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.1), ncol=2, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def capa_draft(ep, scored, flags, ms, n):
    s = scored[(scored.instrument == ep.instrument) & (scored.laser == ep.laser) & (scored.segment == ep.segment)]
    conf = ep.confirmed
    snap = s[s.date == conf][["detector", "pmtv", "pmtv_mean", "pmtv_z", "rcv_pct", "rcv_pct_z"]]
    run_dates = sorted(scored[scored.instrument == ep.instrument].date.unique())
    lookback = run_dates[max(run_dates.index(ep.first_flag) - 10, 0)]
    rules = flags[(flags.instrument == ep.instrument) & (flags.laser == ep.laser) & (flags.metric == "pmtv")
                  & (flags.segment == ep.segment) & (flags.date >= lookback) & (flags.date <= conf)]
    rule_txt = (rules.groupby(["date", "detector"]).rule.apply(lambda r: ", ".join(sorted(set(r))))
                .reset_index().sort_values("date"))
    rcv_up = snap.rcv_pct_z.mean() > 1
    trend_hits = rules[rules.rule.isin(TREND_RULES) & (rules.date >= ep.first_flag)]
    conf_dets = " and ".join(sorted(trend_hits.detector.unique()))
    direction = "upward" if ep.direction > 0 else "downward"
    status = {"pass": "Passed", "warn": "Passed with warnings", "fail": "Failed"}.get(
        ms["status_on_confirmation"], ms["status_on_confirmation"])
    status_txt = ("The instrument's own QC was still reporting Passed, so no automatic alert had occurred."
                  if ms["status_on_confirmation"] == "pass" else
                  f"The instrument's own QC reported {status} on that date.")
    table = "\n".join(f"| {r.detector} | {r.pmtv:.1f} | {r.pmtv_mean:.1f} | {r.pmtv_z:+.1f} | {r.rcv_pct:.2f} | "
                      f"{r.rcv_pct_z:+.1f} |" for r in snap.itertuples())
    rule_rows = "\n".join(f"| {r.date:%Y-%m-%d} | {r.detector} | {r.rule} |" for r in rule_txt.itertuples())
    if pd.notna(ms["first_alert"]) and ms["first_alert"] > conf:
        parts = []
        if pd.notna(ms["first_warn"]):
            parts.append(f'first reported a warning on {ms["first_warn"]:%Y-%m-%d}')
        if pd.notna(ms["first_fail"]):
            parts.append(f'failed on {ms["first_fail"]:%Y-%m-%d}')
        n_warn = ms["n_warn"]
        after_warn = f" after {n_warn} warning runs" if n_warn and pd.notna(ms["first_fail"]) else ""
        lead = (ms["first_alert"] - conf).days
        retro = (f"The instrument's QC {' and '.join(parts)}{after_warn}. The trend monitor confirmed "
                 f"the drift {lead} days before the instrument's first QC alert.")
    elif pd.notna(ms["first_alert"]):
        retro = ("The instrument's own QC alerted on or before the confirmation date; the monitor gave no "
                 "advance warning in this episode.")
    else:
        retro = ("No QC warning or failure was recorded on this instrument before the next baseline reset "
                 "or the end of the data. The episode may be an early, unconfirmed drift: review it.")
    return f"""# CAPA DRAFT {n:03d}: {ep.instrument}, {ep.laser} laser-level drift

**Status:** DRAFT, machine-generated from QC trend rules. Requires review, root-cause confirmation and sign-off by the core manager. No action below is authorised until approved.

| Field | Entry |
|---|---|
| Instrument | {ep.instrument} |
| Affected subsystem | {ep.laser} laser path ({ep.n_detectors} of {ep.n_on_laser} detectors) |
| Trend first flagged | {ep.first_flag:%Y-%m-%d} |
| Drift confirmed (laser level) | {conf:%Y-%m-%d} |
| Instrument QC status on confirmation date | {status} |
| Data source | Daily performance QC, accepted run per day |

## 1. Description of nonconformance

PMT voltages on the {ep.laser} detectors moved {direction} together against the current baseline. By {conf:%Y-%m-%d}, {conf_dets} had triggered PMTV trend rules in the same direction, meeting the laser-level threshold ({ep.need} of {ep.n_on_laser} detectors). Detectors on other lasers did not move in concert. {status_txt}

## 2. Evidence on confirmation date

| Detector | PMTV (V) | Baseline mean (V) | z | rCV (%) | rCV z |
|---|---|---|---|---|---|
{table}

PMTV rule hits on this laser, ten runs before first flag to confirmation:

| Date | Detector | Rule |
|---|---|---|
{rule_rows}

## 3. Preliminary assessment

A concerted PMTV shift confined to one laser{", with rCV beginning to widen," if rcv_up else " (rCV not yet elevated)"} is consistent with changing laser output or laser-path misalignment. Fluidics or bead problems would be expected to affect all lasers. Confirm before acting: review laser power and current readings in the service log, inspect laser delay and area scaling values, and rule out an unlogged bead-lot or target-value change.

## 4. Containment (proposed)

- Notify users running panels that depend on {ep.laser} fluorochromes; advise application-specific settings checks before acquisition.
- Run performance QC on this instrument every working day, including unbooked days, until the episode is closed.
- Record in the instrument logbook and attach this draft to the deviation record.

## 5. Corrective action (proposed)

- Open a vendor service request with the trend export attached; request laser power verification.
- If confirmed, schedule laser replacement or realignment, then re-establish the QC baseline and update application settings.

## 6. Preventive action (proposed)

- Retain laser-level trend review in the weekly QC review; escalate on confirmed laser-level drift rather than waiting for instrument QC warnings.
- Review whether other instruments share the same laser model and service age.

## 7. Effectiveness check

- {BASELINE_N} consecutive accepted QC runs after the fix with no trend rule on {ep.laser} detectors.
- Repeat a bead-based application-settings check for affected panels.

## 8. Comparison with the instrument's own QC

{retro}

| Prepared by | Reviewed by | Approved by | Date closed |
|---|---|---|---|
| QC trend monitor (draft) | | | |
"""


def write_summary(path, qc_path, ev_path, data, scored, flags, episodes, milestones, excursions, reruns,
                  warnings):
    acc_runs = scored.groupby("instrument").date.nunique()
    lines = ["# QC monitor run summary", "",
             f"- QC file: `{qc_path}`",
             f"- Event log: `{ev_path}`" if ev_path else "- Event log: none supplied", "",
             "## Data analysed", "",
             "| Instrument | First run | Last run | Accepted runs | Detectors | Baseline periods |",
             "|---|---|---|---|---|---|"]
    for inst, g in scored.groupby("instrument"):
        lines.append(f"| {inst} | {g.date.min():%Y-%m-%d} | {g.date.max():%Y-%m-%d} | {acc_runs[inst]} | "
                     f"{g.detector.nunique()} | {g.segment.nunique()} |")
    lines += ["", "## Laser-level episodes", ""]
    if episodes.empty:
        lines.append("None. No laser showed concerted drift across its detectors.")
    for n, (ep, ms) in enumerate(zip(episodes.itertuples(), milestones), 1):
        if pd.notna(ms["first_alert"]) and ms["first_alert"] > ep.confirmed:
            cmp_txt = f"first instrument QC alert {ms['first_alert']:%Y-%m-%d}, {(ms['first_alert'] - ep.confirmed).days} days later"
        elif pd.notna(ms["first_alert"]):
            cmp_txt = "instrument QC alerted first"
        else:
            cmp_txt = "no instrument QC alert in the data"
        lines.append(f"{n}. **{ep.instrument}, {ep.laser}**: first flag {ep.first_flag:%Y-%m-%d}, confirmed "
                     f"{ep.confirmed:%Y-%m-%d} ({ep.detectors}); {cmp_txt}. See `CAPA_draft_{n:03d}.md`.")
    lines += ["", "## Single-run excursions on two or more lasers (not escalated)", ""]
    if excursions.empty:
        lines.append("None.")
    else:
        lines.append("A one-day jump across several lasers usually points to fluidics or beads, not a laser. "
                     "Check these against the logbook:")
        lines.append("")
        for r in excursions.itertuples():
            lines.append(f"- {r.instrument}, {r.date:%Y-%m-%d}: {r.detectors} detectors on {r.lasers} lasers ({r.metrics})")
    lines += ["", "## QC failures resolved by a same-day rerun", ""]
    if reruns.empty:
        lines.append("None.")
    else:
        lines.append("Only the accepted run each day is trended. These deviations should be in the logbook:")
        lines.append("")
        for r in reruns.itertuples():
            label = {"pass": "passed", "warn": "passed with warnings", "fail": "failed"}[r.accepted]
            lines.append(f"- {r.instrument}, {r.date:%Y-%m-%d}: {r.attempts} attempts; the accepted run {label}")
    trend = flags[flags.rule.isin(TREND_RULES)]
    lines += ["", "## Rule hits", "",
              f"{len(flags)} rule hits in total, {len(trend)} of them trend rules (4-1s, 10x, CUSUM). "
              "Hits on a single detector are notices only; see `rule_hits.csv`."]
    if warnings:
        lines += ["", "## Data warnings", ""] + [f"- {w}" for w in warnings]
    Path(path).write_text("\n".join(lines) + "\n")


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def analyse(qc_path, ev_path=None, out_dir="out", warn_v=None, fail_v=None, quiet=False):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    data = load_qc(qc_path)
    events, warnings = load_events(ev_path, data.instrument.unique())
    flags, scored, w2 = run_monitor(data, events)
    warnings += w2
    episodes = laser_episodes(flags, scored)
    milestones = [qc_milestones(data, ep, scored) for ep in episodes.itertuples()]
    excursions = multi_laser_excursions(flags, episodes, milestones)
    reruns = rerun_failures(data)

    flags.to_csv(out / "rule_hits.csv", index=False)
    episodes.to_csv(out / "episodes.csv", index=False)
    for n, (ep, ms) in enumerate(zip(episodes.itertuples(), milestones), 1):
        (out / f"CAPA_draft_{n:03d}.md").write_text(capa_draft(ep, scored, flags, ms, n))
        figure_trend(scored, ep, ms, warn_v, fail_v, out / f"episode_{n:03d}_trend.png")
        figure_levey_jennings(scored, flags, ep, out / f"episode_{n:03d}_levey_jennings.png")
    write_summary(out / "summary.md", qc_path, ev_path, data, scored, flags, episodes, milestones,
                  excursions, reruns, warnings)
    if not quiet:
        print(Path(out / "summary.md").read_text())
    return episodes, milestones


def main(argv=None):
    p = argparse.ArgumentParser(description="Predictive QC monitoring for flow cytometers.")
    p.add_argument("--qc", required=True, help="CSV of daily QC results (see templates/qc_template.csv)")
    p.add_argument("--events", help="CSV event log of service visits, bead-lot changes, etc. (recommended)")
    p.add_argument("--out", default="out", help="output folder (default: out)")
    p.add_argument("--warn-v", type=float, help="optional: QC warning threshold in V, drawn on the trend chart")
    p.add_argument("--fail-v", type=float, help="optional: QC failure threshold in V, drawn on the trend chart")
    a = p.parse_args(argv)
    try:
        analyse(a.qc, a.events, a.out, a.warn_v, a.fail_v)
    except (InputError, FileNotFoundError) as e:
        sys.exit(f"Input problem: {e}")


if __name__ == "__main__":
    main()
