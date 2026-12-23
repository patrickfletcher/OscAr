"""Compare two explicit windows per recording in an OscarKit project export.

Run with --help for the command. Only the Python standard library is needed.
The output is one row per recording, ROI, window pair and feature.
"""

import argparse
import csv
import json
import math
import sys
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

type Row = dict[str, str]
type Key = tuple[str, str, str, str]
type Pair = tuple[str, str, str]

INTERVAL = "peak_crossing_to_crossing_mean_s"
STATUS = {
    "raw_mean": "raw_status",
    "spread_p95_p5": "corrected_status",
    INTERVAL: "peak_timing_status",
}


def _key(row: Row) -> Key:
    return row["recording_id"], row["window_id"], row["roi_id"], row["readout_key"]


def _index(rows: Iterable[Row], name: str) -> dict[Key, Row]:
    result = {}
    for row in rows:
        key = _key(row)
        if not all(key) or key in result:
            raise ValueError(f"Missing or duplicate observation ID in {name} {key}")
        result[key] = row
    return result


def _table(folder: Path, name: str) -> dict[Key, Row]:
    with (folder / name).open(encoding="utf-8", newline="") as stream:
        return _index(csv.DictReader(stream), name)


def _load(folder: Path) -> tuple[str, dict[Key, Row]]:
    """Reconcile membership before selecting a readout, level or window."""
    inventory = _table(folder, "inventory.csv")
    features = _table(folder, "features.csv")
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    revision = manifest["project_revision"]
    records = manifest["observations"]
    expected = _index((m["observation"] for m in records), "manifest.json")
    if (
        not revision
        or inventory.keys() != expected.keys()
        or len(inventory) != manifest["row_counts"]["inventory"]
    ):
        raise ValueError("The project inventory and manifest disagree.")

    # A pending parent removes the feature row. An exclusion leaves it in place.
    planned = {k for k, row in inventory.items() if not row["parent_review"]}
    if features.keys() != planned or len(planned) != manifest["row_counts"]["features"]:
        raise ValueError("Unexpected or missing feature rows after parent review.")
    for item in records:
        key = _key(item["observation"])
        info = inventory[key]
        if info["parent_review"] != item.get("parent_review", "") or any(
            info[k] != item[k] for k in ("settings_id", "raw_unit", "unit")
        ):
            raise ValueError(f"Inventory and manifest disagree for {key}")
        if info["parent_review"]:
            continue
        row = features[key]
        # Check shared columns, including labels, units, window bounds and settings.
        if any(row[k] != info[k] for k in row.keys() & info.keys()):
            raise ValueError(f"Inventory and features disagree for {key}")
        if (row["status"] == "excluded") != (info["included"] == "false"):
            raise ValueError(f"Inconsistent inclusion for {key}")
        info.update(row)
        info["minimum_intervals"] = str(
            item["settings"]["support"]["minimum_intervals"]
        )
        info["processing"] = item.get("baseline", {}).get("status", "")
    return revision, inventory


def _reason(row: Row, feature: str) -> str:
    """Explain an empty cell using the outcome of this particular measurement."""
    if row[feature] != "":
        return ""
    if row["status"] == "excluded":
        return "Excluded · " + row["exclusion_reason"]
    if row["diagnostic"]:
        return "Failed · " + row["diagnostic"]
    status = row[STATUS[feature]]
    if status == "upstream_unavailable" and row["processing"] not in (
        "",
        "ok",
        "not_requested",
    ):
        return row["processing"]
    if feature == INTERVAL:
        if row["peak_status"] == "below_minimum_range":
            return "Signal range at or below minimum"
        if status == "too_few_intervals":
            if row["peak_n_cycles"] == "1":
                return "One complete cycle, need two adjacent cycles"
            if int(row["peak_n_cycles"]) > 1:
                return "No usable interval between cycles · see timing_intervals.csv"
        if row["peak_n_cycles"] == "0" and int(row["peak_n_rejected_cycles"]):
            return "Cycles crossed excluded samples"
    if not status or status == "ok":
        raise ValueError(f"Unexplained blank {feature} for {_key(row)}")
    return status


def _compare(first: Row, second: Row, feature: str, revision: str) -> Row:
    """Use exported values at full precision. A measured zero is available."""
    a, b = first[feature], second[feature]
    for row in (first, second):
        if row[feature] and (
            row["status"] in {"error", "excluded"}
            or not math.isfinite(float(row[feature]))
        ):
            raise ValueError(f"Unexpected value for {feature} at {_key(row)}")
    availability = "neither"
    difference = ""
    if a and b:
        availability = "both"
        change = float(b) - float(a)
        if not math.isfinite(change):
            raise ValueError(f"Nonfinite change for {feature} at {_key(first)}")
        difference = repr(change)
    elif a or b:
        availability = "first_only" if a else "second_only"

    timing = feature == INTERVAL
    unit = first["raw_unit"] if feature == "raw_mean" else first["unit"]
    minimum = "peak_timing_enough_adjacent_intervals"
    return {
        "recording_id": first["recording_id"],
        "roi_id": first["roi_id"],
        "readout_key": first["readout_key"],
        "first_window_id": first["window_id"],
        "first_condition": first["condition"],
        "second_window_id": second["window_id"],
        "second_condition": second["condition"],
        "feature": feature,
        "unit": "s" if timing else unit,
        "first_value": a,
        "second_value": b,
        "second_minus_first": difference,
        "availability": availability,
        "first_reason": _reason(first, feature),
        "second_reason": _reason(second, feature),
        "first_crossing": first["peak_timing_crossing"] if timing else "",
        "second_crossing": second["peak_timing_crossing"] if timing else "",
        "minimum_intervals": first["minimum_intervals"] if timing else "",
        "first_meets_minimum": first[minimum] if timing and a else "",
        "second_meets_minimum": second[minimum] if timing and b else "",
        "parent_id": first["parent_id"],
        **{k: v for k, v in first.items() if k.startswith("metadata.")},
        "settings_id": first["settings_id"],
        "project_revision": revision,
    }


def _switch(
    inventory: dict[Key, Row], revision: str, pair: Pair, readout: str, level: str
) -> tuple[list[Row], list[str]]:
    recording, left, right = pair
    if left == right:
        raise ValueError("Choose two different window IDs.")

    def window(name: str) -> dict[str, Row]:
        return {
            roi: row
            for (rec, win, roi, channel), row in inventory.items()
            if (rec, win, channel) == (recording, name, readout)
        }

    first, second = window(left), window(right)
    if not first or first.keys() != second.keys():
        raise ValueError(
            f"Check recording, readout and window IDs for {pair} {readout}"
        )
    lines = [f"{recording} | {readout} | {level} | {right} minus {left}"]
    rows: list[Row] = []
    for roi, a in first.items():
        b = second[roi]
        if a["parent_review"] != b["parent_review"] or a["parent_id"] != b["parent_id"]:
            raise ValueError(f"Conflicting ROI decisions for {recording} {roi}")
        if a["parent_review"]:
            lines.append(f"  Pending | {roi} | {a['parent_review']}")
            continue
        if bool(a["parent_id"]) != (level == "child"):
            continue
        for k in ("settings_id", "minimum_intervals", "raw_unit", "unit"):
            if a[k] != b[k]:
                raise ValueError(f"Different {k} across windows for {recording} {roi}")
        rows.extend(_compare(a, b, feature, revision) for feature in STATUS)
    for feature in STATUS:
        group = [row for row in rows if row["feature"] == feature]
        counts = Counter(r["availability"] for r in group)
        both = ", ".join(r["roi_id"] for r in group if r["availability"] == "both")
        lines.append(
            f"  {feature} | both {counts['both']} ({both or 'none'}) | "
            f"first only {counts['first_only']} | second only {counts['second_only']} "
            f"| neither {counts['neither']}"
        )
    return rows, lines


def _main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export", type=Path, help="Saved project export folder")
    parser.add_argument("output", type=Path, help="New comparison CSV file")
    parser.add_argument("--readout", required=True, help="One readout key")
    parser.add_argument("--level", choices=("top", "child"), default="top")
    parser.add_argument(
        "--pair",
        nargs=3,
        metavar=("RECORDING", "FIRST", "SECOND"),
        action="append",
        required=True,
        help="Exact IDs. Repeat for each switch.",
    )
    args = parser.parse_args()
    try:
        revision, inventory = _load(args.export)
        pairs = [tuple(p) for p in args.pair]
        if len(set(pairs)) != len(pairs):
            raise ValueError("Specify each recording and window pair only once.")
        result = []
        for pair in pairs:
            rows, lines = _switch(inventory, revision, pair, args.readout, args.level)
            sys.stdout.write("\n".join(lines) + "\n")
            result.extend(rows)
        if not result:
            raise ValueError("No ROIs at this level. Check the level and pending ROIs.")
        with args.output.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(result[0]))
            writer.writeheader()
            writer.writerows(result)
    except (OSError, KeyError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    _main()
