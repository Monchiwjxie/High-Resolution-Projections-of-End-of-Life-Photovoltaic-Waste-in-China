"""Reproduce the top 1% of operating PV grids for each waste window."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from grid_query import SCENARIOS, open_dataset


WINDOWS = [(2010, 2010), *((end - 4, end) for end in range(2015, 2101, 5))]
SOURCE_KEYS = dict(zip(SCENARIOS, ("policy_bau", "policy_rdm", "netzero_bau", "netzero_rdm"), strict=True))


def rank(scenario, periods, priorities, reference):
    capacity_columns = [f"operating_capacity_{end}_MW" for _, end in periods if end >= 2025]
    fields = [f"waste_{start}_{end}" if start != end else "waste_2010" for start, end in periods]
    capacity = open_dataset("capacity", scenario).to_table(columns=["uid", *capacity_columns]).to_pandas().set_index("uid")
    waste = open_dataset("waste/five_year", scenario).to_table(columns=["uid", *fields]).to_pandas().set_index("uid")
    baseline = pd.read_csv(ROOT / "data/inputs/baseline_cohorts" / f"{scenario}.csv.gz", index_col="uid")
    uid = waste.index.to_numpy()
    priority = priorities.loc[uid].to_numpy()
    key = SOURCE_KEYS[scenario]

    for (start, end), field in zip(periods, fields, strict=True):
        if end >= 2025:
            operating = capacity.loc[uid, f"operating_capacity_{end}_MW"].to_numpy() > 0
        else:
            vintages = [f"installed_{year}_MW" for year in range(2010, end + 1)]
            operating = baseline[vintages].sum(axis=1).reindex(uid, fill_value=0).to_numpy() > 0
        mass = waste[field].to_numpy()
        eligible = np.flatnonzero(operating)
        count = (len(eligible) + 99) // 100
        order = np.lexsort((priority[eligible], -mass[eligible]))[:count]
        selected = eligible[order]

        expected = reference.loc[(key, end)].sort_values("national_rank")
        np.testing.assert_array_equal(uid[selected], expected["uid"].to_numpy())
        np.testing.assert_allclose(mass[selected], expected["waste_t"], atol=1e-7, rtol=1e-12)
        yield pd.DataFrame({"scenario": key, "period_start": start, "period_end": end,
                            "uid": uid[selected], "national_rank": np.arange(1, count + 1),
                            "waste_t": mass[selected]})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenario", choices=SCENARIOS)
    parser.add_argument("--period-end", type=int, choices=[end for _, end in WINDOWS])
    parser.add_argument("--output", type=Path, help="Optional new CSV for recomputed ranks")
    args = parser.parse_args()
    if args.output is not None and args.output.exists():
        parser.error("--output must be a new path")
    top1_dir = ROOT / "data/figures/top1"
    priority = pd.read_csv(top1_dir / "fig4_tie_priority.csv.gz", index_col="uid")["tie_priority"]
    reference = pd.read_csv(top1_dir / "fig4_top1_grid_membership.csv.gz").set_index(["scenario", "period_end"]).sort_index()
    periods = [pair for pair in WINDOWS if args.period_end is None or pair[1] == args.period_end]
    scenarios = SCENARIOS if args.scenario is None else (args.scenario,)
    ranked = [frame for scenario in scenarios for frame in rank(scenario, periods, priority, reference)]
    if args.output is not None:
        pd.concat(ranked, ignore_index=True).to_csv(args.output, index=False, mode="x")
    print(f"Verified exact membership and rank for {len(ranked)} scenario-windows "
          f"({sum(len(frame) for frame in ranked):,} selected grid-window records).")


if __name__ == "__main__":
    main()
