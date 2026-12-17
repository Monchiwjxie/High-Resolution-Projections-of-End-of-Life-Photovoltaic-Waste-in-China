"""Detect multiscale LQ hotspot regions from the released five-year waste grids."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import fft, ndimage
import tifffile

from lqr_core import _build_tree, _capacity_field, labels_at

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from grid_query import open_dataset

SCENARIOS = {
    "policy_bau": "Policy-informed ESP", "policy_rdm": "Policy-informed RME",
    "netzero_bau": "Net-zero ESP", "netzero_rdm": "Net-zero RME",
}
SLUGS = {
    "policy_bau": "policy-informed-esp", "policy_rdm": "policy-informed-rme",
    "netzero_bau": "net-zero-esp", "netzero_rdm": "net-zero-rme",
}
THRESHOLD = 10
FACTOR = 100
MIN_CELLS = 4
SCALES = [2, 4, 8, 16, 32, 64]



def kernel_spectrum(sigma, length, transform):
    radius = int(4 * sigma + 0.5)
    weights = np.exp(-0.5 * (np.arange(-radius, radius + 1) / sigma) ** 2)
    weights /= weights.sum()
    centered = np.zeros(length)
    centered[:radius + 1] = weights[radius:]
    centered[-radius:] = weights[:radius]
    return transform(centered).real


class WindowDetector:
    def __init__(self, land, geography, workers):
        self.land = land
        self.geography = geography
        self.workers = workers
        self.cell_area = geography['cell_area_km2']
        self.area = int(land.sum()) * self.cell_area
        assert np.isclose(self.area, geography['land_area_km2'], atol=1e-6, rtol=0)

        # Zero-padded FFT convolution with the same sampled, radius-4-sigma
        # Gaussian as the original separable filter. Reuse the mask convolutions.
        pixel_sizes = np.asarray(geography['pixel_sizes_km'])
        radii = (4 * max(SCALES) / pixel_sizes + 0.5).astype(int)
        self.fft_shape = tuple(fft.next_fast_len(n + 2 * r, real=True)
                               for n, r in zip(land.shape, radii))
        self.kernels = [(kernel_spectrum(s / pixel_sizes[0], self.fft_shape[0], fft.fft),
                         kernel_spectrum(s / pixel_sizes[1], self.fft_shape[1], fft.rfft))
                        for s in SCALES]
        land_fft = self.transform(land.astype(np.float64))
        self.inverse_land_area = [1 / (self.on_land(land_fft, kernel) * self.cell_area)
                                  for kernel in self.kernels]

    def transform(self, values):
        return fft.rfft2(values, s=self.fft_shape, workers=self.workers)

    def on_land(self, transformed, kernel):
        rows, columns = kernel
        filtered = transformed * rows[:, None]
        filtered *= columns[None, :]
        result = fft.irfft2(filtered, s=self.fft_shape, workers=self.workers, overwrite_x=True)
        height, width = self.land.shape
        return result[:height, :width][self.land]

    def detect(self, positions, waste):
        mass = np.zeros(self.land.shape, dtype=np.float64)
        mass.ravel()[positions] = waste
        mean = float(waste.sum() / self.area)
        if mean == 0:
            return np.zeros(self.land.shape, dtype=np.int32), 0

        mass_fft = self.transform(mass)
        support = np.zeros(int(self.land.sum()))
        previous = None
        for kernel, inverse_area in zip(self.kernels, self.inverse_land_area):
            current = self.on_land(mass_fft, kernel)
            current *= inverse_area / mean
            if previous is not None:
                np.maximum(support, np.minimum(previous, current), out=support)
            previous = current
        del mass_fft

        # No admissible node can span two separate components of support >= 10.
        # Process each component with the original tree and the national mean.
        levels = np.zeros(self.land.shape, dtype=np.int32)
        levels[self.land] = np.floor(support * FACTOR + 1e-10).astype(np.int32)
        candidates, _ = labels_at(levels, THRESHOLD)
        capacity = np.zeros_like(levels)
        for label, bounds in enumerate(ndimage.find_objects(candidates), 1):
            mask = candidates[bounds] == label
            values = np.where(mask, levels[bounds], 0)
            order = np.argsort(values.ravel(), kind='stable')
            parent = _build_tree(values.ravel(), order, *values.shape)
            local, _, _ = _capacity_field(values.ravel(), order, parent,
                                          np.where(mask, mass[bounds], 0).ravel(),
                                          mask.ravel(), self.cell_area, mean, FACTOR, MIN_CELLS)
            capacity[bounds][mask] = local.reshape(values.shape)[mask]
        return labels_at(capacity, THRESHOLD)


def tabulate(labels, count, positions, waste, province_codes, area, cell_area, scenario, start, end):
    source_labels = labels.ravel()[positions]
    counts = np.bincount(labels.ravel(), minlength=count + 1)[1:]
    totals = np.bincount(source_labels, weights=waste, minlength=count + 1)[1:]
    included = (source_labels > 0) & (waste > 0)
    contributions = pd.DataFrame({'label': source_labels[included], 'province_code': province_codes[included],
                                  'waste_t': waste[included]})
    contributions = contributions.groupby(['label', 'province_code'], as_index=False).waste_t.sum()
    province_n = contributions.groupby('label').province_code.size().reindex(range(1, count + 1), fill_value=0)
    national = float(waste.sum())
    mean = national / area
    hotspot_area = counts * cell_area
    raw_lq = totals / (hotspot_area * mean)
    np.testing.assert_allclose(totals.sum(), waste[included].sum(), atol=1e-6, rtol=1e-12)
    assert np.all(counts >= MIN_CELLS) and np.all(raw_lq >= THRESHOLD - 1e-8)
    period = dict(scenario=scenario, period_start=start, period_end=end)
    table = pd.DataFrame(dict(**period, label=np.arange(1, count + 1), n_grid=counts,
                              area_km2=hotspot_area, waste_t=totals,
                              density_t_per_km2=totals / hotspot_area, raw_lq=raw_lq,
                              positive_mass_province_n=province_n.to_numpy()))
    for key, value in period.items():
        contributions[key] = value
    summary = dict(**period, scenario_label=SCENARIOS[scenario], window_years=end - start + 1,
                   threshold_lq=THRESHOLD, national_waste_t=national, analysis_area_km2=area,
                   national_mean_t_per_km2=mean, hotspot_n=count, hotspot_area_km2=hotspot_area.sum(),
                   hotspot_area_share=hotspot_area.sum() / area, hotspot_waste_t=totals.sum(),
                   hotspot_waste_share=totals.sum() / national if national else 0,
                   hotspot_mean_t_per_km2=totals.sum() / hotspot_area.sum() if count else 0,
                   minimum_region_lq=raw_lq.min() if count else None,
                   positive_mass_cross_province_n=int(np.count_nonzero(province_n >= 2)))
    return table, contributions, summary

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenario", required=True, choices=SCENARIOS)
    parser.add_argument("--period-end", required=True, type=int, choices=range(2015, 2101, 5))
    parser.add_argument("--workers", default=2, type=int)
    parser.add_argument("--output-dir", type=Path, help="Optional new output directory")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.output_dir is not None and args.output_dir.exists():
        parser.error("--output-dir must be a new directory")

    start, end = args.period_end - 4, args.period_end
    column = f"waste_{start}_{end}"
    geo_dir = ROOT / "data/figures/geography"
    geo = json.loads((geo_dir / "geography.json").read_text(encoding="utf-8"))
    grid = open_dataset("grid").to_table(columns=["uid", "analysis_flat_index", "province_code"]).to_pandas()
    waste = open_dataset("waste/five_year", SLUGS[args.scenario]).to_table(columns=["uid", column]).to_pandas()
    active = waste.loc[waste[column] > 0].merge(grid, on="uid", how="left", validate="one_to_one")
    if active[["analysis_flat_index", "province_code"]].isna().any().any():
        raise ValueError("A waste grid has no analysis-raster location")
    active = active.sort_values("analysis_flat_index")
    positions = active["analysis_flat_index"].to_numpy()
    masses = active[column].to_numpy()
    provinces = active["province_code"].to_numpy()

    with tifffile.TiffFile(geo_dir / "national_analysis_mask.tif") as source:
        land = source.asarray().astype(bool)
        tags = source.pages[0].tags
        geotags = [(key, tags[key].dtype, tags[key].count, tags[key].value, False)
                   for key in (33550, 33922, 34735, 34736, 34737, 42113)]
    if not land.ravel()[positions].all():
        raise ValueError("A positive-waste grid falls outside the published analysis mask")
    detector = WindowDetector(land, geo, args.workers)
    labels, count = detector.detect(positions, masses)
    reference = ROOT / "data/figures/lq/rasters" / f"{args.scenario}_lq10_{start}_{end}.tif"
    np.testing.assert_array_equal(labels, tifffile.imread(reference))

    if args.output_dir is not None:
        regions, contributions, summary = tabulate(
            labels, count, positions, masses, provinces, detector.area, detector.cell_area,
            args.scenario, start, end
        )
        args.output_dir.mkdir(parents=True)
        tifffile.imwrite(args.output_dir / reference.name, labels.astype(np.uint16), tile=(256, 256),
                         compression="deflate", extratags=geotags, metadata=None)
        regions.to_csv(args.output_dir / "regions.csv", index=False)
        contributions.to_csv(args.output_dir / "region_province_waste.csv", index=False)
        pd.DataFrame([summary]).to_csv(args.output_dir / "window_summary.csv", index=False)
    print(f"{args.scenario}, {start}-{end}: {count:,} regions, exact label match")


if __name__ == "__main__":
    main()
