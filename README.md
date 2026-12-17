# China photovoltaic deployment and end-of-life waste projections through 2100

This repository accompanies *High-Resolution Projections of the Spatiotemporal Dynamics of End-of-Life Photovoltaic Waste in China through 2100*. It contains the study's modeled 1 km results for mainland China, the main analysis code, and the source data and scripts for the quantitative figures.

| Capacity pathway | Spatial pathway | Grids with PV by 2100 | 2100 operating capacity (TW) | 2010–2100 cumulative waste (Mt) |
| --- | --- | ---: | ---: | ---: |
| Policy-informed | Existing-site priority (ESP) | 196,420 | 3.8886 | 358.8584 |
| Policy-informed | Rank-mixed expansion (RME) | 217,959 | 3.8886 | 358.8584 |
| Net-zero | ESP | 479,921 | 9.2204 | 597.6187 |
| Net-zero | RME | 487,304 | 9.2204 | 597.6187 |

The public release uses the AR6-calibrated capacity inputs, allocation run `allocation_run_v3_20261127`, and waste run `waste_run_v2_20261127`. Start with the [data dictionary](data/README.md) for units, grid joins, and the period definitions.

## Read or verify the results

Use Python 3.12 with the versions in [requirements.txt](requirements.txt). Run the commands from the repository root.

```sh
python -m pip install -r requirements.txt
python tools/verify_release.py
python tools/grid_query.py capacity --scenario net-zero-esp --columns uid operating_capacity_2100_MW --output capacity_2100.csv
python tools/grid_query.py waste/annual --scenario net-zero-esp --columns uid annual_waste_2087 --output waste_2087.csv
python tools/replay_waste.py net-zero-esp --sample-size 4096
```

Each scenario contains one row per grid cell that has PV by 2100. Join to `data/grid/` by `uid` for locations and province codes. Capacity is reported at 16 five-year nodes from 2025 through 2100, and annual waste covers 2010 through 2100. The release also includes cumulative and five-year waste, and national and provincial series.

## Reproduce the analysis

- [Model code and input requirements](code/model/README.md) covers historical cohorts, positive–unlabeled bagging with a 2023 training cutoff, cross-validation, provincial priority scores, capacity allocation, same-grid replacement, and waste calculations. The waste replay command runs with this repository's data. Full retraining and reallocation require the historical inventories, feature grids and other inputs specified there.
- [Spatial analysis commands](code/analysis/README.md) reproduce top-1% membership and LQ hotspot footprints from the published grid tables.
- [Figure commands](code/figures/README.md) use the released grids, summary files, and published figure inputs. Public maps use outlines derived from the 1 km model mask. The plotting code also accepts the original vector basemap through `PV_BOUNDARY_FILE`.
- [Provenance](data/provenance/) records the frozen source runs and file hashes. [The grid manifest](data/grid_manifest.csv) lists release checksums, row counts, UID ranges, and source hashes for the Parquet parts.

The maintainer export command in `tools/export_grid_data.py` requires `pyreadr==0.5.6` and the original study workspace with its validated RDS files. It verifies the source hashes, checks the national series, and compares each written Parquet part with its source values.

## Publish the directory on GitHub

Use this directory as the repository root. Data parts fit GitHub's per-file web upload limit. Use Git or GitHub Desktop to upload the directory in one operation, including its subdirectories and dotfiles. [GitHub file upload limits](https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository)
