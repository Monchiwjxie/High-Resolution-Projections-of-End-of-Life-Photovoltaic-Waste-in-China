"""National LQ region hierarchy; no administrative inputs enter detection.

The component tree is built by a union-find sweep, followed by canonicalization.
Reference: Carlinet & Geraud, IEEE TIP 23 (2014), 3885-3895,
https://doi.org/10.1109/TIP.2014.2336551 .
The multiscale support and raw-mass admissibility are this study's descriptive
segmentation rules, not a calibrated hypothesis test.
"""
import numpy as np
from numba import njit
from scipy import ndimage as ndi


@njit(cache=True)
def _root(zpar, q):
    r = q
    while zpar[r] != r:
        r = zpar[r]
    while q != r:
        following = zpar[q]
        zpar[q] = r
        q = following
    return r


@njit(cache=True)
def _build_tree(values, order, nr, nc):
    n = len(values)
    parent = np.full(n, -1, np.int64)
    zpar = np.full(n, -1, np.int64)
    for j in range(n - 1, -1, -1):
        p = order[j]
        parent[p] = p
        zpar[p] = p
        row, col = p // nc, p % nc
        for dr in range(-1, 2):
            for dc in range(-1, 2):
                if dr == 0 and dc == 0:
                    continue
                rr, cc = row + dr, col + dc
                if 0 <= rr < nr and 0 <= cc < nc:
                    q = rr * nc + cc
                    if zpar[q] >= 0:
                        r = _root(zpar, q)
                        if r != p:
                            parent[r] = p
                            zpar[r] = p
    for j in range(n):
        p = order[j]
        q = parent[p]
        if values[parent[q]] == values[q]:
            parent[p] = parent[q]
    return parent


@njit(cache=True)
def _capacity_field(values, order, parent, mass, land, cell_area, national_mean,
                    factor, minimum_cells):
    n = len(values)
    counts = land.astype(np.int64)
    totals = mass.copy()
    for j in range(n - 1, -1, -1):
        p = order[j]
        q = parent[p]
        if q != p:
            counts[q] += counts[p]
            totals[q] += totals[p]
    capacity = np.zeros(n, np.int32)
    canonical_n = 0
    raw_limited_n = 0
    for j in range(n):
        p = order[j]
        q = parent[p]
        canonical = q == p or values[q] != values[p]
        own = 0
        if canonical and counts[p] >= minimum_cells and values[p] > 0:
            raw_lq = totals[p] / (counts[p] * cell_area * national_mean)
            own = min(values[p], int(np.floor(raw_lq * factor + 1e-10)))
            canonical_n += 1
            if own < values[p]:
                raw_limited_n += 1
        capacity[p] = max(own, capacity[q]) if q != p else own
    return capacity, canonical_n, raw_limited_n


def supported_lq_field(densities, national_mean):
    """Require support at >=2 adjacent smoothing scales, using national mean."""
    previous = None
    support = None
    pair = None
    for i, density in enumerate(densities):
        current = np.asarray(density, np.float64) / national_mean
        if previous is not None:
            agreed = np.minimum(previous, current)
            if support is None:
                support = agreed
                pair = np.full(agreed.shape, i - 1, np.uint8)
            else:
                update = agreed > support
                support[update] = agreed[update]
                pair[update] = i - 1
        previous = current
    if support is None:
        raise ValueError('At least two adjacent smoothing scales are required')
    return support, pair


def regional_capacity(support_lq, mass, land, cell_area, factor=100,
                      minimum_cells=4):
    """T(x)>=lambda is a nested union of raw-LQ-qualified tree regions.

    Capacity of a connected tree node R is min(its support level, raw LQ_R).
    A failed parent does not remove an admissible child. The maximum ancestral
    capacity is propagated to each cell. Thresholding this field gives all
    maximal admissible nodes without counting nested regions twice.
    """
    if mass.shape != land.shape or support_lq.shape != land.shape:
        raise ValueError('Grid mismatch')
    national_mean = float(mass[land].sum(dtype=np.float64) /
                          (land.sum() * cell_area))
    levels = np.floor(np.maximum(support_lq, 0) * factor + 1e-10).astype(np.int32)
    levels[~land] = 0
    order = np.argsort(levels.ravel(), kind='stable')
    parent = _build_tree(levels.ravel(), order, *levels.shape)
    capacity, canonical_n, raw_limited_n = _capacity_field(
        levels.ravel(), order, parent, mass.ravel().astype(np.float64),
        land.ravel(), cell_area, national_mean, factor, minimum_cells)
    capacity = capacity.reshape(land.shape)
    capacity[~land] = 0
    meta = dict(national_mean_t_per_km2=national_mean,
                canonical_region_nodes=int(canonical_n),
                raw_mass_limited_nodes=int(raw_limited_n),
                maximum_admissible_lq=float(capacity.max() / factor),
                support_quantum_lq=1 / factor,
                minimum_region_cells=minimum_cells)
    return capacity, meta


def labels_at(capacity, threshold, factor=100):
    units = int(round(float(threshold) * factor))
    labels, n = ndi.label(capacity >= units, structure=np.ones((3, 3), np.uint8))
    return labels, n


def threshold_grid(upper):
    # One common ladder for every scenario; 1, 5, 10, ... are inspection values,
    # not an adopted policy cutoff. Include a zero-coverage upper endpoint.
    values = np.r_[np.arange(1, 10, .25), np.arange(10, 30, .5),
                   np.arange(30, 100, 1),
                   np.arange(100, max(105, np.ceil(upper / 5) * 5 + 5), 5)]
    return np.unique(np.round(values, 2))
