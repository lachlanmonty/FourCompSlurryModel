"""Cumulative passing by mass for solids with one common density."""
import numpy as np


def passing_size(size, passing, percent):
    """Invert a sorted PSD, taking the first size on a plateau. Never extrapolate."""
    if not passing[0] <= percent <= passing[-1]:
        return None
    i = np.searchsorted(passing, percent)
    if passing[i] == percent:
        return size[i]
    return np.exp(np.interp(percent, passing[i-1:i+1], np.log(size[i-1:i+1])))


def split_psd(size, passing, diameter_mm):
    size, passing = np.asarray(size, float), np.asarray(passing, float)
    if len(size) < 2 or not np.isfinite([size, passing]).all() or min(size) <= 0:
        raise ValueError("Enter at least two complete rows with positive particle sizes.")
    order = size.argsort()
    size, passing = size[order], passing[order]
    if np.any(np.diff(size) == 0) or np.any(np.diff(passing) < 0):
        raise ValueError("Use unique sizes and non-decreasing cumulative passing.")
    if passing[0] < 0 or passing[-1] > 100:
        raise ValueError("Passing must be between 0 and 100%.")
    cuts = [40, 200, 15 * diameter_mm]
    if cuts[-1] <= 200:
        raise ValueError("The 1.5% pipe cut must be above 200 µm.")
    if (size[0] > 40 and passing[0] > 0) or (size[-1] < cuts[-1] and passing[-1] < 100):
        raise ValueError(f"Cover 40 to {cuts[-1]:g} µm or supply 0% and 100% endpoints.")
    log_size = np.log(size)
    cumulative = np.interp(np.log(cuts), log_size, passing)
    fractions = np.diff([0, *cumulative, 100]) / 100
    median = None
    if fractions[2] > 0:
        target = (cumulative[1] + cumulative[2]) / 2
        median = np.clip(np.exp(np.interp(target, passing, log_size)), *cuts[1:])
    return fractions, median, size, passing
