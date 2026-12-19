"""Daily degree-day calculation.

Every method assumes a within-day temperature profile between ``tmin`` and ``tmax``.
With lower threshold ``L`` and a *horizontal* upper cutoff ``U``, daily degree-days are

    DD = mean_t[ clip(T(t), L, U) - L ] = A(L) - A(U)

where ``A(x) = mean_t[ max(T(t) - x, 0) ]`` is the mean excess of the profile over ``x``.
Each method therefore only needs its own ``A``; the cutoff logic is shared.

"Double" methods split the day in two: the first half uses today's ``tmin`` and
``tmax``, the second half uses today's ``tmax`` and *tomorrow's* ``tmin``. The last
day of a series has no tomorrow, so it falls back to today's ``tmin``.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import xarray as xr

Method = Literal["simple", "single_triangle", "double_triangle", "single_sine", "double_sine"]
METHODS: tuple[str, ...] = (
    "simple",
    "single_triangle",
    "double_triangle",
    "single_sine",
    "double_sine",
)
Unit = Literal["F", "C"]


# --------------------------------------------------------------------------- units


def convert_temperature(values, from_unit: Unit, to_unit: Unit):
    """Convert absolute temperatures between °F and °C."""
    from_unit, to_unit = _check_unit(from_unit), _check_unit(to_unit)
    if from_unit == to_unit:
        return values
    if from_unit == "C":
        return values * 9.0 / 5.0 + 32.0
    return (values - 32.0) * 5.0 / 9.0


def convert_degree_days(values, from_unit: Unit, to_unit: Unit):
    """Convert degree-days (temperature *differences*) between °F-days and °C-days."""
    from_unit, to_unit = _check_unit(from_unit), _check_unit(to_unit)
    if from_unit == to_unit:
        return values
    return values * 9.0 / 5.0 if from_unit == "C" else values * 5.0 / 9.0


def _check_unit(unit: str) -> str:
    u = str(unit).upper().lstrip("°")
    if u not in ("F", "C"):
        raise ValueError(f"unit must be 'F' or 'C', got {unit!r}")
    return u


# ------------------------------------------------------------- profile excesses


def _excess_simple(tmin, tmax, x):
    """Mean excess over ``x`` when the day is assumed constant at its mean."""
    return np.maximum((tmin + tmax) / 2.0 - x, 0.0)


def _excess_triangle(tmin, tmax, x):
    """Mean excess over ``x`` for a linear rise and fall between tmin and tmax.

    A symmetric triangle visits every temperature in [tmin, tmax] equally often,
    so this is E[max(X - x, 0)] for X ~ Uniform(tmin, tmax).
    """
    lo, hi = np.minimum(tmin, tmax), np.maximum(tmin, tmax)
    width = hi - lo
    safe = np.where(width > 0, width, 1.0)
    partial = (hi - x) ** 2 / (2.0 * safe)
    return np.where(x <= lo, (lo + hi) / 2.0 - x, np.where(x >= hi, 0.0, partial))


def _excess_sine(tmin, tmax, x):
    """Mean excess over ``x`` for a sine curve between tmin and tmax (Allen 1976)."""
    lo, hi = np.minimum(tmin, tmax), np.maximum(tmin, tmax)
    mean, amp = (lo + hi) / 2.0, (hi - lo) / 2.0
    safe = np.where(amp > 0, amp, 1.0)
    theta = np.arcsin(np.clip((x - mean) / safe, -1.0, 1.0))
    partial = ((mean - x) * (np.pi / 2.0 - theta) + amp * np.cos(theta)) / np.pi
    return np.where(x <= lo, mean - x, np.where(x >= hi, 0.0, partial))


_EXCESS = {"simple": _excess_simple, "triangle": _excess_triangle, "sine": _excess_sine}


def _daily(excess, tmin, tmax, base, upper):
    dd = excess(tmin, tmax, base)
    if upper is not None:
        dd = dd - excess(tmin, tmax, upper)
    return dd


def _next_along(a, axis: int):
    """Values from the following step along ``axis``; the last step repeats itself."""
    n = a.shape[axis]
    if n == 0:
        return a
    head = [slice(None)] * a.ndim
    tail = [slice(None)] * a.ndim
    head[axis] = slice(1, None)
    tail[axis] = slice(n - 1, None)
    return np.concatenate([a[tuple(head)], a[tuple(tail)]], axis=axis)


def _compute(tmin, tmax, method: str, base: float, upper: float | None, axis: int):
    if method == "simple":
        return _daily(_EXCESS["simple"], tmin, tmax, base, upper)
    shape, _, kind = method.partition("_")
    if shape not in ("single", "double") or kind not in ("triangle", "sine"):
        raise ValueError(f"unknown method {method!r}; choose from {METHODS}")
    excess = _EXCESS[kind]
    if shape == "single":
        return _daily(excess, tmin, tmax, base, upper)
    tmin_next = _next_along(tmin, axis)
    return 0.5 * _daily(excess, tmin, tmax, base, upper) + 0.5 * _daily(
        excess, tmin_next, tmax, base, upper
    )


# --------------------------------------------------------------------- public API


def degree_days(
    tmin,
    tmax,
    *,
    base: float,
    upper: float | None = None,
    method: Method = "simple",
    time_dim: str = "time",
    axis: int = 0,
):
    """Daily degree-days from daily minimum and maximum temperature.

    Parameters
    ----------
    tmin, tmax
        Daily minimum and maximum temperature, in the same units as ``base`` and
        ``upper``. Either NumPy arrays (time along ``axis``) or xarray DataArrays
        (time along ``time_dim``). DataArrays may be dask-backed.
    base
        Lower developmental threshold.
    upper
        Upper threshold, applied as a horizontal cutoff. ``None`` means no cutoff.
    method
        One of ``"simple"``, ``"single_triangle"``, ``"double_triangle"``,
        ``"single_sine"``, ``"double_sine"``.

    Returns
    -------
    Daily degree-days with the same shape (and coordinates) as the inputs.
    Missing temperatures give missing degree-days.
    """
    if method not in METHODS:
        raise ValueError(f"unknown method {method!r}; choose from {METHODS}")
    if upper is not None and upper <= base:
        raise ValueError(f"upper ({upper}) must be greater than base ({base})")

    if isinstance(tmin, xr.DataArray) or isinstance(tmax, xr.DataArray):
        tmin, tmax = xr.align(xr.DataArray(tmin), xr.DataArray(tmax), join="exact")
        tmin, tmax = xr.broadcast(tmin, tmax)
        if time_dim not in tmin.dims:
            raise ValueError(f"time dimension {time_dim!r} not in {tmin.dims}")
        ax = tmin.get_axis_num(time_dim)
        data = _compute(tmin.data, tmax.data, method, base, upper, ax)
        out = xr.DataArray(data, coords=tmin.coords, dims=tmin.dims, name="degree_days")
        out.attrs.update(
            method=method, base=base, upper="none" if upper is None else upper
        )
        if "units" in tmin.attrs:
            out.attrs["units"] = f"degree_days_{tmin.attrs['units']}"
        return out

    tmin = np.asarray(tmin, dtype=float)
    tmax = np.asarray(tmax, dtype=float)
    tmin, tmax = np.broadcast_arrays(tmin, tmax)
    return _compute(tmin, tmax, method, base, upper, axis)
