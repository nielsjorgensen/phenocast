"""Degree-day phenology forecasting for points and grids."""

from . import catalog
from .degree_days import METHODS, convert_degree_days, convert_temperature, degree_days
from .project import Projection, project_event
from .season import accumulate, event_dates, first_crossing, season_labels, season_start

__version__ = "0.0.1"

__all__ = [
    "METHODS",
    "Projection",
    "accumulate",
    "catalog",
    "convert_degree_days",
    "convert_temperature",
    "degree_days",
    "event_dates",
    "first_crossing",
    "project_event",
    "season_labels",
    "season_start",
]
