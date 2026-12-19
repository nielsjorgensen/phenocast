"""Catalogue of published degree-day thresholds, each with its method and source."""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources

import yaml

from .degree_days import METHODS, Unit, convert_temperature, degree_days
from .season import _parse_start

CONFIDENCE_LEVELS = ("published", "extension", "calibrated", "personal_communication", "unverified")
"""``calibrated``: fitted by phenocast from observations; see the entry's ``skill`` and
``region`` and VALIDATION.md. Valid only within the stated region."""


@dataclass(frozen=True)
class Event:
    """One phenological event with everything needed to compute it."""

    species: str
    common_name: str
    scientific_name: str
    invasive_us: bool
    stage: str
    threshold: float
    units: Unit
    base: float
    upper: float | None
    method: str
    start: str
    source: str
    confidence: str
    threshold_end: float | None = None
    source_url: str | None = None
    notes: str | None = None
    extra: dict = field(default_factory=dict, compare=False, repr=False)

    @property
    def key(self) -> str:
        return f"{self.species}/{self.stage}"

    def degree_days(self, tmin, tmax, *, units: Unit, **kwargs):
        """Daily degree-days for this event from temperatures given in ``units``.

        Temperatures are converted to the event's own units, so the result is in
        the same degree-day units as ``threshold``.
        """
        tmin = convert_temperature(tmin, units, self.units)
        tmax = convert_temperature(tmax, units, self.units)
        return degree_days(tmin, tmax, base=self.base, upper=self.upper, method=self.method, **kwargs)


def _validate(event: Event) -> None:
    where = event.key
    if event.method not in METHODS:
        raise ValueError(f"{where}: unknown method {event.method!r}")
    if event.units not in ("F", "C"):
        raise ValueError(f"{where}: units must be F or C")
    if event.upper is not None and event.upper <= event.base:
        raise ValueError(f"{where}: upper must exceed base")
    if event.confidence not in CONFIDENCE_LEVELS:
        raise ValueError(f"{where}: confidence must be one of {CONFIDENCE_LEVELS}")
    if event.threshold_end is not None and event.threshold_end < event.threshold:
        raise ValueError(f"{where}: threshold_end is below threshold")
    _parse_start(event.start)


def parse(document: dict) -> dict[str, Event]:
    """Build events from a catalogue document (the structure of ``species.yaml``)."""
    known = {f for f in Event.__dataclass_fields__} - {"species", "common_name", "scientific_name", "invasive_us", "extra"}
    events: dict[str, Event] = {}
    for species_id, info in document["species"].items():
        for raw in info["events"]:
            raw = dict(raw)
            extra = {k: raw.pop(k) for k in list(raw) if k not in known}
            event = Event(
                species=species_id,
                common_name=info["common_name"],
                scientific_name=info["scientific_name"],
                invasive_us=bool(info.get("invasive_us", False)),
                start=str(raw.pop("start", "01-01")),
                extra=extra,
                **raw,
            )
            _validate(event)
            if event.key in events:
                raise ValueError(f"duplicate event {event.key}")
            events[event.key] = event
    return events


@lru_cache(maxsize=1)
def _builtin() -> dict[str, Event]:
    text = resources.files("phenocast").joinpath("data/species.yaml").read_text(encoding="utf-8")
    return parse(yaml.safe_load(text))


def events() -> list[Event]:
    """Every event in the built-in catalogue."""
    return list(_builtin().values())


def species() -> list[str]:
    """Species identifiers in the built-in catalogue."""
    return sorted({e.species for e in _builtin().values()})


def get(species_id: str, stage: str | None = None) -> Event:
    """Look up one event. ``stage`` may be omitted when the species has only one."""
    matches = [e for e in _builtin().values() if e.species == species_id]
    if not matches:
        raise KeyError(f"unknown species {species_id!r}; known: {species()}")
    if stage is None:
        if len(matches) > 1:
            raise KeyError(f"{species_id} has several stages: {[e.stage for e in matches]}")
        return matches[0]
    for e in matches:
        if e.stage == stage:
            return e
    raise KeyError(f"{species_id} has no stage {stage!r}; stages: {[e.stage for e in matches]}")
