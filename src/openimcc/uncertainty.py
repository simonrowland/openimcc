"""Named first-order uncertainty terms for activities and gas pressures."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
import math
from types import MappingProxyType


SystematicInterval = tuple[float, float, str]


@dataclass(frozen=True)
class UncertaintyRecord:
    """Random dex contributions and separate systematic dex intervals."""

    sigma_dex: float
    terms: Mapping[str, float] = field(default_factory=dict)
    systematic: tuple[SystematicInterval, ...] = ()
    unquantified: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "terms", MappingProxyType(dict(self.terms)))
        object.__setattr__(
            self,
            "systematic",
            tuple(
                (float(lo), float(hi), str(source_id))
                for lo, hi, source_id in self.systematic
            ),
        )
        object.__setattr__(self, "unquantified", tuple(dict.fromkeys(self.unquantified)))

    def __reduce__(self):
        # The read-only terms view cannot be pickled; rebuild from a plain dict
        # so records embedded in picklable trace flags round-trip unchanged.
        return (
            UncertaintyRecord,
            (self.sigma_dex, dict(self.terms), self.systematic, self.unquantified),
        )


def uncertainty_record(
    terms: Mapping[str, float] | None = None,
    *,
    systematic: tuple[SystematicInterval, ...] = (),
    unquantified: tuple[str, ...] = (),
) -> UncertaintyRecord:
    """Combine signed contributions sharing a source before applying RSS."""
    combined: dict[str, float] = {}
    for source, contribution in (terms or {}).items():
        combined[source] = combined.get(source, 0.0) + float(contribution)
    combined = {source: value for source, value in combined.items() if value != 0.0}
    sigma = math.sqrt(math.fsum(value * value for value in combined.values()))
    return UncertaintyRecord(
        sigma,
        combined,
        systematic,
        tuple(dict.fromkeys(unquantified)),
    )


def scale_systematic_intervals(
    intervals: tuple[SystematicInterval, ...], coefficient: float
) -> tuple[SystematicInterval, ...]:
    """Scale intervals in dex, reversing endpoints for a negative coefficient."""
    scaled = []
    for lo, hi, source_id in intervals:
        scaled_lo = coefficient * lo
        scaled_hi = coefficient * hi
        if coefficient < 0.0:
            scaled_lo, scaled_hi = scaled_hi, scaled_lo
        scaled.append((scaled_lo, scaled_hi, source_id))
    return tuple(scaled)
