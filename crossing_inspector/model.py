"""Lazy data adapter for the crossing inspector.

This module intentionally does not import SageMath or Spherogram.  It operates
on the link object supplied by the caller and delegates the expensive lattice
and F-polynomial calculations to the user's existing pipeline module.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any, Callable

from knot_diagram import change_crossing, oriented_smoothing


Variant = str
_VALID_VARIANTS = ("original", "sign_change", "smoothing")


def _lookup(namespace: Any, name: str) -> Callable[..., Any]:
    """Find a named callable in a module-like object or dictionary."""
    value = namespace.get(name) if isinstance(namespace, Mapping) else getattr(namespace, name, None)
    if not callable(value):
        raise AttributeError(
            f"The supplied pipeline does not provide a callable {name!r}. "
            "Pass the imported pipeline module, or globals() after loading the file."
        )
    return value


def _unique_ints(values):
    return tuple(dict.fromkeys(int(value) for value in values))


@dataclass(frozen=True)
class VariantDiagram:
    """One local diagram variant at a selected crossing."""

    knot: Any
    variant: Variant
    crossing_index: int
    sign: int | None
    segments: tuple[int, ...]
    original_segments: tuple[int, ...]
    position_segments: tuple[int, ...] = ()
    smoothing_pairs: tuple[tuple[int, int], ...] = ()
    pair_segments: tuple[int, ...] = ()


class CrossingDataStore:
    """Compute crossing variants and segment data only when selected.

    The original link object is never modified.  Crossing changes and
    smoothings are carried out on copies and cached by crossing index.
    """

    def __init__(self, knot: Any, pipeline: Any = None):
        if pipeline is None:
            import simple as pipeline

        self.knot = knot
        self.pipeline = pipeline
        self._f_polynomial = _lookup(pipeline, "f_polynomial")
        self._lattice = self._optional("clock_move_graph") or _lookup(pipeline, "lattice")
        self._dimension_vectors = self._optional("dimension_vectors")
        self._segment_types = self._optional("segment_types")

        self._variant_cache: dict[tuple[int, Variant], VariantDiagram] = {}
        self._record_cache: dict[tuple[int, Variant, int], dict[str, Any]] = {}

    def _optional(self, name: str):
        value = self.pipeline.get(name) if isinstance(self.pipeline, Mapping) else getattr(self.pipeline, name, None)
        return value if callable(value) else None

    @property
    def crossing_count(self) -> int:
        return len(self.knot.crossings)

    def crossing_label(self, crossing_index: int):
        return self.knot.crossings[int(crossing_index)].label

    def crossing_sign(self, crossing_index: int) -> int:
        return int(self.knot.crossings[int(crossing_index)].sign)

    def original_position_segments(self, crossing_index: int) -> tuple[int, ...]:
        crossing = self.knot.crossings[int(crossing_index)]
        return tuple(int(value) for value in crossing.strand_labels)

    def original_segments(self, crossing_index: int) -> tuple[int, ...]:
        return _unique_ints(self.original_position_segments(crossing_index))

    def variant(self, crossing_index: int, variant: Variant) -> VariantDiagram:
        crossing_index = int(crossing_index)
        if variant not in _VALID_VARIANTS:
            raise ValueError(f"variant must be one of {_VALID_VARIANTS}")

        key = (crossing_index, variant)
        if key not in self._variant_cache:
            if variant == "original":
                self._variant_cache[key] = self._original(crossing_index)
            elif variant == "sign_change":
                self._variant_cache[key] = self._sign_change(crossing_index)
            else:
                self._variant_cache[key] = self._smoothing(crossing_index)

        return self._variant_cache[key]

    def _original(self, crossing_index: int) -> VariantDiagram:
        segments = self.original_segments(crossing_index)
        return VariantDiagram(
            knot=self.knot,
            variant="original",
            crossing_index=crossing_index,
            sign=self.crossing_sign(crossing_index),
            segments=segments,
            original_segments=segments,
            position_segments=self.original_position_segments(crossing_index),
        )

    def _sign_change(self, crossing_index: int) -> VariantDiagram:
        changed = change_crossing(self.knot, crossing_index)
        changed_crossing = changed.crossings[crossing_index]
        return VariantDiagram(
            knot=changed,
            variant="sign_change",
            crossing_index=crossing_index,
            sign=int(changed_crossing.sign),
            segments=_unique_ints(changed_crossing.strand_labels),
            original_segments=self.original_segments(crossing_index),
            position_segments=tuple(int(value) for value in changed_crossing.strand_labels),
        )

    def _smoothing(self, crossing_index: int) -> VariantDiagram:
        smoothed, pair_segments, pairs = oriented_smoothing(self.knot, crossing_index)
        return VariantDiagram(
            knot=smoothed,
            variant="smoothing",
            crossing_index=crossing_index,
            sign=None,
            segments=_unique_ints(pair_segments),
            original_segments=self.original_segments(crossing_index),
            position_segments=self.original_position_segments(crossing_index),
            smoothing_pairs=pairs,
            pair_segments=pair_segments,
        )

    def record(self, crossing_index: int, variant: Variant, segment: int) -> dict[str, Any]:
        """Return the selected F-polynomial, lattice, and optional metadata."""
        crossing_index = int(crossing_index)
        segment = int(segment)
        diagram = self.variant(crossing_index, variant)

        if segment not in diagram.segments:
            raise ValueError(
                f"Segment {segment} is not available for crossing {crossing_index} "
                f"in view {variant!r}."
            )

        key = (crossing_index, variant, segment)
        if key not in self._record_cache:
            result = {
                "F": self._f_polynomial(diagram.knot, segment),
                "lattice": self._lattice(diagram.knot, segment),
            }

            if self._dimension_vectors is not None:
                try:
                    result["dimension_vectors"] = self._dimension_vectors(diagram.knot, segment)
                except Exception as error:  # Metadata should not break the inspector.
                    result["dimension_vectors_error"] = error

            if self._segment_types is not None:
                try:
                    result["segment_types"] = self._segment_types(diagram.knot)
                except Exception as error:
                    result["segment_types_error"] = error

            self._record_cache[key] = result

        return self._record_cache[key]

    def clear(self) -> None:
        """Forget copied variants and computed records owned by the inspector."""
        self._variant_cache.clear()
        self._record_cache.clear()
