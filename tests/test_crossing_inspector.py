import pytest
from spherogram import Link

import simple
from crossing_inspector import CrossingDataStore


def test_crossing_variants_and_records():
    knot = Link("3_1")
    original_pd = knot.PD_code()
    store = CrossingDataStore(knot)
    original = store.variant(0, "original")
    changed = store.variant(0, "sign_change")
    smoothed = store.variant(0, "smoothing")

    assert original.knot is knot
    assert changed.sign == -original.sign
    assert len(changed.knot.crossings) == 3
    assert len(smoothed.knot.crossings) == 2
    assert len(smoothed.pair_segments) == 2
    assert knot.PD_code() == original_pd

    for variant in (original, changed, smoothed):
        segment = variant.segments[0]
        record = store.record(0, variant.variant, segment)
        assert record["F"] == simple.f_polynomial(variant.knot, fixed_segment=segment)
        assert set(record["lattice"].edge_labels()) == set(
            simple.lattice(variant.knot, fixed_segment=segment).edge_labels()
        )

    with pytest.raises(ValueError, match="not available"):
        store.record(0, "original", 999)


@pytest.mark.parametrize("graph_name", ["clock_move_graph", "lattice"])
def test_inspector_accepts_custom_pipeline_mapping(graph_name):
    knot = Link("3_1")
    store = CrossingDataStore(
        knot, {"f_polynomial": simple.f_polynomial, graph_name: simple.clock_move_graph}
    )
    segment = store.original_segments(0)[0]
    assert store.record(0, "original", segment)["F"] == simple.f_polynomial(knot, segment)
