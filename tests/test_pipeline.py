import pytest
from sage.all import DiGraph, ZZ
from spherogram import Link

import helper
import simple


@pytest.mark.parametrize(
    ("name", "segment", "state_count", "edge_count", "alexander_coefficients"),
    [
        ("3_1", 0, 3, 2, (1, -1, 1)),
        ("3_1", 1, 3, 2, (1, -1, 1)),
        ("4_1", 0, 5, 4, (1, -3, 1)),
        ("4_1", 1, 5, 5, (1, -3, 1)),
        ("8_18", 0, 45, 78, (1, -5, 10, -13, 10, -5, 1)),
    ],
)
def test_reference_diagrams(name, segment, state_count, edge_count, alexander_coefficients):
    knot = Link(name)
    graph = simple.lattice(knot, fixed_segment=segment)
    polynomial, vectors = simple.f_polynomial(knot, fixed_segment=segment, return_vectors=True)
    segment_count = 2 * len(knot.crossings)
    alexander = simple.alexander_specialization(knot, fixed_segment=segment)
    normalized = helper.normalize_laurent_polynomial(alexander)

    assert graph.order() == len(simple.matchings(knot, segment)) == state_count
    assert graph.size() == edge_count
    assert segment not in graph.edge_labels()
    assert polynomial(*([0] * segment_count)) == 1
    assert polynomial(*([1] * segment_count)) == state_count
    assert vectors == helper.validate_lattice(graph, segment_count)
    assert tuple(normalized[i] for i in range(normalized.degree() + 1)) == alexander_coefficients


def test_trefoil_bundle_preserves_the_fixed_segment():
    knot = Link("3_1")
    default = simple.all_constructions(knot, include_representation=False)
    alternate = simple.all_constructions(knot, fixed_segment=1, include_representation=False)

    assert set(default["lattice"].edge_labels()) == {1, 5}
    assert set(alternate["lattice"].edge_labels()) == {0, 2}
    assert str(default["F"]) == "y1*y5 + y5 + 1"
    assert str(alternate["F"]) == "y0*y2 + y2 + 1"


def test_trefoil_representation_validators():
    knot = Link("3_1")
    _, data = simple.quiver_representation(knot, return_data=True)
    graph = simple.lattice(knot)
    original_f, vectors = helper.f_polynomial_from_lattice(graph, 6)

    assert original_f == simple.f_polynomial(knot)
    assert len(data["maps"]) == 12
    assert helper.validate_sage_map_shapes(data["spaces"], data["maps"])
    assert helper.validate_maximal_dimension(graph, data["spaces"], vectors)
    region_cycles, arrow_to_region = helper.build_region_cycles(
        knot, data["corner_to_arrow"], data["arrow_information"]
    )
    assert helper.validate_jacobian_relations(
        data["maps"], data["crossing_cycles"], region_cycles, arrow_to_region,
        data["arrow_information"],
    )


def test_kauffman_marker_placements_follow_clock_moves():
    knot = Link("4_1")
    states = simple.kauffman_states(knot, fixed_segment=ZZ(1))
    graph = simple.clock_move_graph(knot, fixed_segment=1)
    crossings = {crossing.label: crossing for crossing in knot.crossings}

    assert len(states) == graph.order()
    for markers in states:
        assert markers.keys() == crossings.keys()
        assert all(corner in range(4) for corner in markers.values())

    for source, target, segment in graph.edge_iterator(labels=True):
        changed = {label for label in crossings if states[source][label] != states[target][label]}
        assert len(changed) == 2
        assert all(segment in crossings[label].strand_labels for label in changed)


def test_reference_and_path_validation():
    knot = Link("3_1")
    assert helper.validate_alexander_polynomial(
        knot, simple.f_polynomial(knot), simple.segment_types(knot)
    ) == simple.alexander_specialization(knot)

    graph = DiGraph([(0, 1, 0), (0, 2, 1), (1, 3, 0), (2, 3, 1)])
    with pytest.raises(ValueError, match="depends on path"):
        helper.validate_lattice(graph, 2)


def test_invalid_fixed_segment_has_a_helpful_error():
    with pytest.raises(ValueError, match="Fixed segment 100 does not occur"):
        simple.clock_move_graph(Link("3_1"), fixed_segment=100)


def test_trefoil_cluster_quiver_and_path_algebra():
    knot = Link("3_1")
    exchange_matrix = simple.knot_quiver(knot).b_matrix()
    digraph, _, _, generators = simple.path_algebra(knot)

    assert exchange_matrix.dimensions() == (6, 6)
    assert exchange_matrix == -exchange_matrix.transpose()
    assert (digraph.order(), digraph.size()) == (6, 6)
    assert len(generators) == 12


def test_matchings_does_not_build_the_clock_graph(monkeypatch):
    def unexpected_clock_graph(_matchings):
        pytest.fail("matchings should only enumerate Kauffman states")

    monkeypatch.setattr(simple, "_lattice_from_matchings", unexpected_clock_graph)
    assert len(simple.matchings(Link("3_1"))) == 3
