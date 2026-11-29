from spherogram import Link

import homfly
import simple


def test_trefoil_bounded_specialization_search():
    knot = Link("3_1")
    assert simple.homflypt(knot) == homfly.homfly_polynomial(knot)

    result = simple.search_specializations(knot, name="trefoil", exponent_values=(0,))
    assert result["case_order"] == ["trefoil"]
    assert result["tested"] == result["total_candidates"] == 4
    assert result["survivors"] == []
    assert sum(result["rejection_counts"].values()) == 4


def test_iterable_search_bounds_and_exact_match():
    knot = Link("3_1")
    f_polynomial = simple.f_polynomial(knot)
    segment_types = simple.segment_types(knot)
    rule = {"UO": (-1, 0, 1), "OU": (-1, 0, -1)}
    case = homfly.prepare_specialization_case(
        "Alexander weights", f_polynomial, segment_types, {(0, -2): 1, (0, -1): -1, (0, 0): 1}
    )
    result = homfly.search_local_specializations(
        [case], exponent_values=iter(range(-1, 2)), signs=iter((-1, 1)), collapse=(0, 1)
    )

    assert result["tested"] == result["total_candidates"] == 9
    assert rule in result["survivors"]
    assert homfly.reject_specialization_rule(case, rule)["stage"] == "passed"
