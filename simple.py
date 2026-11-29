#!/usr/bin/env sage

"""SageMath interface for diagram quivers, Kauffman states, and F-polynomials."""

from collections import Counter, OrderedDict, defaultdict
from itertools import combinations
from operator import index
from statistics import mode
from spherogram import Link
import random
import snappy
import networkx as nx
from sage.all import (
    ClusterQuiver,
    DiGraph,
    Graph,
    Poset,
    QQ,
    identity_matrix,
    zero_matrix,
)


from helper import (
    _f_polynomial_from_vectors,
    _propagate_dimension_vectors,
    alexander_specialization as _specialize_alexander,
)
from homfly import homfly_polynomial
from knot_diagram import change_crossing, oriented_smoothing

# Entries retain their link so that its object ID cannot be reused while cached.
_CACHE = OrderedDict()
_CACHE_SIZE = 128


def _key(K, fixed_segment):
    pd_code = tuple(tuple(int(x) for x in crossing) for crossing in K.PD_code())
    return id(K), pd_code, int(fixed_segment)


def clear_cache():
    """Forget all cached constructions."""
    _CACHE.clear()


def random_pd_codes(
    K,
    number=10,
    min_moves=5,
    max_moves=30,
    prob_type_1=0.3,
    prob_type_2=0.3,
    unique=True,
    seed=None,
):
    """
    Return randomized PD codes representing the same knot as K.

    min_moves, max_moves:
        Range for the number of random Reidemeister moves.

    prob_type_1:
        Probability of choosing a Type I move.

    prob_type_2:
        Probability of choosing a Type II move.

    The remaining probability is used for Type III moves.
    """

    if min_moves < 0 or max_moves < min_moves:
        raise ValueError("Require 0 <= min_moves <= max_moves.")

    if prob_type_1 < 0 or prob_type_2 < 0:
        raise ValueError("Move probabilities must be nonnegative.")

    if prob_type_1 + prob_type_2 > 1:
        raise ValueError(
            "prob_type_1 + prob_type_2 must be at most 1."
        )

    if seed is not None:
        random.seed(seed)

    pd_codes = []
    seen = set()
    attempts = 0
    max_attempts = 20 * number

    while len(pd_codes) < number and attempts < max_attempts:
        attempts += 1

        L = K.copy()
        moves = random.randint(min_moves, max_moves)

        L.backtrack(
            steps=moves,
            prob_type_1=prob_type_1,
            prob_type_2=prob_type_2,
        )

        pd_tuple = tuple(
            tuple(int(x) for x in crossing)
            for crossing in L.PD_code()
        )

        if unique and pd_tuple in seen:
            continue

        seen.add(pd_tuple)
        pd_codes.append([list(crossing) for crossing in pd_tuple])

    return pd_codes


# ---------------------------------------------------------------------------
# Knot quiver
# ---------------------------------------------------------------------------


def knot_digraph(K):
    """Clockwise four-cycle quiver digraph associated to the diagram."""
    D = DiGraph(loops=True)

    for crossing in K.crossings:
        strands = list(reversed(crossing.strand_labels))

        for i in range(4):
            D.add_edge(
                strands[i],
                strands[(i + 1) % 4],
                crossing.label,
            )

    return D


def knot_quiver(K):
    """Sage ClusterQuiver associated to K."""
    D = knot_digraph(K)
    A = D.adjacency_matrix()
    return ClusterQuiver(A - A.transpose())


# ---------------------------------------------------------------------------
# Kauffman states and state lattice
# ---------------------------------------------------------------------------


def _face_states(faces, fixed_segment):
    states = {i: True for i in range(len(faces))}

    for face_index, face in enumerate(faces):
        for corner in face:
            labels = corner.crossing.strand_labels
            i = corner.strand_index

            if (
                labels[i] == fixed_segment
                or labels[(i + 1) % 4] == fixed_segment
            ):
                states[face_index] = False

    return states


def _matching_graph(faces, face_states):
    G = nx.Graph()
    unfixed = [i for i, active in face_states.items() if active]

    for local_face_index, face_index in enumerate(unfixed):
        face = faces[face_index]
        face_label = f"F{local_face_index}"

        for corner in face:
            crossing = corner.crossing
            i = corner.strand_index
            labels = crossing.strand_labels

            G.add_edge(
                face_label,
                f"c{crossing.label}",
                strands=(
                    crossing,
                    labels[i],
                    labels[(i + 1) % 4],
                ),
                corner_index=i,
            )

    return G


def _clean_matching(matching):
    cleaned = set()

    for region in matching:
        crossing, strand_a, strand_b = region[2]["strands"]
        cleaned.add(
            (
                region[0],
                region[1],
                crossing,
                strand_a,
                strand_b,
            )
        )

    return cleaned


def _matching_difference(matching_one, matching_two):
    return _changed_corners(_clean_matching(matching_one), _clean_matching(matching_two))


def _changed_corners(cleaned_one, cleaned_two):
    differences = cleaned_one.symmetric_difference(cleaned_two)

    state_one = [list(x) for x in differences if x in cleaned_one]
    state_two = [list(x) for x in differences if x in cleaned_two]

    return state_one, state_two


def _changed_segment(state_one, state_two):
    labels = []

    for state in (state_one, state_two):
        for corner in state:
            labels.extend((corner[3], corner[4]))

    candidate = mode(labels)
    return candidate if labels.count(candidate) == 4 else -1


def _transposition(cleaned_one, cleaned_two):
    state_one, state_two = _changed_corners(cleaned_one, cleaned_two)

    if len(state_one) + len(state_two) != 4:
        return None

    segment = _changed_segment(state_one, state_two)

    if segment < 0:
        return None

    counterclockwise = state_one[0][3] != segment
    return segment, counterclockwise


def _lattice_from_matchings(perfect_matchings):
    L = DiGraph(loops=True)
    L.add_vertices(range(len(perfect_matchings)))
    cleaned = [_clean_matching(matching) for matching in perfect_matchings]

    for i, j in combinations(range(len(perfect_matchings)), 2):
        change = _transposition(cleaned[i], cleaned[j])

        if change is None:
            continue

        segment, counterclockwise = change

        if counterclockwise:
            L.add_edge(i, j, segment)
        else:
            L.add_edge(j, i, segment)

    return L


def _state_data(K, fixed_segment):
    fixed_segment = index(fixed_segment)
    cache_key = _key(K, fixed_segment)

    if cache_key not in _CACHE:
        segments = {label for crossing in K.crossings for label in crossing.strand_labels}
        if fixed_segment not in segments:
            raise ValueError(f"Fixed segment {fixed_segment} does not occur in the diagram")

        faces = K.faces()
        face_states = _face_states(faces, fixed_segment)
        nx_graph = _matching_graph(faces, face_states)
        sage_graph = Graph(nx_graph)

        _CACHE[cache_key] = {
            "K": K,
            "fixed_segment": fixed_segment,
            "pd_code": K.PD_code(),
            "faces": faces,
            "face_states": face_states,
            "matching_graph_nx": nx_graph,
            "matching_graph": sage_graph,
            "matchings": list(sage_graph.perfect_matchings(labels=True)),
        }
        if len(_CACHE) > _CACHE_SIZE:
            _CACHE.popitem(last=False)

    _CACHE.move_to_end(cache_key)
    return _CACHE[cache_key]


def matchings(K, fixed_segment=0):
    """Return the perfect matchings used to encode Kauffman states."""
    return _state_data(K, fixed_segment)["matchings"]


def kauffman_states(K, fixed_segment=0):
    """Return marker placements in clock-graph vertex order.

    Each placement maps a crossing label to its marked corner index in
    Spherogram's local numbering.
    """
    return tuple(
        {data["strands"][0].label: data["corner_index"] for _, _, data in matching}
        for matching in matchings(K, fixed_segment)
    )


def clock_move_graph(K, fixed_segment=0):
    """Return the cached Sage digraph with one segment label per clock move."""
    data = _state_data(K, fixed_segment)
    if "lattice" not in data:
        data["lattice"] = _lattice_from_matchings(data["matchings"])
    return data["lattice"]


lattice = clock_move_graph


def poset(K, fixed_segment=0):
    """Return the Sage poset defined by the directed clock moves."""
    data = _state_data(K, fixed_segment)
    if "poset" not in data:
        data["poset"] = Poset(clock_move_graph(K, fixed_segment))
    return data["poset"]


def show_lattice(K, fixed_segment=0):
    lattice(K, fixed_segment).show(
        vertex_labels=False,
        edge_labels=True,
        method="js",
        charge=-5000,
    )


# ---------------------------------------------------------------------------
# Dimension vectors and F-polynomial
# ---------------------------------------------------------------------------


def dimension_vectors(K, fixed_segment=0):
    """Return the path-independent dimension vector of each Kauffman state."""
    data = _state_data(K, fixed_segment)
    if "dimension_vectors" not in data:
        data["dimension_vectors"] = _propagate_dimension_vectors(
            clock_move_graph(K, fixed_segment),
            2 * len(K.crossings),
        )
    return data["dimension_vectors"]


def f_polynomial(K, fixed_segment=0, return_vectors=False):
    """Return the F-polynomial and optionally the dimension vector of each state."""
    data = _state_data(K, fixed_segment)
    if "F" not in data:
        data["F"] = _f_polynomial_from_vectors(
            dimension_vectors(K, fixed_segment),
            2 * len(K.crossings),
        )
    if return_vectors:
        return data["F"], dimension_vectors(K, fixed_segment)
    return data["F"]


# ---------------------------------------------------------------------------
# Segment types and Alexander specialization
# ---------------------------------------------------------------------------


def segment_crossing_types(K):
    """Record whether each segment leaves/enters an under/over crossing."""
    information = {}

    for component in K.link_components:
        for i, target_entry in enumerate(component):
            source_entry = component[i - 1]
            segment = target_entry.strand_label()

            information[segment] = {
                "from": -1 if source_entry.is_under_crossing() else 1,
                "to": -1 if target_entry.is_under_crossing() else 1,
                "source": source_entry,
                "target": target_entry,
            }

    return information


def segment_types(K, merge_same=True):
    """Return UO/OU/same, or UO/OU/UU/OO when merge_same=False."""
    result = {}

    for segment, data in segment_crossing_types(K).items():
        source = "U" if data["from"] == -1 else "O"
        target = "U" if data["to"] == -1 else "O"
        local_type = source + target

        if merge_same and local_type in ("UU", "OO"):
            local_type = "same"

        result[segment] = local_type

    return result


def alexander_specialization(K, fixed_segment=0):
    """Apply the known Alexander substitution to F(K)."""
    data = _state_data(K, fixed_segment)

    if "alexander_specialization" not in data:
        data["alexander_specialization"] = _specialize_alexander(
            f_polynomial(K, fixed_segment),
            segment_types(K),
        )

    return data["alexander_specialization"]


# ---------------------------------------------------------------------------
# Quiver representation
# ---------------------------------------------------------------------------


def _sequences(L, perfect_matchings):
    levels = L.level_sets()
    minimum = levels[0][0]
    maximum = levels[-1][0]
    path = L.shortest_path(minimum, maximum)

    point_sequence = defaultdict(list)
    path_sequence = []

    for source, target in zip(path, path[1:]):
        segment = L.edge_label(source, target)
        difference = _matching_difference(
            perfect_matchings[source],
            perfect_matchings[target],
        )
        point_one = difference[0][0][2].label
        point_two = difference[0][1][2].label

        path_sequence.append(segment)
        point_sequence[point_one].append(segment)
        point_sequence[point_two].append(segment)

    return point_sequence, path_sequence


def _matrix(ell, matrix_type=None):
    I = identity_matrix(ell)

    if matrix_type is None or str(matrix_type).upper() == "I":
        return I

    matrix_type = str(matrix_type).upper()

    if matrix_type == "H":
        return I.stack(zero_matrix(1, ell))

    if matrix_type == "V":
        return zero_matrix(ell, 1).augment(I)

    if matrix_type == "J":
        H = I.stack(zero_matrix(1, ell))
        V = zero_matrix(ell, 1).augment(I)
        return H * V

    raise ValueError("matrix_type must be I, H, V, J, or None")


def _case_dictionary(ell):
    return {
        0: [(ell - 1, "J"), (ell, None), (ell, None), (ell, None)],
        1: [(ell, "V"), (ell, None), (ell, None), (ell, "H")],
        2: [(ell, "V"), (ell, None), (ell, "H"), (ell + 1, None)],
        3: [(ell, "V"), (ell, "H"), (ell + 1, None), (ell + 1, None)],
    }


def _crossing_map(crossing, point_sequence, strands, position):
    sequence = point_sequence[crossing.label]
    case_type = len(sequence) % 4
    ell = len(sequence) // 4
    start_index = strands.index(sequence[0])
    local_position = (position - start_index) % 4
    ell, matrix_type = _case_dictionary(ell)[case_type][local_position]
    return _matrix(ell, matrix_type)


def quiver_representation(K, fixed_segment=0, field=QQ, return_data=False):
    """Quiver representation associated to K and the chosen fixed segment."""
    L = clock_move_graph(K, fixed_segment)
    perfect_matchings = matchings(K, fixed_segment)
    point_sequence, path_sequence = _sequences(L, perfect_matchings)
    strand_count = 2 * len(K.crossings)

    dimensions = Counter(path_sequence)
    spaces = {
        segment: field ** dimensions[segment]
        for segment in range(strand_count)
    }

    D = DiGraph(multiedges=True, loops=True)
    maps = {}
    crossing_cycles = {}
    corner_to_arrow = {}
    arrow_information = {}
    arrow_number = 0

    for crossing in K.crossings:
        strands = list(reversed(crossing.strand_labels))
        crossing_cycles[crossing.label] = []

        for i in range(4):
            source = strands[i]
            target = strands[(i + 1) % 4]
            label = f"a{arrow_number}"
            source_dimension = spaces[source].dimension()
            target_dimension = spaces[target].dimension()

            if source_dimension == 0 or target_dimension == 0:
                paper_matrix = zero_matrix(
                    target_dimension,
                    source_dimension,
                )
            else:
                paper_matrix = _crossing_map(
                    crossing,
                    point_sequence,
                    strands,
                    i,
                )

            sage_matrix = paper_matrix.transpose()
            key = (source, target, label)

            D.add_edge(source, target, label)
            maps[key] = sage_matrix
            crossing_cycles[crossing.label].append(label)

            arrow_information[label] = {
                "source": source,
                "target": target,
                "key": key,
                "crossing": crossing.label,
                "crossing_position": i,
                "paper_matrix": paper_matrix,
                "sage_matrix": sage_matrix,
            }

            corner_to_arrow[(crossing.label, (2 - i) % 4)] = label
            arrow_number += 1

    path_semigroup = D.path_semigroup()
    module = path_semigroup.representation(
        field,
        spaces=spaces,
        maps=maps,
    )

    if not return_data:
        return module

    return module, {
        "digraph": D,
        "path_semigroup": path_semigroup,
        "spaces": spaces,
        "maps": maps,
        "point_sequence": point_sequence,
        "path_sequence": path_sequence,
        "crossing_cycles": crossing_cycles,
        "corner_to_arrow": corner_to_arrow,
        "arrow_information": arrow_information,
    }


# ---------------------------------------------------------------------------
# Path algebra and full bundle
# ---------------------------------------------------------------------------


representation = quiver_representation


def path_algebra(K, field=QQ, inject=False):
    """Path algebra of the cluster quiver digraph."""
    D0 = knot_quiver(K).digraph()
    edges = [
        (source, target, f"a{i}")
        for i, (source, target, _) in enumerate(
            D0.edges(sort=True),
            start=1,
        )
    ]
    D = DiGraph(edges, format="list_of_edges")
    D.add_vertices(D0.vertices(sort=True))
    P = D.path_semigroup()
    A = P.algebra(field)
    generators = dict(zip(A.variable_names(), A.gens()))

    if inject:
        A.inject_variables()

    return D, P, A, generators


def specialization_case(
    K,
    target_homfly,
    fixed_segment=0,
    merge_same=True,
    name="knot",
):
    """Prepare a diagram and target polynomial for the HOMFLY-PT search."""
    import homfly as hss

    return hss.prepare_specialization_case(
        name,
        f_polynomial(K, fixed_segment),
        segment_types(K, merge_same=merge_same),
        target_homfly,
    )


homflypt = homfly_polynomial


def search_specializations(
    K,
    fixed_segment=0,
    merge_same=True,
    name="knot",
    **search_options,
):
    """Run the existing local HOMFLYPT specialization search on K."""
    import homfly as hss

    target_homfly = homflypt(K)

    case = specialization_case(
        K,
        target_homfly,
        fixed_segment=fixed_segment,
        merge_same=merge_same,
        name=name,
    )

    return hss.search_local_specializations(
        cases=[case],
        **search_options,
    )


def search_multiple_knots(
    knots,
    fixed_segments=None,
    **search_options,
):
    """
    Search every selected F-polynomial for multiple knots.

    INPUT

    knots can be either:

        {
            "3_1": Link("3_1"),
            "4_1": Link("4_1"),
        }

    or:

        [Link("3_1"), Link("4_1")]

    By default, every possible fixed segment is tested.

    RETURNS

    {
        "by_knot": {
            knot_name: {
                "by_fixed_segment": {
                    segment: {
                        "F": ...,
                        "survivors": ...
                    }
                },
                "survivors_for_at_least_one_F": ...
            }
        },
        "common_survivors": ...
    }
    """

    def rule_key(rule):
        return tuple(
            sorted(
                (local_type, tuple(weight))
                for local_type, weight in rule.items()
            )
        )

    def compatible(rule_one, rule_two):
        common_types = set(rule_one) & set(rule_two)

        return all(
            tuple(rule_one[t]) == tuple(rule_two[t])
            for t in common_types
        )

    def merge_rules(rule_one, rule_two):
        merged = dict(rule_one)
        merged.update(rule_two)
        return merged

    def remove_duplicates(rules):
        unique = {}

        for rule in rules:
            unique[rule_key(rule)] = rule

        return list(unique.values())

    if isinstance(knots, dict):
        knot_items = list(knots.items())
    else:
        knot_items = [
            (f"knot_{i}", K)
            for i, K in enumerate(knots)
        ]

    by_knot = {}
    knot_survivor_lists = {}

    for name, K in knot_items:
        if fixed_segments is None:
            segments = range(2 * len(K.crossings))

        elif isinstance(fixed_segments, dict):
            segments = fixed_segments[name]

        else:
            segments = fixed_segments

        by_fixed_segment = {}
        all_survivors = []

        for segment in segments:
            result = search_specializations(
                K,
                fixed_segment=segment,
                name=f"{name}_segment_{segment}",
                **search_options,
            )

            survivors = result["survivors"]

            by_fixed_segment[segment] = {
                "F": f_polynomial(K, segment),
                "survivors": survivors,
                "search_result": result,
            }

            all_survivors.extend(survivors)

        all_survivors = remove_duplicates(all_survivors)

        by_knot[name] = {
            "by_fixed_segment": by_fixed_segment,
            "survivors_for_at_least_one_F": all_survivors,
        }

        knot_survivor_lists[name] = all_survivors

    # Build rules that are mutually compatible across every knot.
    common_rules = [{}]

    for name, _ in knot_items:
        new_common_rules = []

        for current_rule in common_rules:
            for knot_rule in knot_survivor_lists[name]:
                if compatible(current_rule, knot_rule):
                    new_common_rules.append(
                        merge_rules(current_rule, knot_rule)
                    )

        common_rules = remove_duplicates(new_common_rules)

        if not common_rules:
            break

    return {
        "by_knot": by_knot,
        "common_survivors": common_rules,
    }


def all_constructions(
    K,
    fixed_segment=0,
    field=QQ,
    include_representation=True,
):
    """Return the main constructions in one dictionary."""
    state_data = _state_data(K, fixed_segment)
    graph = clock_move_graph(K, fixed_segment)
    state_poset = poset(K, fixed_segment)
    data = {
        **state_data,
        "lattice": graph,
        "poset": state_poset,
        "digraph": knot_digraph(K),
        "quiver": knot_quiver(K),
        "segment_crossing_types": segment_crossing_types(K),
        "segment_types": segment_types(K),
        "dimension_vectors": dimension_vectors(K, fixed_segment),
        "F": f_polynomial(K, fixed_segment),
        "alexander_specialization": alexander_specialization(K, fixed_segment),
    }

    if include_representation:
        module, representation_data = representation(
            K,
            fixed_segment,
            field=field,
            return_data=True,
        )
        data["representation"] = module
        data["representation_data"] = representation_data

    return data


# ---------------------------------------------------------------------------
# Experimental Functions
# ---------------------------------------------------------------------------


def _segment_f_lattice_data(K, segments):
    """
    Return the F-polynomial and lattice for the given fixed segments.
    """
    return {
        int(segment): {
            "F": f_polynomial(K, int(segment)),
            "lattice": lattice(K, int(segment)),
        }
        for segment in dict.fromkeys(segments)
    }


def smooth_crossing(K, crossing_index):
    """Return an oriented smoothing and the labels of its two joined segments."""
    smoothed, segments, _ = oriented_smoothing(K, crossing_index)
    return smoothed, list(segments)


def crossing_f_lattice_data(K):
    """
    For each crossing, return:

        - F-polynomials and lattices for its four incident segments;
        - the same data after switching the crossing;
        - the same data for the two segments created by its oriented
          smoothing.

    OUTPUT STRUCTURE

        result[crossing_index] = {
            "crossing_label": ...,
            "sign": ...,

            "original": {
                segment: {
                    "F": ...,
                    "lattice": ...
                }
            },

            "sign_change": {
                "knot": ...,
                "sign": ...,
                "segments": {
                    segment: {
                        "F": ...,
                        "lattice": ...
                    }
                }
            },

            "smoothing": {
                "knot": ...,
                "segments": {
                    segment: {
                        "F": ...,
                        "lattice": ...
                    }
                }
            }
        }
    """
    result = {}

    for crossing_index, crossing in enumerate(K.crossings):

        # ---------------------------------------------------------------
        # Original crossing
        # ---------------------------------------------------------------

        original_segments = list(crossing.strand_labels)

        # ---------------------------------------------------------------
        # Crossing change
        # ---------------------------------------------------------------

        changed = change_crossing(K, crossing_index)
        changed_crossing = changed.crossings[crossing_index]
        changed_segments = list(changed_crossing.strand_labels)

        # ---------------------------------------------------------------
        # Oriented smoothing
        # ---------------------------------------------------------------

        smoothed, smoothed_segments = smooth_crossing(
            K,
            crossing_index,
        )

        result[crossing_index] = {
            "crossing_label": crossing.label,
            "sign": int(crossing.sign),

            "original": _segment_f_lattice_data(
                K,
                original_segments,
            ),

            "sign_change": {
                "knot": changed,
                "sign": int(changed_crossing.sign),
                "segments": _segment_f_lattice_data(
                    changed,
                    changed_segments,
                ),
            },

            "smoothing": {
                "knot": smoothed,
                "segments": _segment_f_lattice_data(
                    smoothed,
                    smoothed_segments,
                ),
            },
        }

    return result
