"""Validation and polynomial utilities for the SageMath knot-quiver pipeline."""

from collections import Counter

from sage.all import LaurentPolynomialRing, PolynomialRing, ZZ


def _propagate_dimension_vectors(lattice, strand_count):
    """Propagate unit increments from the minimum and check path independence."""
    order = lattice.topological_sort()
    incoming = {state: [] for state in order}
    for source, target, segment in lattice.edge_iterator(labels=True):
        if segment not in range(strand_count):
            raise ValueError(f"Edge {source} -> {target} has invalid segment label {segment}")
        incoming[target].append((source, segment))

    minima = [state for state in order if not incoming[state]]
    if len(minima) != 1:
        raise ValueError(f"Expected exactly one minimal state, found {minima}")

    vectors = {minima[0]: (0,) * strand_count}
    for state in order[1:]:
        vector = None
        for parent, segment in incoming[state]:
            increments = list(vectors[parent])
            increments[segment] += 1
            candidate = tuple(increments)
            if vector is not None and candidate != vector:
                raise ValueError(f"Dimension vector depends on path at state {state}")
            vector = candidate
        vectors[state] = vector
    return vectors


def validate_lattice(lattice, strand_count):
    """Return dimension vectors after checking the clock graph invariants."""
    vectors = _propagate_dimension_vectors(lattice, strand_count)
    maxima = [state for state in vectors if lattice.out_degree(state) == 0]
    if len(maxima) != 1:
        raise ValueError(f"Expected exactly one maximal state, found {maxima}")
    if len(set(vectors.values())) != len(vectors):
        raise ValueError("Different states produced the same dimension vector")
    return vectors


def _f_polynomial_from_vectors(vectors, strand_count):
    names = tuple(f"y{segment}" for segment in range(strand_count))
    ring = PolynomialRing(ZZ, strand_count, names=names)
    return ring(dict(Counter(vectors.values())))


def f_polynomial_from_lattice(lattice, strand_count):
    """Validate the clock graph and return its F-polynomial and state vectors."""
    vectors = validate_lattice(lattice, strand_count)
    return _f_polynomial_from_vectors(vectors, strand_count), vectors


def validate_maximal_dimension(
    lattice,
    spaces,
    dimension_vectors=None
):
    """Check the maximal state against the dimensions of the representation."""
    strand_count = len(spaces)

    expected_vertices = set(range(strand_count))

    if set(spaces) != expected_vertices:
        raise ValueError(
            "This validator assumes segment labels are "
            f"0, ..., {strand_count - 1}.\n"
            f"Actual labels: {sorted(spaces)}"
        )

    if dimension_vectors is None:
        dimension_vectors = validate_lattice(
            lattice,
            strand_count
        )

    max_states = [
        state
        for state in lattice.vertices(sort=False)
        if lattice.out_degree(state) == 0
    ]

    if len(max_states) != 1:
        raise ValueError(
            f"Expected one maximal state, found {max_states}"
        )

    max_state = max_states[0]

    lattice_dimension = dimension_vectors[max_state]

    representation_dimension = tuple(
        spaces[strand].dimension()
        for strand in range(strand_count)
    )

    if lattice_dimension != representation_dimension:
        differences = {
            strand: {
                "lattice": lattice_dimension[strand],
                "representation": representation_dimension[strand]
            }
            for strand in range(strand_count)
            if lattice_dimension[strand]
            != representation_dimension[strand]
        }

        raise ValueError(
            "The maximal lattice dimension vector does not match "
            "the representation.\n"
            f"Differences: {differences}"
        )

    return True


def validate_sage_map_shapes(spaces, maps):
    """Check the dimensions of the Sage matrices for each arrow."""
    errors = []

    for (source, target, label), A in maps.items():
        expected_rows = spaces[source].dimension()
        expected_cols = spaces[target].dimension()

        actual_rows = A.nrows()
        actual_cols = A.ncols()

        if (
            actual_rows != expected_rows
            or actual_cols != expected_cols
        ):
            errors.append({
                "arrow": (source, target, label),
                "expected": (expected_rows, expected_cols),
                "actual": (actual_rows, actual_cols)
            })

    if errors:
        raise ValueError(
            "Invalid Sage arrow-matrix dimensions:\n"
            + "\n".join(str(error) for error in errors)
        )

    return True


def alexander_specialization(F, segment_types):
    """Substitute the Alexander weights using one crossing type per segment."""
    L = LaurentPolynomialRing(ZZ, "t")
    t = L.gen()

    weights = {
        "UO": -t,
        "OU": -t**(-1),
        "same": L(-1),
        "UU": L(-1),
        "OO": L(-1),
    }

    number_of_variables = F.parent().ngens()

    if set(segment_types) != set(range(number_of_variables)):
        raise ValueError(
            "segment_types must contain exactly one entry for every "
            f"segment 0, ..., {number_of_variables - 1}"
        )

    result = L.zero()

    for exponent_vector, coefficient in F.dict().items():
        term = L(coefficient)

        for strand, exponent in enumerate(exponent_vector):
            segment_type = segment_types[strand]

            if segment_type not in weights:
                raise ValueError(
                    f"Invalid type {segment_type!r} for segment {strand}"
                )

            term *= weights[segment_type]**exponent

        result += term

    return result


def normalize_laurent_polynomial(poly):
    """
    Normalize up to multiplication by +/- t^m.

    The smallest exponent becomes zero and the resulting constant
    coefficient is positive.
    """
    if poly == 0:
        return poly

    t = poly.parent().gen()

    def exponent_as_integer(exponent):
        if isinstance(exponent, (tuple, list)):
            return int(exponent[0])

        return int(exponent)

    minimum_exponent = min(
        exponent_as_integer(exponent)
        for exponent in poly.dict()
    )

    normalized = poly * t**(-minimum_exponent)

    if normalized[0] < 0:
        normalized = -normalized

    return normalized


def validate_alexander_polynomial(K, F, segment_types):
    """Compare the specialization with SnapPy up to sign and a power of t."""
    from snappy import Link

    specialized = alexander_specialization(
        F,
        segment_types
    )

    L = specialized.parent()
    expected = L(Link(K.PD_code()).alexander_polynomial())

    normalized_specialized = normalize_laurent_polynomial(
        specialized
    )

    normalized_expected = normalize_laurent_polynomial(
        expected
    )

    if normalized_specialized != normalized_expected:
        raise ValueError(
            "Alexander specialization failed.\n"
            f"Specialized F: {specialized}\n"
            f"Expected:      {expected}\n"
            f"Normalized specialized F: {normalized_specialized}\n"
            f"Normalized expected:      {normalized_expected}"
        )

    return specialized


def is_directed_cycle(labels, arrow_information):
    if not labels:
        return False

    for index in range(len(labels)):
        current_label = labels[index]
        next_label = labels[(index + 1) % len(labels)]

        current_target = arrow_information[current_label]["target"]
        next_source = arrow_information[next_label]["source"]

        if current_target != next_source:
            return False

    return True


def orient_cycle(labels, arrow_information):
    labels = list(labels)

    if is_directed_cycle(labels, arrow_information):
        return labels

    reversed_labels = list(reversed(labels))

    if is_directed_cycle(reversed_labels, arrow_information):
        return reversed_labels

    raise ValueError(
        f"Could not orient the following arrows as a directed cycle: "
        f"{labels}"
    )


def build_region_cycles(
    K,
    corner_to_arrow,
    arrow_information
):
    region_cycles = {}
    arrow_to_region = {}

    for region_index, face in enumerate(K.faces()):
        labels = []

        for corner in face:
            key = (
                corner.crossing.label,
                corner.strand_index
            )

            if key not in corner_to_arrow:
                raise ValueError(
                    f"No arrow stored for face corner {key}"
                )

            labels.append(corner_to_arrow[key])

        labels = orient_cycle(
            labels,
            arrow_information
        )

        region_cycles[region_index] = labels

        for label in labels:
            if label in arrow_to_region:
                raise ValueError(
                    f"Arrow {label} appeared in multiple regions."
                )

            arrow_to_region[label] = region_index

    return region_cycles, arrow_to_region


def derivative_path(cycle, arrow_label):
    """
    Remove arrow_label from a cyclic path and begin immediately after it.
    """
    position = cycle.index(arrow_label)

    return (
        cycle[position + 1:]
        + cycle[:position]
    )


def sage_path_matrix(path, maps, arrow_information):
    """
    Compose Sage row-vector matrices in path order.
    """
    if not path:
        raise ValueError("Unexpected empty derivative path.")

    first_key = arrow_information[path[0]]["key"]
    result = maps[first_key]

    for label in path[1:]:
        key = arrow_information[label]["key"]
        result = result * maps[key]

    return result


def validate_jacobian_relations(
    maps,
    crossing_cycles,
    region_cycles,
    arrow_to_region,
    arrow_information
):
    """
    For every arrow alpha, verify that the path around its crossing
    equals the path around its region.

    This checks the cyclic derivative relation d_alpha(W) = 0.
    """
    failures = []

    for label, information in arrow_information.items():
        crossing = information["crossing"]
        region = arrow_to_region[label]

        crossing_path = derivative_path(
            crossing_cycles[crossing],
            label
        )

        region_path = derivative_path(
            region_cycles[region],
            label
        )

        crossing_matrix = sage_path_matrix(
            crossing_path,
            maps,
            arrow_information
        )

        region_matrix = sage_path_matrix(
            region_path,
            maps,
            arrow_information
        )

        if crossing_matrix != region_matrix:
            failures.append({
                "arrow": label,
                "crossing": crossing,
                "region": region,
                "crossing_path": crossing_path,
                "region_path": region_path,
                "crossing_matrix": crossing_matrix,
                "region_matrix": region_matrix
            })

    if failures:
        first = failures[0]

        raise ValueError(
            f"{len(failures)} Jacobian relations failed.\n"
            f"First failure:\n"
            f"Arrow: {first['arrow']}\n"
            f"Crossing: {first['crossing']}\n"
            f"Region: {first['region']}\n"
            f"Crossing path: {first['crossing_path']}\n"
            f"Region path: {first['region_path']}\n"
            f"Crossing matrix:\n{first['crossing_matrix']}\n"
            f"Region matrix:\n{first['region_matrix']}"
        )

    return True



def segment_crossing_types(K):
    """Return endpoint crossing data using the core implementation."""
    from simple import segment_crossing_types as classify

    return classify(K)


def segment_specialization_types(K, types):
    """Collapse same-type endpoints into the legacy 'same' category."""

    return {
        segment: (
            "UO" if data["from"] == -1 and data["to"] == 1
            else "OU" if data["from"] == 1 and data["to"] == -1
            else "same"
        )
        for segment, data in types.items()
    }
