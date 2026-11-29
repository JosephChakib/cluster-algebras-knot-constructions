"""Local diagram operations shared by the pipeline and notebook inspector."""


def change_crossing(knot, crossing_index):
    """Return a diagram copy with the over- and under-strands switched."""
    changed = knot.copy()
    changed.crossings[crossing_index].rotate_by_90()
    changed._rebuild()
    return changed


def oriented_smoothing(knot, crossing_index):
    """Return the smoothed diagram, new segment labels, and joined corner pairs."""
    smoothed = knot.copy()
    crossing = smoothed.crossings[crossing_index]

    # Spherogram's local numbering depends on the crossing sign.
    pairs = ((0, 1), (2, 3)) if crossing.sign == 1 else ((0, 3), (1, 2))
    surviving_endpoints = []
    for first, second in pairs:
        crossing_one, position_one = crossing.adjacent[first]
        crossing_two, position_two = crossing.adjacent[second]
        if crossing_one is crossing or crossing_two is crossing:
            raise ValueError("Cannot smooth a crossing connected directly to itself")

        crossing_one[position_one] = crossing_two[position_two]
        surviving_endpoints.append((crossing_one, position_one))

    smoothed.crossings.remove(crossing)
    smoothed._rebuild()
    segments = tuple(
        int(endpoint.strand_labels[position]) for endpoint, position in surviving_endpoints
    )
    return smoothed, segments, pairs
