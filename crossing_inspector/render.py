"""Matplotlib renderers used by the notebook crossing inspector."""

from __future__ import annotations

from collections import defaultdict
from typing import Any


def _edge_triples(lattice: Any):
    try:
        edges = lattice.edges(sort=False)
    except TypeError:
        edges = lattice.edges()

    triples = []
    for edge in edges:
        if len(edge) >= 3:
            source, target, label = edge[:3]
        else:
            source, target = edge[:2]
            label = lattice.edge_label(source, target)
        triples.append((source, target, label))
    return triples


def _vertices(lattice: Any):
    try:
        return list(lattice.vertices(sort=False))
    except TypeError:
        return list(lattice.vertices())


def layered_positions(lattice: Any):
    """Place a finite acyclic lattice in centered horizontal levels."""
    vertices = _vertices(lattice)
    if not vertices:
        return {}

    try:
        levels = [list(level) for level in lattice.level_sets()]
    except Exception:
        # Conservative fallback: assign levels by longest-path relaxation.
        incoming = defaultdict(list)
        outgoing = defaultdict(list)
        for source, target, _ in _edge_triples(lattice):
            outgoing[source].append(target)
            incoming[target].append(source)

        roots = [vertex for vertex in vertices if not incoming[vertex]] or [vertices[0]]
        level_of = {vertex: 0 for vertex in roots}
        changed = True
        for _ in range(len(vertices)):
            if not changed:
                break
            changed = False
            for source, targets in outgoing.items():
                source_level = level_of.get(source, 0)
                for target in targets:
                    candidate = source_level + 1
                    if candidate > level_of.get(target, -1):
                        level_of[target] = candidate
                        changed = True

        grouped = defaultdict(list)
        for vertex in vertices:
            grouped[level_of.get(vertex, 0)].append(vertex)
        levels = [grouped[level] for level in sorted(grouped)]

    positions = {}
    for y, level in enumerate(levels):
        count = len(level)
        for index, vertex in enumerate(level):
            positions[vertex] = (index - (count - 1) / 2.0, float(y))
    return positions


def lattice_figure(
    lattice: Any,
    selected_segment: int,
    *,
    show_edge_labels: bool = True,
    show_state_labels: bool = False,
):
    """Return a readable layered Matplotlib figure for a Sage DiGraph."""
    import matplotlib.pyplot as plt
    import networkx as nx

    positions = layered_positions(lattice)
    triples = _edge_triples(lattice)
    graph = nx.DiGraph()
    graph.add_nodes_from(positions)
    graph.add_edges_from((source, target) for source, target, _ in triples)

    node_count = len(positions)
    width = max(6.0, min(14.0, 4.0 + 0.18 * node_count))
    height = max(4.5, min(12.0, 3.0 + 0.55 * max(1, len(set(y for _, y in positions.values())))))
    figure, axis = plt.subplots(figsize=(width, height))

    selected_edges = [
        (source, target)
        for source, target, label in triples
        if int(label) == int(selected_segment)
    ]
    ordinary_edges = [
        (source, target)
        for source, target, label in triples
        if int(label) != int(selected_segment)
    ]

    node_size = 500 if node_count <= 30 else max(80, 500 - 6 * (node_count - 30))
    nx.draw_networkx_nodes(
        graph,
        positions,
        ax=axis,
        node_size=node_size,
        node_color="#e8eef7",
        edgecolors="#334155",
        linewidths=0.8,
    )
    nx.draw_networkx_edges(
        graph,
        positions,
        ax=axis,
        edgelist=ordinary_edges,
        edge_color="#94a3b8",
        arrows=True,
        arrowsize=12,
        width=1.0,
        connectionstyle="arc3,rad=0.02",
    )
    nx.draw_networkx_edges(
        graph,
        positions,
        ax=axis,
        edgelist=selected_edges,
        edge_color="#dc2626",
        arrows=True,
        arrowsize=15,
        width=2.8,
        connectionstyle="arc3,rad=0.02",
    )

    if show_state_labels:
        nx.draw_networkx_labels(graph, positions, ax=axis, font_size=8)

    if show_edge_labels and len(triples) <= 100:
        edge_labels = {(source, target): str(label) for source, target, label in triples}
        nx.draw_networkx_edge_labels(
            graph,
            positions,
            edge_labels=edge_labels,
            ax=axis,
            font_size=7,
            rotate=False,
            label_pos=0.55,
        )

    axis.set_title(
        f"Kauffman-state lattice — edges labeled {selected_segment} highlighted",
        fontsize=11,
    )
    axis.margins(0.12)
    axis.axis("off")
    figure.tight_layout()
    return figure


def crossing_figure(diagram: Any, selected_segment: int):
    """Render a local crossing or smoothing schematic with segment labels."""
    import matplotlib.pyplot as plt
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch

    figure, axis = plt.subplots(figsize=(4.2, 3.6))
    axis.set_aspect("equal")
    axis.axis("off")

    endpoint_positions = {
        0: (-1.0, 1.0),
        1: (1.0, 1.0),
        2: (1.0, -1.0),
        3: (-1.0, -1.0),
    }

    if diagram.variant == "smoothing":
        for pair, new_segment in zip(diagram.smoothing_pairs, diagram.pair_segments):
            first, second = pair
            p0 = endpoint_positions[first]
            p1 = endpoint_positions[second]
            control = (0.0, 0.0)
            path = Path([p0, control, p1], [Path.MOVETO, Path.CURVE3, Path.CURVE3])
            highlighted = int(new_segment) == int(selected_segment)
            patch = PathPatch(
                path,
                fill=False,
                linewidth=4.0 if highlighted else 2.0,
                edgecolor="#dc2626" if highlighted else "#475569",
            )
            axis.add_patch(patch)
            midpoint = ((p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0)
            axis.text(midpoint[0], midpoint[1], f"  {new_segment}", fontsize=10)

        for position, point in endpoint_positions.items():
            original_label = diagram.position_segments[position] if position < len(diagram.position_segments) else "?"
            axis.scatter(*point, s=35, color="#64748b")
            axis.text(point[0] * 1.15, point[1] * 1.15, f"p{position}: {original_label}", ha="center", fontsize=9)

        axis.set_title("Oriented smoothing\nnew segment labels on the arcs", fontsize=11)
    else:
        segments = diagram.position_segments or diagram.segments
        # Positions 0--2 and 1--3 are displayed as the two local strands.
        axis.plot([-1, 1], [1, -1], linewidth=3.0, color="#475569", zorder=1)
        axis.plot([-1, 1], [-1, 1], linewidth=6.0, color="white", zorder=2)
        axis.plot([-1, 1], [-1, 1], linewidth=3.0, color="#0f172a", zorder=3)

        for position, point in endpoint_positions.items():
            label = segments[position] if position < len(segments) else "?"
            highlighted = int(label) == int(selected_segment) if label != "?" else False
            axis.scatter(
                *point,
                s=95 if highlighted else 45,
                color="#dc2626" if highlighted else "#64748b",
                zorder=4,
            )
            axis.text(
                point[0] * 1.16,
                point[1] * 1.16,
                f"p{position}: {label}",
                ha="center",
                fontsize=10,
                fontweight="bold" if highlighted else "normal",
            )

        variant_title = "Original crossing" if diagram.variant == "original" else "Crossing sign changed"
        axis.set_title(f"{variant_title} — sign {diagram.sign:+d}\nselected segment {selected_segment}", fontsize=11)

    axis.set_xlim(-1.5, 1.5)
    axis.set_ylim(-1.45, 1.45)
    figure.tight_layout()
    return figure
