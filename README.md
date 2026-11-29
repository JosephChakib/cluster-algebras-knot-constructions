# Knot quivers and Kauffman states

Compute the quiver, Kauffman states, directed clock moves, and F-polynomial of a
Spherogram diagram in SageMath. The package also provides Alexander
specialization, quiver representations, a bounded HOMFLY-PT search, and an
interactive crossing inspector.

## Companion preprint: Alex Cao and Joseph Chakib
[Local HOMFLY-PT Specializations of Quiver F-Polynomials for Two-Strand Torus Links](docs/images/cao-chakib-torus-links.pdf).

## Install

Use SageMath's Python. The examples and tests were verified with SageMath 10.9,
SnapPy 3.3.2, and Spherogram 2.4.1. From the checkout directory, run

```sh
sage -python -m pip install .
```

For the Jupyter notebooks, install the notebook dependencies and start JupyterLab.

```sh
sage -python -m pip install '.[notebooks]'
sage -python -m jupyterlab
```

Choose the SageMath kernel when opening a notebook.

The notebooks use the checkout's source when opened from `notebooks/`.
They also work from an installed copy of the project.
If you previously imported a different copy, restart the kernel before running
the notebook from the first cell.

## Quickstart

Run this in a SageMath notebook or in `sage -python`.

```python
from spherogram import Link

from simple import alexander_specialization, clock_move_graph, f_polynomial

knot = Link("3_1")
graph = clock_move_graph(knot, fixed_segment=0)

print(f"{graph.order()} Kauffman states, {graph.size()} clock moves")
print("F-polynomial:", f_polynomial(knot))
print("Alexander specialization:", alexander_specialization(knot))
```

```text
3 Kauffman states, 2 clock moves
F-polynomial: y1*y5 + y5 + 1
Alexander specialization: t^-2 - t^-1 + 1
```

![Trefoil diagram beside a three-state clock-move graph with arrows labeled 5 and 1](docs/images/trefoil-clock-moves.png)

*The trefoil at fixed segment `0`. Each arrow label gives the segment of
that clock move.*

The same example is available as `sage -python examples/trefoil.py` after
installation.

Use `Link(pd_code)` to start from a planar-diagram code instead of a knot table
name. The keyword `fixed_segment` selects the segment whose two adjacent faces
are starred. Each crossing in `knot.crossings` exposes its incident segment
labels in `crossing.strand_labels`. The graph and F-polynomial
depend on the diagram and the choice of segment. Compare Alexander
specializations up to multiplication by `±t^k`.

## Main functions

| Function | Result |
| --- | --- |
| `simple.kauffman_states(knot, fixed_segment=0)` | Marker placements in graph vertex order. Each placement maps a crossing label to a local corner index. |
| `simple.clock_move_graph(knot, fixed_segment=0)` | A Sage directed graph with clock moves labeled by the segment that changes. |
| `simple.poset(knot, fixed_segment=0)` | The Sage poset defined by the directed clock moves. |
| `simple.dimension_vectors(knot, fixed_segment=0)` | A dictionary from graph vertex to a tuple of segment coordinates. |
| `simple.f_polynomial(knot, fixed_segment=0)` | The F-polynomial in variables indexed by segment label. |
| `simple.alexander_specialization(knot, fixed_segment=0)` | The Laurent polynomial obtained by applying the Alexander weights to the F-polynomial. |
| `simple.knot_quiver(knot)` | The Sage cluster quiver from the skew-symmetric adjacency matrix. |
| `simple.quiver_representation(knot, fixed_segment=0)` | The representation of the directed crossing quiver, with a separate arrow for each crossing corner. |
| `homfly.homfly_polynomial(knot)` | Sage's reference HOMFLY-PT polynomial in the default `(a, q)` normalization. |

`lattice()`, `representation()`, and `homflypt()` remain available for older
code. Treat cached graphs, matchings, and dimension-vector dictionaries as
read-only. Copy a graph before editing it. Use `simple.clear_cache()` to clear
the pipeline cache in a long-running session.

Use `simple.all_constructions(knot, fixed_segment=1, include_representation=False)`
to collect the core objects in one dictionary. For direct work with the cluster
quiver's path algebra, unpack
`digraph, paths, algebra, generators = simple.path_algebra(knot)`.

### Validate a computation

```python
import helper
import simple

segment = 0
graph = simple.clock_move_graph(knot, fixed_segment=segment)
vectors = helper.validate_lattice(graph, 2 * len(knot.crossings))
F = simple.f_polynomial(knot, fixed_segment=segment)
helper.validate_alexander_polynomial(knot, F, simple.segment_types(knot))

module, data = simple.quiver_representation(knot, fixed_segment=segment, return_data=True)
helper.validate_sage_map_shapes(data["spaces"], data["maps"])
helper.validate_maximal_dimension(graph, data["spaces"], vectors)
```

### Inspect a crossing

In a SageMath notebook, use the inspector to compare the original
diagram, a crossing change, and the oriented smoothing. Select an incident
segment to see its clock-move graph and F-polynomial.

```python
import simple
from crossing_inspector import inspect_crossings

inspector = inspect_crossings(knot, pipeline=simple)
```

![Three views of trefoil crossing 0 showing the original crossing, the switched crossing, and the oriented smoothing](docs/images/trefoil-crossing-variants.png)

*The inspector's local view of trefoil crossing `0`. Red marks the selected
segment in each diagram.*

### Run a bounded HOMFLY-PT search

```python
from simple import search_specializations

result = search_specializations(knot, name="trefoil", exponent_values=range(-1, 2))
print(result["tested"], len(result["survivors"]))  # 324 0
```

This tests local monomial weights with both exponents in `{-1, 0, 1}` on
the trefoil at fixed segment 0. An empty survivor list applies to the tested
diagram, segment, weight family, and exponent bounds.

## Notebooks

- [Kauffman states and F-polynomials](notebooks/01-kauffman-states-and-f-polynomials.ipynb) introduces the pipeline on the trefoil and figure-eight.
- [Crossing changes and smoothing](notebooks/02-crossing-changes-and-smoothing.ipynb) runs the inspector and compares the three diagram variants.

## References

The project is inspired by the series by Véronique Bazier-Matte and Ralf
Schiffler. The first paper gives the knot-quiver construction and the
F-polynomial specialization to the Alexander polynomial. The sequels study
the knot cluster and the posets of Kauffman states.

1. *Knot theory and cluster algebras*. Advances in Mathematics 408, Part B
   (2022), 108609. [DOI](https://doi.org/10.1016/j.aim.2022.108609)
2. *Knot theory and cluster algebras II: The knot cluster* (2024).
   [arXiv:2405.16592](https://arxiv.org/abs/2405.16592)
3. *Knot theory and cluster algebra III: Posets* (2024).
   [arXiv:2409.11287](https://arxiv.org/abs/2409.11287)

## Development and scope

Run the test suite from the checkout directory.

```sh
sage -python -m pip install -e '.[dev]'
sage -python -m pytest
```

The reference tests cover named knot diagrams and local crossing variants. The
pipeline assumes segment labels supplied by Spherogram and diagrams with at
least one crossing. Clock-graph construction compares pairs of enumerated
states, so large state spaces can be expensive. Repeated incidences of a face
at one crossing can lose corner information in the simple matching graph.
The oriented smoothing helper requires each half-edge at the selected crossing
to connect to a different crossing.
