"""Print the basic invariants and graph counts for the trefoil diagram."""

from spherogram import Link

from simple import alexander_specialization, clock_move_graph, f_polynomial


def main():
    knot = Link("3_1")
    graph = clock_move_graph(knot, fixed_segment=0)
    print(f"{graph.order()} Kauffman states, {graph.size()} clock moves")
    print("F-polynomial:", f_polynomial(knot))
    print("Alexander specialization:", alexander_specialization(knot))


if __name__ == "__main__":
    main()
