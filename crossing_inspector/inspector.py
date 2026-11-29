"""Minimal Jupyter crossing inspector for the knot/quiver pipeline."""

from __future__ import annotations

import html
from collections.abc import Mapping
from typing import Any

from .model import CrossingDataStore
from .render import crossing_figure, lattice_figure


_VARIANT_LABELS = {
    "Original": "original",
    "Sign change": "sign_change",
    "Smoothing": "smoothing",
}


def _count_terms(polynomial: Any) -> int | None:
    dictionary = getattr(polynomial, "dict", None)
    if callable(dictionary):
        try:
            return len(dictionary())
        except Exception:
            return None
    return None


def _graph_size(lattice: Any):
    for vertex_method in ("num_verts", "order"):
        method = getattr(lattice, vertex_method, None)
        if callable(method):
            try:
                vertices = int(method())
                break
            except Exception:
                pass
    else:
        try:
            vertices = len(lattice.vertices())
        except Exception:
            vertices = None

    for edge_method in ("num_edges", "size"):
        method = getattr(lattice, edge_method, None)
        if callable(method):
            try:
                edges = int(method())
                break
            except Exception:
                pass
    else:
        try:
            edges = len(lattice.edges())
        except Exception:
            edges = None

    return vertices, edges


class CrossingInspector:
    """A small linked panel for crossings, variants, segments, and lattices."""

    def __init__(self, knot: Any, pipeline: Any = None):
        self.knot = knot
        self.data = CrossingDataStore(knot, pipeline)
        self.pipeline = self.data.pipeline
        self._updating = False

        self._widgets, self._display, self._clear_output = self._load_notebook_tools()
        self._build_widgets()
        self._connect_events()
        self._update_segment_options(render=False)
        self.render()

    @staticmethod
    def _load_notebook_tools():
        try:
            import ipywidgets as widgets
            from IPython.display import clear_output, display
        except ImportError as error:
            raise ImportError(
                "CrossingInspector requires ipywidgets and IPython. In the Sage "
                "environment, install with `sage -pip install ipywidgets` and "
                "run it from a Jupyter notebook."
            ) from error
        return widgets, display, clear_output

    def _build_widgets(self):
        widgets = self._widgets

        crossing_options = []
        for index, crossing in enumerate(self.knot.crossings):
            segments = ", ".join(str(int(x)) for x in crossing.strand_labels)
            crossing_options.append(
                (f"{index}: label {crossing.label}, sign {int(crossing.sign):+d}, segments [{segments}]", index)
            )

        self.crossing = widgets.Dropdown(
            options=crossing_options,
            value=0,
            description="Crossing",
            layout=widgets.Layout(width="520px"),
            style={"description_width": "80px"},
        )
        self.variant = widgets.ToggleButtons(
            options=[(label, value) for label, value in _VARIANT_LABELS.items()],
            value="original",
            description="View",
            style={"description_width": "80px"},
        )
        self.segment = widgets.Dropdown(
            options=[],
            description="Segment",
            layout=widgets.Layout(width="240px"),
            style={"description_width": "80px"},
        )
        self.edge_labels = widgets.Checkbox(value=True, description="edge labels")
        self.state_labels = widgets.Checkbox(value=False, description="state labels")
        self.refresh_button = widgets.Button(description="Refresh", icon="refresh")
        self.clear_button = widgets.Button(description="Clear inspector cache", icon="trash")

        self.summary = widgets.HTML()
        self.polynomial = widgets.HTML(
            layout=widgets.Layout(
                width="100%",
                max_height="180px",
                overflow="auto",
                border="1px solid #d1d5db",
                padding="8px",
            )
        )

        self.diagram_output = widgets.Output(
            layout=widgets.Layout(width="49%", min_height="330px", border="1px solid #e5e7eb")
        )
        self.local_output = widgets.Output(
            layout=widgets.Layout(width="49%", min_height="330px", border="1px solid #e5e7eb")
        )
        self.lattice_output = widgets.Output(
            layout=widgets.Layout(width="100%", min_height="450px", border="1px solid #e5e7eb")
        )
        self.error_output = widgets.Output()

        controls_one = widgets.HBox([self.crossing, self.variant])
        controls_two = widgets.HBox(
            [self.segment, self.edge_labels, self.state_labels, self.refresh_button, self.clear_button]
        )
        diagrams = widgets.HBox([self.diagram_output, self.local_output])

        self.widget = widgets.VBox(
            [
                widgets.HTML("<h3 style='margin-bottom:4px'>Crossing inspector</h3>"),
                controls_one,
                controls_two,
                self.summary,
                self.error_output,
                diagrams,
                widgets.HTML("<h4 style='margin:12px 0 4px'>F-polynomial</h4>"),
                self.polynomial,
                widgets.HTML("<h4 style='margin:12px 0 4px'>Kauffman-state lattice</h4>"),
                self.lattice_output,
            ],
            layout=widgets.Layout(width="100%"),
        )

    def _connect_events(self):
        self.crossing.observe(self._crossing_changed, names="value")
        self.variant.observe(self._variant_changed, names="value")
        self.segment.observe(self._selection_changed, names="value")
        self.edge_labels.observe(self._selection_changed, names="value")
        self.state_labels.observe(self._selection_changed, names="value")
        self.refresh_button.on_click(lambda _: self.render())
        self.clear_button.on_click(self._clear_cache)

    def _clear_cache(self, _):
        self.data.clear()
        clear_pipeline = self.pipeline.get("clear_cache") if isinstance(self.pipeline, Mapping) else getattr(self.pipeline, "clear_cache", None)
        if callable(clear_pipeline):
            clear_pipeline()
        self.render()

    def _crossing_changed(self, change):
        if self._updating:
            return
        self._update_segment_options(render=True)

    def _variant_changed(self, change):
        if self._updating:
            return
        self._update_segment_options(render=True)

    def _selection_changed(self, change):
        if not self._updating:
            self.render()

    def _update_segment_options(self, *, render: bool):
        self._updating = True
        try:
            diagram = self.data.variant(self.crossing.value, self.variant.value)
            previous = self.segment.value
            options = [(f"segment {segment}", segment) for segment in diagram.segments]
            self.segment.options = options
            available = [value for _, value in options]
            self.segment.value = previous if previous in available else (available[0] if available else None)
        finally:
            self._updating = False

        if render:
            self.render()

    def _show_full_diagram(self, knot):
        with self.diagram_output:
            self._clear_output(wait=True)
            self._display(self._widgets.HTML("<b>Full diagram</b>"))
            try:
                sage_link = knot.sage_link()
                graphic = sage_link.plot(figsize=5)
                self._display(graphic)
            except Exception as error:
                self._display(
                    self._widgets.HTML(
                        "<p>The Sage link plot could not be rendered. "
                        f"<code>{html.escape(str(error))}</code></p>"
                        f"<pre>{html.escape(str(knot.PD_code()))}</pre>"
                    )
                )

    def _show_local_diagram(self, diagram, segment):
        import matplotlib.pyplot as plt

        with self.local_output:
            self._clear_output(wait=True)
            self._display(self._widgets.HTML("<b>Selected local picture</b>"))
            figure = crossing_figure(diagram, segment)
            self._display(figure)
            plt.close(figure)

    def _show_lattice(self, lattice, segment):
        import matplotlib.pyplot as plt

        with self.lattice_output:
            self._clear_output(wait=True)
            figure = lattice_figure(
                lattice,
                segment,
                show_edge_labels=bool(self.edge_labels.value),
                show_state_labels=bool(self.state_labels.value),
            )
            self._display(figure)
            plt.close(figure)

    def render(self):
        if self.segment.value is None:
            return

        with self.error_output:
            self._clear_output(wait=True)

        try:
            crossing_index = int(self.crossing.value)
            variant = str(self.variant.value)
            segment = int(self.segment.value)
            diagram = self.data.variant(crossing_index, variant)
            record = self.data.record(crossing_index, variant, segment)
            polynomial = record["F"]
            lattice = record["lattice"]

            term_count = _count_terms(polynomial)
            vertex_count, edge_count = _graph_size(lattice)
            sign_text = "—" if diagram.sign is None else f"{diagram.sign:+d}"
            type_text = "—"
            segment_types = record.get("segment_types")
            if isinstance(segment_types, Mapping):
                type_text = str(segment_types.get(segment, "—"))

            self.summary.value = (
                "<div style='padding:7px 10px;background:#f8fafc;border:1px solid #e2e8f0'>"
                f"<b>Crossing:</b> {crossing_index} (label {html.escape(str(self.data.crossing_label(crossing_index)))})"
                f" &nbsp; <b>view:</b> {html.escape(variant)}"
                f" &nbsp; <b>sign:</b> {sign_text}"
                f" &nbsp; <b>fixed segment:</b> {segment}"
                f" &nbsp; <b>type:</b> {html.escape(type_text)}"
                f" &nbsp; <b>states:</b> {vertex_count if vertex_count is not None else '—'}"
                f" &nbsp; <b>covers:</b> {edge_count if edge_count is not None else '—'}"
                f" &nbsp; <b>F terms:</b> {term_count if term_count is not None else '—'}"
                "</div>"
            )
            self.polynomial.value = f"<pre style='white-space:pre-wrap;margin:0'>{html.escape(str(polynomial))}</pre>"

            self._show_full_diagram(diagram.knot)
            self._show_local_diagram(diagram, segment)
            self._show_lattice(lattice, segment)

        except Exception as error:
            with self.error_output:
                self._display(
                    self._widgets.HTML(
                        "<div style='color:#991b1b;background:#fef2f2;border:1px solid #fecaca;padding:8px'>"
                        f"<b>Inspector error:</b> {html.escape(type(error).__name__)}: "
                        f"{html.escape(str(error))}</div>"
                    )
                )

    def show(self):
        """Display and return the notebook widget."""
        self._display(self.widget)
        return self.widget


def inspect_crossings(knot: Any, pipeline: Any = None) -> CrossingInspector:
    """Display the diagram inspector, using the simple module by default.

    Pass a module or a mapping of functions to substitute a custom pipeline.
    """
    inspector = CrossingInspector(knot, pipeline)
    inspector.show()
    return inspector
