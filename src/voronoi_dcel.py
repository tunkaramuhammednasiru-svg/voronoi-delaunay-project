
"""
Bounded Voronoi DCEL reference implementation.

Constructs Voronoi cells by half-plane clipping and converts
the resulting polygons into a DCEL.

This is an O(n^2) reference implementation, not the
large-scale divide-and-conquer constructor.

Each face corresponds to one input site.
Each half-edge belongs to one face.
Twin half-edges represent shared cell boundaries.

Edges on the rectangular clipping window have no twin.
"""

from dataclasses import dataclass
from math import hypot


@dataclass
class VoronoiDCELVertex:
    x: float
    y: float
    incident_edge: int | None = None


@dataclass
class VoronoiDCELHalfEdge:
    origin: int
    destination: int
    face: int

    twin: int | None = None
    next: int | None = None
    prev: int | None = None


@dataclass
class VoronoiDCELFace:
    site_index: int
    edge: int | None = None


@dataclass
class VoronoiDCEL:
    vertices: list
    half_edges: list
    faces: list

    def face_vertices(self, face_index):
        """Return the vertex indices around a face boundary."""

        if not 0 <= face_index < len(self.faces):
            raise IndexError("Invalid face index.")

        start = self.faces[face_index].edge

        if start is None:
            return []

        result = []
        current = start
        visited = set()

        while current not in visited:

            visited.add(current)

            edge = self.half_edges[current]
            result.append(edge.origin)

            if edge.next is None:
                raise ValueError("Broken face cycle.")

            current = edge.next

        if current != start:
            raise ValueError("Face cycle does not close.")

        return result

    def face_sites(self):
        """Return the original site index of every face."""

        return [face.site_index for face in self.faces]

    def validate(self):
        """Check basic DCEL connectivity and twin consistency."""

        for index, edge in enumerate(self.half_edges):

            if not 0 <= edge.origin < len(self.vertices):
                raise ValueError("Invalid half-edge origin.")

            if not 0 <= edge.destination < len(self.vertices):
                raise ValueError("Invalid half-edge destination.")

            if not 0 <= edge.face < len(self.faces):
                raise ValueError("Invalid half-edge face.")

            if edge.next is None or edge.prev is None:
                raise ValueError("Missing next or previous pointer.")

            next_edge = self.half_edges[edge.next]
            prev_edge = self.half_edges[edge.prev]

            if next_edge.prev != index:
                raise ValueError("Inconsistent next/prev relationship.")

            if prev_edge.next != index:
                raise ValueError("Inconsistent prev/next relationship.")

            if edge.destination != next_edge.origin:
                raise ValueError("Face boundary is disconnected.")

            if edge.twin is not None:

                if not 0 <= edge.twin < len(self.half_edges):
                    raise ValueError("Invalid twin index.")

                twin = self.half_edges[edge.twin]

                if twin.twin != index:
                    raise ValueError("Twin relationship is not reciprocal.")

                if twin.origin != edge.destination:
                    raise ValueError("Twin origin does not match.")

                if twin.destination != edge.origin:
                    raise ValueError("Twin destination does not match.")

                if twin.face == edge.face:
                    raise ValueError("Twin edges cannot belong to the same face.")

        for face_index, face in enumerate(self.faces):

            if face.edge is None:
                continue

            if not 0 <= face.edge < len(self.half_edges):
                raise ValueError("Invalid face incident edge.")

            if self.half_edges[face.edge].face != face_index:
                raise ValueError("Face incident edge belongs to another face.")

            self.face_vertices(face_index)

        return True


def _clip_polygon(polygon, a, b, c, eps):
    """
    Clip a polygon against:

        a*x + b*y <= c

    Uses Sutherland-Hodgman polygon clipping.
    """

    if not polygon:
        return []

    output = []

    def signed_value(point):
        return a * point[0] + b * point[1] - c

    previous = polygon[-1]
    previous_value = signed_value(previous)

    for current in polygon:

        current_value = signed_value(current)

        previous_inside = previous_value <= eps
        current_inside = current_value <= eps

        if previous_inside != current_inside:

            denominator = previous_value - current_value

            if abs(denominator) > 0:

                t = previous_value / denominator

                intersection = (
                    previous[0] + t * (current[0] - previous[0]),
                    previous[1] + t * (current[1] - previous[1]),
                )

                output.append(intersection)

        if current_inside:
            output.append(current)

        previous = current
        previous_value = current_value

    return _remove_duplicate_vertices(output, eps)


def _remove_duplicate_vertices(polygon, eps):
    """Remove consecutive vertices that are numerically identical."""

    if not polygon:
        return []

    result = []

    for point in polygon:

        if not result or hypot(
            point[0] - result[-1][0],
            point[1] - result[-1][1],
        ) > eps:

            result.append(point)

    if len(result) > 1:

        if hypot(
            result[0][0] - result[-1][0],
            result[0][1] - result[-1][1],
        ) <= eps:

            result.pop()

    return result


def _signed_area(polygon):
    """Calculate signed polygon area."""

    total = 0.0

    for i in range(len(polygon)):

        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % len(polygon)]

        total += x1 * y2 - x2 * y1

    return total / 2.0


def _coordinate_key(point, tolerance):
    """
    Quantized coordinate key for matching shared endpoints.

    This is a practical floating-point matching technique,
    not an exact geometric equality predicate.
    """

    return (
        round(point[0] / tolerance),
        round(point[1] / tolerance),
    )


def construct_bounded_voronoi_dcel(
    points,
    bounds,
    tolerance=1e-9,
):
    """
    Construct a bounded Voronoi diagram and its DCEL.

    points:
        Sequence of (x, y) coordinates or objects with x and y.

    bounds:
        (xmin, ymin, xmax, ymax)

    tolerance:
        Coordinate matching tolerance.

    Returns:
        VoronoiDCEL
    """

    sites = []

    for point in points:

        if hasattr(point, "x") and hasattr(point, "y"):
            x, y = float(point.x), float(point.y)
        else:
            x, y = float(point[0]), float(point[1])

        sites.append((x, y))

    xmin, ymin, xmax, ymax = map(float, bounds)

    if not xmin < xmax or not ymin < ymax:
        raise ValueError("Invalid clipping rectangle.")

    if tolerance <= 0:
        raise ValueError("Tolerance must be positive.")

    if not sites:
        return VoronoiDCEL([], [], [])

    if len(set(sites)) != len(sites):
        raise ValueError("Duplicate sites are not supported.")

    scale = max(
        xmax - xmin,
        ymax - ymin,
        1.0,
    )

    eps = tolerance * scale

    for x, y in sites:

        if not (
            xmin - eps <= x <= xmax + eps
            and ymin - eps <= y <= ymax + eps
        ):
            raise ValueError(
                "All sites must lie inside the clipping rectangle."
            )

    # --------------------------------------------------
    # 1. Construct the clipped polygon for each site.
    # --------------------------------------------------

    cells = []

    for i, pi in enumerate(sites):

        polygon = [
            (xmin, ymin),
            (xmax, ymin),
            (xmax, ymax),
            (xmin, ymax),
        ]

        xi, yi = pi

        for j, pj in enumerate(sites):

            if i == j:
                continue

            xj, yj = pj

            # 2*(pj - pi) dot x <= |pj|^2 - |pi|^2
            a = 2.0 * (xj - xi)
            b = 2.0 * (yj - yi)

            c = (
                xj * xj + yj * yj
                - xi * xi - yi * yi
            )

            polygon = _clip_polygon(
                polygon,
                a,
                b,
                c,
                eps,
            )

            if len(polygon) < 3:
                polygon = []
                break

        # Keep all nonempty faces counterclockwise.
        if polygon and _signed_area(polygon) < 0:
            polygon.reverse()

        cells.append(polygon)

    # --------------------------------------------------
    # 2. Create unique vertices.
    # --------------------------------------------------

    vertices = []
    vertex_lookup = {}

    def get_vertex(point):

        key = _coordinate_key(point, eps)

        if key not in vertex_lookup:

            vertex_id = len(vertices)
            vertex_lookup[key] = vertex_id

            vertices.append(
                VoronoiDCELVertex(
                    x=point[0],
                    y=point[1],
                )
            )

        return vertex_lookup[key]

    # --------------------------------------------------
    # 3. Create faces and half-edge cycles.
    # --------------------------------------------------

    half_edges = []
    faces = []

    # Store directed edge lookup for twin construction.
    directed_edges = {}

    for site_index, polygon in enumerate(cells):

        face_index = len(faces)

        if len(polygon) < 3:
            faces.append(
                VoronoiDCELFace(
                    site_index=site_index,
                    edge=None,
                )
            )
            continue

        vertex_ids = [
            get_vertex(point)
            for point in polygon
        ]

        # Avoid degenerate cycles caused by quantization.
        compact = []

        for vertex_id in vertex_ids:

            if not compact or compact[-1] != vertex_id:
                compact.append(vertex_id)

        if len(compact) > 1 and compact[0] == compact[-1]:
            compact.pop()

        if len(compact) < 3:
            faces.append(
                VoronoiDCELFace(
                    site_index=site_index,
                    edge=None,
                )
            )
            continue

        if len(set(compact)) != len(compact):
            raise ValueError(
                "Coordinate tolerance collapsed a polygon."
            )

        first_edge = len(half_edges)
        count = len(compact)

        for i in range(count):

            origin = compact[i]
            destination = compact[(i + 1) % count]

            edge_index = len(half_edges)

            half_edges.append(
                VoronoiDCELHalfEdge(
                    origin=origin,
                    destination=destination,
                    face=face_index,
                    next=first_edge + (i + 1) % count,
                    prev=first_edge + (i - 1) % count,
                )
            )

            if vertices[origin].incident_edge is None:
                vertices[origin].incident_edge = edge_index

            directed_edges[(origin, destination)] = edge_index

        faces.append(
            VoronoiDCELFace(
                site_index=site_index,
                edge=first_edge,
            )
        )

    # --------------------------------------------------
    # 4. Pair opposite directed edges.
    # --------------------------------------------------

    for (origin, destination), edge_index in directed_edges.items():

        reverse_key = (destination, origin)

        reverse_index = directed_edges.get(reverse_key)

        if reverse_index is not None:

            half_edges[edge_index].twin = reverse_index

    result = VoronoiDCEL(
        vertices=vertices,
        half_edges=half_edges,
        faces=faces,
    )

    result.validate()

    return result
