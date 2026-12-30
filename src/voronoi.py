
"""
Construct a Voronoi diagram from a Delaunay triangulation.

The output consists of:
    - Voronoi vertices (triangle circumcentres)
    - finite Voronoi edges (between circumcentres)
    - unbounded Voronoi rays (dual to hull edges)

Input:
    points: Point objects or (x, y) coordinate pairs
    delaunay_result: result from divide_conquer_delaunay()

All indices refer to the original input point sequence.
"""

from dataclasses import dataclass
from math import hypot
from typing import Optional


class _DisjointSet:
    """Disjoint Set Union for merging coincident Voronoi vertices."""

    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x):
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, a, b):
        a = self.find(a)
        b = self.find(b)

        if a == b:
            return

        if self.rank[a] < self.rank[b]:
            a, b = b, a

        self.parent[b] = a

        if self.rank[a] == self.rank[b]:
            self.rank[a] += 1


def _centres_coincide(a, b, scale, relative_tolerance=1e-10):
    """
    Approximate equality of two circumcentres.

    The tolerance scales with the input coordinate range.
    This is not an exact cocircularity test.
    """
    tolerance = relative_tolerance * max(scale, 1.0)

    return (
        abs(a.x - b.x) <= tolerance
        and abs(a.y - b.y) <= tolerance
    )



@dataclass(frozen=True)
class VoronoiVertex:
    id: int
    x: float
    y: float
    triangle: tuple[int, int, int]


@dataclass(frozen=True)
class VoronoiSegment:
    start: int
    end: int
    delaunay_edge: tuple[int, int]


@dataclass(frozen=True)
class VoronoiRay:
    origin: int
    direction: tuple[float, float]
    delaunay_edge: tuple[int, int]


@dataclass
class VoronoiResult:
    vertices: list[VoronoiVertex]
    segments: list[VoronoiSegment]
    rays: list[VoronoiRay]


def _coordinates(point):
    """Extract finite x and y coordinates."""

    if hasattr(point, "x") and hasattr(point, "y"):
        x, y = point.x, point.y
    else:
        x, y = point[0], point[1]

    x = float(x)
    y = float(y)

    if not (float("-inf") < x < float("inf")):
        raise ValueError("Point x-coordinate must be finite.")

    if not (float("-inf") < y < float("inf")):
        raise ValueError("Point y-coordinate must be finite.")

    return x, y


def _orientation(a, b, c):
    """Signed orientation determinant."""

    return (
        (b[0] - a[0]) * (c[1] - a[1])
        - (b[1] - a[1]) * (c[0] - a[0])
    )


def circumcenter(a, b, c):
    """
    Compute the circumcentre of three non-collinear points.

    Returns:
        (x, y)

    Raises:
        ValueError for collinear or numerically singular input.
    """

    ax, ay = a
    bx, by = b
    cx, cy = c

    determinant = 2.0 * (
        ax * (by - cy)
        + bx * (cy - ay)
        + cx * (ay - by)
    )

    if determinant == 0.0:
        raise ValueError(
            "Cannot calculate circumcentre of collinear points."
        )

    a2 = ax * ax + ay * ay
    b2 = bx * bx + by * by
    c2 = cx * cx + cy * cy

    ux = (
        a2 * (by - cy)
        + b2 * (cy - ay)
        + c2 * (ay - by)
    ) / determinant

    uy = (
        a2 * (cx - bx)
        + b2 * (ax - cx)
        + c2 * (bx - ax)
    ) / determinant

    return ux, uy


def _triangle_edges(triangle):
    """Return the three directed edges of a CCW triangle."""

    a, b, c = triangle

    return (
        (a, b),
        (b, c),
        (c, a),
    )



def construct_voronoi(points, delaunay_result):
    """
    Construct a canonicalized geometric Voronoi dual.

    Adjacent Delaunay triangles with approximately equal
    circumcentres are merged into one Voronoi vertex.

    The tolerance-based merging is intended for ordinary
    floating-point data and is not an exact predicate.
    """

    coordinates = [
        _coordinates(point)
        for point in points
    ]

    triangles = list(delaunay_result.triangles)

    delaunay_edges = {
        tuple(sorted(edge))
        for edge in delaunay_result.edges
    }

    if len(set(coordinates)) != len(coordinates):
        raise ValueError(
            "Duplicate sites must be removed or handled before "
            "Voronoi construction."
        )

    # --------------------------------------------------
    # 1. Calculate one circumcentre per Delaunay triangle.
    # --------------------------------------------------

    raw_vertices = []
    center_by_triangle = {}

    for triangle in triangles:

        if len(triangle) != 3:
            raise ValueError("Every triangle must have 3 vertices.")

        a, b, c = triangle

        if min(triangle) < 0 or max(triangle) >= len(points):
            raise IndexError("Invalid triangle vertex index.")

        pa = coordinates[a]
        pb = coordinates[b]
        pc = coordinates[c]

        if _orientation(pa, pb, pc) <= 0:
            raise ValueError(
                "Delaunay triangles must be counterclockwise."
            )

        center = circumcenter(pa, pb, pc)

        vertex_id = len(raw_vertices)

        raw_vertices.append(
            VoronoiVertex(
                id=vertex_id,
                x=center[0],
                y=center[1],
                triangle=tuple(triangle),
            )
        )

        center_by_triangle[tuple(sorted(triangle))] = vertex_id

    # --------------------------------------------------
    # 2. Build Delaunay edge-to-triangle incidence.
    # --------------------------------------------------

    incidence = {}

    for triangle in triangles:

        triangle_key = tuple(sorted(triangle))
        vertex_id = center_by_triangle[triangle_key]

        for u, v in _triangle_edges(triangle):

            edge = tuple(sorted((u, v)))

            incidence.setdefault(edge, []).append(
                {
                    "triangle": triangle_key,
                    "vertex": vertex_id,
                    "directed_edge": (u, v),
                }
            )

    if set(incidence) != delaunay_edges:
        raise ValueError(
            "Delaunay edges do not match triangle incidence."
        )

    # --------------------------------------------------
    # 3. Determine a coordinate scale.
    # --------------------------------------------------

    xs = [p[0] for p in coordinates]
    ys = [p[1] for p in coordinates]

    scale = max(
        max(xs) - min(xs),
        max(ys) - min(ys),
        1.0,
    )

    # --------------------------------------------------
    # 4. Merge adjacent triangles with coincident centres.
    # --------------------------------------------------

    dsu = _DisjointSet(len(raw_vertices))

    for edge, adjacent in incidence.items():

        if len(adjacent) != 2:
            continue

        first = adjacent[0]["vertex"]
        second = adjacent[1]["vertex"]

        if _centres_coincide(
            raw_vertices[first],
            raw_vertices[second],
            scale,
        ):
            dsu.union(first, second)

    # Assign compact identifiers to canonical vertices.
    root_to_id = {}
    vertices = []
    raw_to_canonical = {}

    for old_id, vertex in enumerate(raw_vertices):

        root = dsu.find(old_id)

        if root not in root_to_id:

            new_id = len(vertices)
            root_to_id[root] = new_id

            vertices.append(
                VoronoiVertex(
                    id=new_id,
                    x=vertex.x,
                    y=vertex.y,
                    triangle=vertex.triangle,
                )
            )

        raw_to_canonical[old_id] = root_to_id[root]

    # --------------------------------------------------
    # 5. Construct finite segments and unbounded rays.
    # --------------------------------------------------

    segments = []
    rays = []

    for edge, adjacent in incidence.items():

        if len(adjacent) == 2:

            first = raw_to_canonical[
                adjacent[0]["vertex"]
            ]

            second = raw_to_canonical[
                adjacent[1]["vertex"]
            ]

            # No geometric edge exists between two copies
            # of the same canonical Voronoi vertex.
            if first != second:

                segments.append(
                    VoronoiSegment(
                        start=first,
                        end=second,
                        delaunay_edge=edge,
                    )
                )

        elif len(adjacent) == 1:

            item = adjacent[0]

            origin_id = raw_to_canonical[
                item["vertex"]
            ]

            u, v = item["directed_edge"]

            pu = coordinates[u]
            pv = coordinates[v]

            dx = pv[0] - pu[0]
            dy = pv[1] - pu[1]

            length = hypot(dx, dy)

            if length == 0:
                raise ValueError("Zero-length Delaunay edge.")

            # For a CCW triangle, the outward normal to
            # its directed boundary edge points right.
            direction = (
                dy / length,
                -dx / length,
            )

            rays.append(
                VoronoiRay(
                    origin=origin_id,
                    direction=direction,
                    delaunay_edge=edge,
                )
            )

        else:
            raise ValueError(
                f"Edge {edge} has {len(adjacent)} incident triangles."
            )

    return VoronoiResult(
        vertices=vertices,
        segments=segments,
        rays=rays,
    )
