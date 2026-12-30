"""
Guibas-Stolfi divide-and-conquer Delaunay triangulation.

Floating-point predicates are used. Coordinates are normalized
before the merge.

Cocircular cases are resolved using strict in-circle tests:
points on the circumcircle are treated as not inside.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
import sys
from typing import Iterable

from src.quadedge import QuadEdge, QuadEdgeMesh


_EPS = sys.float_info.epsilon


def _xy(point) -> tuple[float, float]:
    """
    Accept either a Point object or an (x, y) tuple.
    """
    if hasattr(point, "x") and hasattr(point, "y"):
        return float(point.x), float(point.y)

    return float(point[0]), float(point[1])


def _orient_sign(a, b, c) -> int:
    """
    Robust-ish floating-point orientation sign.

    Returns:
        +1: counterclockwise
        -1: clockwise
         0: approximately collinear
    """
    p = (
        (b[0] - a[0])
        * (c[1] - a[1])
    )

    q = (
        (b[1] - a[1])
        * (c[0] - a[0])
    )

    determinant = p - q

    tolerance = (
        16.0
        * _EPS
        * (abs(p) + abs(q))
    )

    if determinant > tolerance:
        return 1

    if determinant < -tolerance:
        return -1

    return 0


def _left_of(
    vertex: int,
    edge: QuadEdge,
    coords,
) -> bool:
    return (
        _orient_sign(
            coords[edge.origin],
            coords[edge.dest()],
            coords[vertex],
        ) > 0
    )


def _right_of(
    vertex: int,
    edge: QuadEdge,
    coords,
) -> bool:
    return (
        _orient_sign(
            coords[edge.origin],
            coords[edge.dest()],
            coords[vertex],
        ) < 0
    )


def _in_circle(
    a: int,
    b: int,
    c: int,
    d: int,
    coords,
) -> bool:
    """
    Determine whether d is strictly inside the circumcircle
    of triangle abc.

    The sign is normalized using triangle orientation.
    """
    A = coords[a]
    B = coords[b]
    C = coords[c]
    D = coords[d]

    ax = A[0] - D[0]
    ay = A[1] - D[1]

    bx = B[0] - D[0]
    by = B[1] - D[1]

    cx = C[0] - D[0]
    cy = C[1] - D[1]

    ab = ax * by - bx * ay
    bc = bx * cy - cx * by
    ca = cx * ay - ax * cy

    alift = ax * ax + ay * ay
    blift = bx * bx + by * by
    clift = cx * cx + cy * cy

    terms = (
        alift * bc,
        blift * ca,
        clift * ab,
    )

    determinant = sum(terms)

    if _orient_sign(A, B, C) < 0:
        determinant = -determinant

    tolerance = (
        64.0
        * _EPS
        * sum(abs(term) for term in terms)
    )

    return determinant > tolerance


@dataclass
class DelaunayResult:
    """
    Triangulation output using original input indices.
    """
    triangles: list[tuple[int, int, int]]
    edges: list[tuple[int, int]]
    point_order: list[int]


class _Builder:
    """
    Internal recursive Delaunay builder.
    """

    def __init__(self, normalized_sorted_points):
        self.coords = normalized_sorted_points
        self.mesh = QuadEdgeMesh()

    def _build(
        self,
        left: int,
        right: int,
    ):
        count = right - left + 1

        # -----------------------------
        # BASE CASE: TWO POINTS
        # -----------------------------
        if count == 2:

            edge = self.mesh.make_edge(
                left,
                right,
            )

            return edge, edge.rev()

        # -----------------------------
        # BASE CASE: THREE POINTS
        # -----------------------------
        if count == 3:

            a = self.mesh.make_edge(
                left,
                left + 1,
            )

            b = self.mesh.make_edge(
                left + 1,
                right,
            )

            self.mesh.splice(
                a.rev(),
                b,
            )

            sign = _orient_sign(
                self.coords[left],
                self.coords[left + 1],
                self.coords[right],
            )

            # Collinear points.
            if sign == 0:
                return a, b.rev()

            # Close the triangle.
            c = self.mesh.connect(
                b,
                a,
            )

            if sign > 0:
                return a, b.rev()

            return c.rev(), c

        # -----------------------------
        # RECURSIVE DIVIDE
        # -----------------------------
        middle = (left + right) // 2

        ldo, ldi = self._build(
            left,
            middle,
        )

        rdi, rdo = self._build(
            middle + 1,
            right,
        )

        # -----------------------------
        # FIND LOWER COMMON TANGENT
        # -----------------------------
        guard = 0

        while True:

            guard += 1

            if guard > 4 * count + 10:
                raise RuntimeError(
                    "Lower tangent search did not converge."
                )

            if _left_of(
                rdi.origin,
                ldi,
                self.coords,
            ):
                ldi = ldi.lnext()
                continue

            if _right_of(
                ldi.origin,
                rdi,
                self.coords,
            ):
                rdi = rdi.rev().onext
                continue

            break

        # Create the initial base edge.
        base = self.mesh.connect(
            rdi.rev(),
            ldi,
        )

        def valid(candidate):
            return _right_of(
                candidate.dest(),
                base,
                self.coords,
            )

        # Update outer hull references.
        if ldi.origin == ldo.origin:
            ldo = base.rev()

        if rdi.origin == rdo.origin:
            rdo = base

        # -----------------------------
        # TRACE THE SEPARATING CHAIN
        # -----------------------------
        guard = 0

        while True:

            guard += 1

            if guard > 4 * self.mesh.active_group_count + 20:
                raise RuntimeError(
                    "Merge candidate loop did not converge."
                )

            # Candidate on the left triangulation.
            lcand = base.rev().onext

            if valid(lcand):

                deletion_guard = 0

                while _in_circle(
                    base.dest(),
                    base.origin,
                    lcand.dest(),
                    lcand.onext.dest(),
                    self.coords,
                ):

                    deletion_guard += 1

                    if deletion_guard > len(self.mesh.edge_groups) + 5:
                        raise RuntimeError(
                            "Left candidate deletion did not converge."
                        )

                    next_edge = lcand.onext

                    self.mesh.delete_edge(lcand)

                    lcand = next_edge

            # Candidate on the right triangulation.
            rcand = base.oprev()

            if valid(rcand):

                deletion_guard = 0

                while _in_circle(
                    base.dest(),
                    base.origin,
                    rcand.dest(),
                    rcand.oprev().dest(),
                    self.coords,
                ):

                    deletion_guard += 1

                    if deletion_guard > len(self.mesh.edge_groups) + 5:
                        raise RuntimeError(
                            "Right candidate deletion did not converge."
                        )

                    next_edge = rcand.oprev()

                    self.mesh.delete_edge(rcand)

                    rcand = next_edge

            # Neither candidate is valid:
            # we have reached the upper tangent.
            if not valid(lcand) and not valid(rcand):
                break

            # Select the next cross-edge.
            if (
                not valid(lcand)
                or (
                    valid(rcand)
                    and _in_circle(
                        lcand.dest(),
                        lcand.origin,
                        rcand.origin,
                        rcand.dest(),
                        self.coords,
                    )
                )
            ):

                base = self.mesh.connect(
                    rcand,
                    base.rev(),
                )

            else:

                base = self.mesh.connect(
                    base.rev(),
                    lcand.rev(),
                )

        return ldo, rdo

    def extract(self):
        """
        Extract unique CCW triangles and active primal edges.
        """
        triangle_by_key = {}
        edge_set = set()

        for group in self.mesh.iter_groups():

            e0, e1 = group

            edge_set.add(
                tuple(
                    sorted(
                        (
                            e0.origin,
                            e0.dest(),
                        )
                    )
                )
            )

            for edge in (e0, e1):

                cycle = []
                current = edge
                seen = set()

                while (
                    current not in seen
                    and len(cycle) <= 4
                ):

                    seen.add(current)
                    cycle.append(current.origin)

                    current = current.lnext()

                # Only accept triangular faces.
                if current is not edge or len(cycle) != 3:
                    continue

                a, b, c = cycle

                if _orient_sign(
                    self.coords[a],
                    self.coords[b],
                    self.coords[c],
                ) <= 0:
                    continue

                key = tuple(sorted(cycle))

                triangle_by_key[key] = (a, b, c)

        return (
            list(triangle_by_key.values()),
            sorted(edge_set),
        )

def divide_conquer_delaunay(
    points: Iterable,
) -> DelaunayResult:
    """
    Construct a Delaunay triangulation using divide-and-conquer.

    Parameters
    ----------
    points:
        Point objects or (x, y) tuples.

    Returns
    -------
    DelaunayResult:
        triangles: CCW triples of original point indices
        edges: unique undirected Delaunay edges
        point_order: indices sorted by x, then y

    Collinear inputs produce no triangles and a chain of
    adjacent Delaunay edges.

    Duplicate coordinates and non-finite coordinates are rejected.
    """
    original = [
        _xy(point)
        for point in points
    ]

    n = len(original)

    if any(
        not isfinite(x) or not isfinite(y)
        for x, y in original
    ):
        raise ValueError(
            "All coordinates must be finite."
        )

    if len(set(original)) != n:
        raise ValueError(
            "Duplicate coordinates are not supported."
        )

    if n < 2:
        return DelaunayResult(
            [],
            [],
            list(range(n)),
        )

    min_x = min(x for x, _ in original)
    max_x = max(x for x, _ in original)

    min_y = min(y for _, y in original)
    max_y = max(y for _, y in original)

    span = max(
        max_x - min_x,
        max_y - min_y,
    )

    if span == 0:
        return DelaunayResult(
            [],
            [],
            list(range(n)),
        )

    # Normalize coordinates for predicate stability.
    normalized = [
        (
            (x - min_x) / span,
            (y - min_y) / span,
        )
        for x, y in original
    ]

    # Sort once, not at every recursive level.
    order = sorted(
        range(n),
        key=lambda i: (
            normalized[i][0],
            normalized[i][1],
            i,
        ),
    )

    sorted_coords = [
        normalized[i]
        for i in order
    ]

    builder = _Builder(sorted_coords)

    if n == 2:
        builder._build(0, 1)

    else:
        builder._build(0, n - 1)

    sorted_triangles, sorted_edges = builder.extract()

    # Convert internal sorted-position indices to original indices.
    triangles = [
        tuple(order[i] for i in triangle)
        for triangle in sorted_triangles
    ]

    edges = [
        tuple(sorted((order[a], order[b])))
        for a, b in sorted_edges
    ]

    edges = sorted(set(edges))

    return DelaunayResult(
        triangles=triangles,
        edges=edges,
        point_order=order,
    )