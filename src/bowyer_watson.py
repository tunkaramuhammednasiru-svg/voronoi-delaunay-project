"""
Bowyer-Watson incremental Delaunay triangulation.

Triangles are represented as triples of integer indices into the
original points list. For example, (0, 2, 4) means that the
triangle uses points[0], points[2], and points[4].

This implementation is intended as a small/medium-size reference
algorithm for validation, not the required O(n log n) main algorithm.
"""

from collections import Counter

from src.geometry import Point, orientation


def _make_ccw(a, b, c):
    """Return the three indices in counterclockwise order."""

    if orientation(a, b, c) < 0:
        return (0, 2, 1)

    return (0, 1, 2)


def _incircle_value(a, b, c, p):
    """
    Return the translated incircle determinant.

    Assumes a, b, c are counterclockwise.
    Positive means p is inside the circumcircle.
    """

    ax = a.x - p.x
    ay = a.y - p.y

    bx = b.x - p.x
    by = b.y - p.y

    cx = c.x - p.x
    cy = c.y - p.y

    a2 = ax * ax + ay * ay
    b2 = bx * bx + by * by
    c2 = cx * cx + cy * cy

    return (
        a2 * (bx * cy - by * cx)
        - b2 * (ax * cy - ay * cx)
        + c2 * (ax * by - ay * bx)
    )


def _inside_circumcircle(a, b, c, p):
    """
    Scale-aware approximate in-circle test.

    Exact cocircular cases are treated as outside. This gives a
    deterministic tie policy for a fixed insertion order, but it
    is not a full exact-arithmetic solution.
    """

    value = _incircle_value(a, b, c, p)

    scale = max(
        1.0,
        abs(a.x - p.x),
        abs(a.y - p.y),
        abs(b.x - p.x),
        abs(b.y - p.y),
        abs(c.x - p.x),
        abs(c.y - p.y),
    )

    tolerance = 1e-12 * scale**4

    return value > tolerance


def _all_collinear(points):
    """Check whether all points lie on one line."""

    if len(points) < 3:
        return True

    a = points[0]

    b = next(
        (p for p in points[1:] if p.x != a.x or p.y != a.y),
        None
    )

    if b is None:
        return True

    for p in points:
        if abs(orientation(a, b, p)) > 1e-12:
            return False

    return True


def _make_super_triangle(points):
    """
    Create three artificial points enclosing the input points.
    """

    min_x = min(p.x for p in points)
    max_x = max(p.x for p in points)

    min_y = min(p.y for p in points)
    max_y = max(p.y for p in points)

    center_x = (min_x + max_x) / 2.0
    center_y = (min_y + max_y) / 2.0

    span = max(
        max_x - min_x,
        max_y - min_y,
        1.0
    )

    a = Point(center_x - 20 * span, center_y - span)
    b = Point(center_x + 20 * span, center_y - span)
    c = Point(center_x, center_y + 20 * span)

    return [a, b, c]


def bowyer_watson(points):
    """
    Compute a Delaunay triangulation using Bowyer-Watson.

    Args:
        points: list of Point objects with distinct coordinates.

    Returns:
        List of triangles. Each triangle is a tuple of three
        indices into the original points list.

    Degeneracy policy:
        - Duplicate coordinates: raise ValueError.
        - Fewer than three points: return [].
        - Collinear points: return [] (no 2D triangles).
        - Cocircular cases: use a deterministic insertion/tie policy
          for a fixed input order, but do not claim exact predicates.
    """

    n = len(points)

    if n < 3:
        return []

    # Duplicate sites make the triangulation ambiguous.
    coordinates = [(p.x, p.y) for p in points]

    if len(set(coordinates)) != n:
        raise ValueError(
            "Duplicate point coordinates are not supported."
        )

    # A collinear point set has no two-dimensional triangles.
    if _all_collinear(points):
        return []

    # Stable insertion order for reproducibility.
    insertion_order = sorted(
        range(n),
        key=lambda i: (points[i].x, points[i].y, i)
    )

    super_points = _make_super_triangle(points)

    # Work with original points followed by three artificial points.
    all_points = list(points) + super_points

    s0, s1, s2 = n, n + 1, n + 2

    triangles = [(s0, s1, s2)]

    # Ensure initial super triangle is counterclockwise.
    if orientation(
        all_points[s0],
        all_points[s1],
        all_points[s2]
    ) < 0:
        triangles = [(s0, s2, s1)]

    for point_index in insertion_order:

        point = all_points[point_index]

        bad_triangles = []

        for triangle in triangles:

            i, j, k = triangle

            a = all_points[i]
            b = all_points[j]
            c = all_points[k]

            if _inside_circumcircle(a, b, c, point):
                bad_triangles.append(triangle)

        # Count each edge of the removed triangles.
        edge_counts = Counter()

        # Preserve one directed version of each edge.
        directed_edges = {}

        for i, j, k in bad_triangles:

            for u, v in ((i, j), (j, k), (k, i)):

                key = tuple(sorted((u, v)))

                edge_counts[key] += 1
                directed_edges[key] = (u, v)

        # Remove all triangles whose circumcircles contain the point.
        bad_set = set(bad_triangles)

        triangles = [
            triangle
            for triangle in triangles
            if triangle not in bad_set
        ]

        # Edges appearing exactly once form the cavity boundary.
        boundary_edges = [
            directed_edges[key]
            for key, count in edge_counts.items()
            if count == 1
        ]

        # Join each cavity boundary edge to the new point.
        for u, v in boundary_edges:

            a = all_points[u]
            b = all_points[v]
            c = point

            turn = orientation(a, b, c)

            if abs(turn) <= 1e-12:
                # Avoid creating a zero-area triangle.
                continue

            if turn > 0:
                triangles.append((u, v, point_index))
            else:
                triangles.append((v, u, point_index))

    # Remove triangles that contain artificial vertices.
    result = []

    for triangle in triangles:

        if all(index < n for index in triangle):
            result.append(triangle)

    return result


def extract_delaunay_edges(points, triangles):
    """
    Extract unique undirected edges from a triangle list.

    For a collinear point set, where there are no triangles,
    return the consecutive edges along the line.
    """

    edges = set()

    for i, j, k in triangles:

        edges.add(tuple(sorted((i, j))))
        edges.add(tuple(sorted((j, k))))
        edges.add(tuple(sorted((k, i))))

    if edges:
        return sorted(edges)

    if len(points) < 2:
        return []

    if _all_collinear(points):

        x_range = max(p.x for p in points) - min(p.x for p in points)
        y_range = max(p.y for p in points) - min(p.y for p in points)

        if x_range >= y_range:
            order = sorted(
                range(len(points)),
                key=lambda i: (points[i].x, points[i].y)
            )
        else:
            order = sorted(
                range(len(points)),
                key=lambda i: (points[i].y, points[i].x)
            )

        return [
            tuple(sorted((order[i], order[i + 1])))
            for i in range(len(order) - 1)
        ]

    return []