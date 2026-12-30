from math import isfinite
import sys


EPS = sys.float_info.epsilon


def _xy(point):
    """
    Extract coordinates from a Point object or an (x, y) tuple.
    """
    if hasattr(point, "x") and hasattr(point, "y"):
        return float(point.x), float(point.y)

    return float(point[0]), float(point[1])


def _cross(a, b, c):
    """
    Signed 2D cross product.

    Positive: counterclockwise
    Negative: clockwise
    Zero: collinear
    """
    return (
        (b[0] - a[0]) * (c[1] - a[1])
        - (b[1] - a[1]) * (c[0] - a[0])
    )


def _orientation_tolerance(a, b, c):
    """
    Estimate floating-point roundoff for orientation.
    """
    p = (b[0] - a[0]) * (c[1] - a[1])
    q = (b[1] - a[1]) * (c[0] - a[0])

    return 16.0 * EPS * (abs(p) + abs(q))


def _orientation_sign(a, b, c):
    """
    Return:
        1  -> counterclockwise
       -1  -> clockwise
        0  -> approximately collinear
    """
    determinant = _cross(a, b, c)
    tolerance = _orientation_tolerance(a, b, c)

    if determinant > tolerance:
        return 1

    if determinant < -tolerance:
        return -1

    return 0


def _incircle_determinant(a, b, c, p):
    """
    Return the in-circle determinant and its estimated
    floating-point error tolerance.

    The triangle is orientation-normalized.
    """
    ax = a[0] - p[0]
    ay = a[1] - p[1]

    bx = b[0] - p[0]
    by = b[1] - p[1]

    cx = c[0] - p[0]
    cy = c[1] - p[1]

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

    tolerance = (
        64.0 * EPS
        * sum(abs(term) for term in terms)
    )

    if _orientation_sign(a, b, c) < 0:
        determinant = -determinant

    return determinant, tolerance


def _make_ccw_triangle(a, b, c, coordinates):
    """
    Return a triangle oriented counterclockwise.

    Return None if the triangle is degenerate.
    """
    sign = _orientation_sign(
        coordinates[a],
        coordinates[b],
        coordinates[c],
    )

    if sign == 0:
        return None

    if sign > 0:
        return (a, b, c)

    return (a, c, b)


def _point_in_triangle(point, triangle, coordinates):
    """
    Test whether a point lies inside or on a CCW triangle.
    """
    a, b, c = triangle

    return (
        _orientation_sign(coordinates[a], coordinates[b], point) >= 0
        and
        _orientation_sign(coordinates[b], coordinates[c], point) >= 0
        and
        _orientation_sign(coordinates[c], coordinates[a], point) >= 0
    )


def _all_collinear(coordinates):
    """
    Check whether all points lie on one line.
    """
    if len(coordinates) < 3:
        return True

    a = coordinates[0]
    b = coordinates[1]

    for i in range(2, len(coordinates)):
        if _orientation_sign(a, b, coordinates[i]) != 0:
            return False

    return True


def _expected_triangle_count(coordinates):
    """
    Calculate the expected number of triangles in a planar
    triangulation of a non-collinear point set.

    T = 2n - 2 - h

    h counts all boundary points, including collinear
    points lying on convex-hull edges.
    """
    points = sorted(set(coordinates))

    if len(points) < 3:
        return 0

    lower = []

    for point in points:
        while (
            len(lower) >= 2
            and _cross(lower[-2], lower[-1], point) <= 0
        ):
            lower.pop()

        lower.append(point)

    upper = []

    for point in reversed(points):
        while (
            len(upper) >= 2
            and _cross(upper[-2], upper[-1], point) <= 0
        ):
            upper.pop()

        upper.append(point)

    corners = lower[:-1] + upper[:-1]

    corners = list(dict.fromkeys(corners))

    if len(corners) < 3:
        return 0

    boundary_points = set()

    for point in points:
        for a, b in zip(
            corners,
            corners[1:] + corners[:1],
        ):
            if (
                _orientation_sign(a, b, point) == 0
                and min(a[0], b[0]) <= point[0] <= max(a[0], b[0])
                and min(a[1], b[1]) <= point[1] <= max(a[1], b[1])
            ):
                boundary_points.add(point)
                break

    h = len(boundary_points)

    return 2 * len(points) - 2 - h


def _run_bowyer_watson(coordinates, factor):
    """
    Run one Bowyer-Watson attempt using a specified
    super-triangle size.
    """
    n = len(coordinates)

    points = list(coordinates)

    # Artificial super-triangle vertices.
    points.extend([
        (-factor, -factor),
        (factor, -factor),
        (0.0, factor),
    ])

    super_triangle = _make_ccw_triangle(
        n,
        n + 1,
        n + 2,
        points,
    )

    triangles = [super_triangle]

    for point_index in range(n):

        p = points[point_index]

        bad_triangles = []

        # Find triangles whose circumcircles contain p.
        for triangle_index, triangle in enumerate(triangles):

            a, b, c = triangle

            determinant, tolerance = (
                _incircle_determinant(
                    points[a],
                    points[b],
                    points[c],
                    p,
                )
            )

            if determinant > tolerance:
                bad_triangles.append(triangle_index)

        # Numerical fallback:
        # if no circumcircle was identified, locate the
        # containing triangle or triangles.
        if not bad_triangles:

            bad_triangles = [
                i
                for i, triangle in enumerate(triangles)
                if _point_in_triangle(
                    p,
                    triangle,
                    points,
                )
            ]

        if not bad_triangles:
            return None

        # Count cavity edges.
        edge_counts = {}

        for triangle_index in bad_triangles:

            a, b, c = triangles[triangle_index]

            for u, v in (
                (a, b),
                (b, c),
                (c, a),
            ):

                key = tuple(sorted((u, v)))

                if key not in edge_counts:
                    edge_counts[key] = [1, (u, v)]
                else:
                    edge_counts[key][0] += 1

        # Edges appearing exactly once are cavity boundary.
        boundary_edges = []

        for key, value in sorted(edge_counts.items()):

            count, directed_edge = value

            if count == 1:
                boundary_edges.append(directed_edge)

            elif count > 2:
                return None

        # Remove bad triangles.
        bad_set = set(bad_triangles)

        triangles = [
            triangle
            for i, triangle in enumerate(triangles)
            if i not in bad_set
        ]

        # Re-triangulate the cavity.
        added_triangles = 0

        for u, v in boundary_edges:

            new_triangle = _make_ccw_triangle(
                u,
                v,
                point_index,
                points,
            )

            if new_triangle is not None:

                triangles.append(new_triangle)

                added_triangles += 1

        if added_triangles == 0:
            return None

    # Remove all triangles involving super-triangle vertices.
    result = [
        triangle
        for triangle in triangles
        if all(vertex < n for vertex in triangle)
    ]

    # Normalize orientation and remove duplicates.
    cleaned = []

    for triangle in result:

        triangle = _make_ccw_triangle(
            *triangle,
            points,
        )

        if triangle is not None:
            cleaned.append(triangle)

    cleaned = list(set(cleaned))

    return sorted(
        cleaned,
        key=lambda triangle: tuple(sorted(triangle)),
    )


def _validate_triangulation(points, triangles):
    """
    Check whether the triangulation satisfies basic
    topological and Delaunay conditions.
    """
    n = len(points)

    expected = _expected_triangle_count(points)

    if len(triangles) != expected:
        return False

    # All points must appear in at least one triangle.
    used_vertices = {
        vertex
        for triangle in triangles
        for vertex in triangle
    }

    if used_vertices != set(range(n)):
        return False

    # Build edge incidence counts.
    edge_counts = {}

    for triangle in triangles:

        a, b, c = triangle

        if _orientation_sign(
            points[a],
            points[b],
            points[c],
        ) <= 0:
            return False

        for u, v in (
            (a, b),
            (b, c),
            (c, a),
        ):

            edge = tuple(sorted((u, v)))

            edge_counts[edge] = edge_counts.get(edge, 0) + 1

    # In a planar triangulation, edges belong to at most
    # two triangles.
    if any(count > 2 for count in edge_counts.values()):
        return False

    boundary_edges = sum(
        1
        for count in edge_counts.values()
        if count == 1
    )

    expected_boundary = (
        2 * n - 2 - expected
    )

    if boundary_edges != expected_boundary:
        return False

    # Verify the empty-circumcircle property.
    for triangle in triangles:

        a, b, c = triangle

        for p_index in range(n):

            if p_index in triangle:
                continue

            determinant, tolerance = (
                _incircle_determinant(
                    points[a],
                    points[b],
                    points[c],
                    points[p_index],
                )
            )

            if determinant > tolerance:
                return False

    return True


def bowyer_watson(points):
    """
    Compute a reference Delaunay triangulation.

    Parameters
    ----------
    points:
        Sequence of Point objects or (x, y) tuples.

    Returns
    -------
    list[tuple[int, int, int]]
        Triangles represented by original point indices.
        Every triangle is oriented counterclockwise.

    Notes
    -----
    This is a reference implementation, not the final
    divide-and-conquer algorithm.

    Its straightforward implementation is O(n^2).

    Floating-point predicates are used. Extremely
    ill-conditioned configurations may raise RuntimeError.
    """
    coordinates = [_xy(point) for point in points]

    n = len(coordinates)

    if n < 3:
        return []

    if any(
        not isfinite(x) or not isfinite(y)
        for x, y in coordinates
    ):
        raise ValueError("Coordinates must be finite.")

    if len(set(coordinates)) != n:
        raise ValueError(
            "Duplicate coordinates are not supported."
        )

    if _all_collinear(coordinates):
        return []

    min_x = min(x for x, y in coordinates)
    max_x = max(x for x, y in coordinates)

    min_y = min(y for x, y in coordinates)
    max_y = max(y for x, y in coordinates)

    span = max(
        max_x - min_x,
        max_y - min_y,
    )

    center_x = min_x + (max_x - min_x) / 2
    center_y = min_y + (max_y - min_y) / 2

    # Normalize coordinates.
    normalized = [
        (
            (x - center_x) / span,
            (y - center_y) / span,
        )
        for x, y in coordinates
    ]

    expected = _expected_triangle_count(normalized)

    # Increasing sizes help avoid artificial super-triangle
    # influence in difficult configurations.
    factors = [
        64,
        1e3,
        1e6,
        1e9,
        1e12,
        1e14,
        1e15,
    ]

    for factor in factors:

        result = _run_bowyer_watson(
            normalized,
            factor,
        )

        if result is None:
            continue

        if len(result) != expected:
            continue

        if _validate_triangulation(
            normalized,
            result,
        ):
            return result

    raise RuntimeError(
        "Bowyer-Watson could not produce a validated "
        "triangulation. The point configuration may be "
        "numerically ill-conditioned."
    )


def delaunay_edges(points, triangles=None):
    """
    Extract unique undirected edges from a triangulation.

    If all points are collinear, return the adjacent edges
    of the sorted point chain.
    """
    if triangles is None:
        triangles = bowyer_watson(points)

    edges = set()

    for a, b, c in triangles:

        edges.add(tuple(sorted((a, b))))
        edges.add(tuple(sorted((b, c))))
        edges.add(tuple(sorted((c, a))))

    coordinates = [_xy(point) for point in points]

    if (
        not edges
        and len(points) >= 2
        and _all_collinear(coordinates)
    ):

        order = sorted(
            range(len(points)),
            key=lambda i: coordinates[i],
        )

        for a, b in zip(order, order[1:]):
            edges.add(tuple(sorted((a, b))))

    return sorted(edges)


from src.dcel import HalfEdgeMesh


def build_delaunay_mesh(points, triangles=None):
    """
    Construct a DCEL mesh from a Delaunay triangulation.

    Parameters
    ----------
    points:
        Original input points.

    triangles:
        Optional list of triangle index triples.
        If omitted, Bowyer-Watson is executed.

    Returns
    -------
    HalfEdgeMesh
        DCEL representation of the triangulation.
    """
    if triangles is None:
        triangles = bowyer_watson(points)

    mesh = HalfEdgeMesh.from_triangles(
        points,
        triangles,
    )

    if not mesh.validate():
        raise ValueError(
            "The generated DCEL failed validation."
        )

    return mesh