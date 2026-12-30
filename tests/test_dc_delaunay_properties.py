import random
from itertools import combinations

from src.dc_delaunay import divide_conquer_delaunay


# --------------------------------------------------
# EXACT INTEGER GEOMETRY
# --------------------------------------------------

def orient_int(a, b, c):
    """
    Exact orientation determinant for integer coordinates.

    Positive = counterclockwise
    Negative = clockwise
    Zero = collinear
    """
    return (
        (b[0] - a[0]) * (c[1] - a[1])
        - (b[1] - a[1]) * (c[0] - a[0])
    )


def incircle_int(a, b, c, d):
    """
    Exact in-circle determinant for integer coordinates.

    Positive = d inside circumcircle of CCW triangle abc
    Zero = cocircular
    Negative = outside

    Orientation is normalized.
    """
    ax = a[0] - d[0]
    ay = a[1] - d[1]

    bx = b[0] - d[0]
    by = b[1] - d[1]

    cx = c[0] - d[0]
    cy = c[1] - d[1]

    determinant = (
        (ax * ax + ay * ay)
        * (bx * cy - cx * by)

        + (bx * bx + by * by)
        * (cx * ay - ax * cy)

        + (cx * cx + cy * cy)
        * (ax * by - bx * ay)
    )

    if orient_int(a, b, c) < 0:
        determinant = -determinant

    return determinant


# --------------------------------------------------
# CONVEX HULL
# --------------------------------------------------

def convex_hull_corners(points):
    """
    Monotone-chain convex hull.

    Collinear interior hull points are removed.
    """
    points = sorted(set(points))

    if len(points) <= 1:
        return points

    lower = []

    for point in points:

        while (
            len(lower) >= 2
            and orient_int(
                lower[-2],
                lower[-1],
                point,
            ) <= 0
        ):
            lower.pop()

        lower.append(point)

    upper = []

    for point in reversed(points):

        while (
            len(upper) >= 2
            and orient_int(
                upper[-2],
                upper[-1],
                point,
            ) <= 0
        ):
            upper.pop()

        upper.append(point)

    return lower[:-1] + upper[:-1]


def point_on_segment(a, b, p):
    """
    Exact test whether p belongs to segment ab.
    """
    if orient_int(a, b, p) != 0:
        return False

    return (
        min(a[0], b[0]) <= p[0] <= max(a[0], b[0])
        and
        min(a[1], b[1]) <= p[1] <= max(a[1], b[1])
    )


def hull_boundary_count(points):
    """
    Count every point on the convex hull boundary,
    including collinear points along hull edges.
    """
    unique = sorted(set(points))

    if len(unique) <= 2:
        return len(unique)

    corners = convex_hull_corners(unique)

    if len(corners) < 3:
        return len(unique)

    boundary = set()

    for point in unique:

        for a, b in zip(
            corners,
            corners[1:] + corners[:1],
        ):

            if point_on_segment(a, b, point):
                boundary.add(point)
                break

    return len(boundary)


# --------------------------------------------------
# VALIDATE A DELAUNAY TRIANGULATION
# --------------------------------------------------

def validate_delaunay(points, result):
    """
    Independently validate D&C output.

    Uses exact integer predicates for integer coordinates.
    """
    n = len(points)

    triangles = result.triangles
    edges = result.edges

    # Collinear case.
    if n < 3 or all(
        orient_int(points[0], points[1], point) == 0
        for point in points[2:]
    ):

        expected_order = sorted(
            range(n),
            key=lambda i: points[i],
        )

        expected_edges = {
            tuple(sorted((a, b)))
            for a, b in zip(
                expected_order,
                expected_order[1:],
            )
        }

        assert triangles == []
        assert set(edges) == expected_edges

        return True

    # ----------------------------------------------
    # 1. No duplicate triangles
    # ----------------------------------------------
    triangle_keys = {
        tuple(sorted(triangle))
        for triangle in triangles
    }

    assert len(triangle_keys) == len(triangles)

    # ----------------------------------------------
    # 2. All triangles are CCW
    # ----------------------------------------------
    for triangle in triangles:

        a, b, c = (
            points[i]
            for i in triangle
        )

        assert orient_int(a, b, c) > 0

    # ----------------------------------------------
    # 3. Every input point appears
    # ----------------------------------------------
    used_vertices = {
        vertex
        for triangle in triangles
        for vertex in triangle
    }

    assert used_vertices == set(range(n))

    # ----------------------------------------------
    # 4. Empty circumcircle
    # ----------------------------------------------
    for triangle in triangles:

        a, b, c = (
            points[i]
            for i in triangle
        )

        for p_index, point in enumerate(points):

            if p_index in triangle:
                continue

            determinant = incircle_int(
                a,
                b,
                c,
                point,
            )

            assert determinant <= 0, (
                f"Point {p_index} is inside the "
                f"circumcircle of triangle {triangle}"
            )

    # ----------------------------------------------
    # 5. Expected triangle count
    # ----------------------------------------------
    h = hull_boundary_count(points)

    expected_triangles = (
        2 * n - 2 - h
    )

    assert len(triangles) == expected_triangles

    # ----------------------------------------------
    # 6. Build edge incidence
    # ----------------------------------------------
    incidence = {}

    for triangle in triangles:

        a, b, c = triangle

        for u, v in (
            (a, b),
            (b, c),
            (c, a),
        ):

            edge = tuple(sorted((u, v)))

            incidence[edge] = (
                incidence.get(edge, 0) + 1
            )

    # No edge can belong to more than 2 triangles.
    assert all(
        count <= 2
        for count in incidence.values()
    )

    # ----------------------------------------------
    # 7. Expected boundary edges
    # ----------------------------------------------
    boundary_edges = sum(
        count == 1
        for count in incidence.values()
    )

    assert boundary_edges == h

    # ----------------------------------------------
    # 8. Expected total edge count
    # ----------------------------------------------
    expected_edges = (
        3 * n - 3 - h
    )

    assert len(incidence) == expected_edges

    # ----------------------------------------------
    # 9. Output edge list matches triangle edges
    # ----------------------------------------------
    assert set(edges) == set(incidence)

    # ----------------------------------------------
    # 10. Euler's formula
    # ----------------------------------------------
    assert (
        n
        - len(incidence)
        + len(triangles)
        == 1
    )

    return True


# --------------------------------------------------
# TESTS
# --------------------------------------------------

def test_small_square():
    points = [
        (0, 0),
        (4, 0),
        (4, 4),
        (0, 4),
    ]

    result = divide_conquer_delaunay(points)

    assert validate_delaunay(points, result)


def test_cocircular_points():
    """
    Twelve integer points on a circle of radius 5.

    The triangulation is not unique, but any valid
    triangulation must satisfy the Delaunay conditions.
    """
    points = [
        (5, 0),
        (4, 3),
        (3, 4),
        (0, 5),
        (-3, 4),
        (-4, 3),
        (-5, 0),
        (-4, -3),
        (-3, -4),
        (0, -5),
        (3, -4),
        (4, -3),
    ]

    result = divide_conquer_delaunay(points)

    assert len(result.triangles) == 10
    assert len(result.edges) == 21

    assert validate_delaunay(points, result)


def test_points_on_hull_edges():
    points = [
        (0, 0),
        (2, 0),
        (4, 0),
        (4, 2),
        (4, 4),
        (2, 4),
        (0, 4),
        (0, 2),
        (2, 2),
    ]

    result = divide_conquer_delaunay(points)

    assert validate_delaunay(points, result)


def test_equal_x_coordinates():
    points = [
        (0, 0),
        (0, 1),
        (0, 2),
        (1, 0),
        (1, 1),
        (1, 2),
        (2, 0),
        (2, 1),
        (2, 2),
    ]

    result = divide_conquer_delaunay(points)

    assert validate_delaunay(points, result)


def test_collinear_points():
    points = [
        (1, 1),
        (3, 3),
        (0, 0),
        (7, 7),
        (2, 2),
        (5, 5),
    ]

    result = divide_conquer_delaunay(points)

    assert validate_delaunay(points, result)


def test_random_integer_sets():
    """
    Random point sets from an integer grid.

    Integer predicates let us independently verify
    the Delaunay property without floating-point error.
    """
    rng = random.Random(20261201)

    for trial in range(50):

        n = rng.randint(4, 25)

        points = rng.sample(
            [
                (x, y)
                for x in range(-10, 11)
                for y in range(-10, 11)
            ],
            n,
        )

        result = divide_conquer_delaunay(points)

        assert validate_delaunay(
            points,
            result,
        )


def test_random_general_position_sets():
    """
    Compare D&C triangles against the independent
    empty-circumcircle triple enumeration.

    Skip sets containing cocircular quadruples because
    their Delaunay triangulation is not unique.
    """
    rng = random.Random(701)

    for _ in range(20):

        points = rng.sample(
            [
                (x, y)
                for x in range(-20, 21)
                for y in range(-20, 21)
            ],
            10,
        )

        # Check for cocircular quadruples.
        degenerate = False

        for a, b, c, d in combinations(points, 4):

            if orient_int(a, b, c) == 0:
                continue

            if incircle_int(a, b, c, d) == 0:
                degenerate = True
                break

        if degenerate:
            continue

        result = divide_conquer_delaunay(points)

        expected = set()

        for a, b, c in combinations(
            range(len(points)),
            3,
        ):

            pa, pb, pc = (
                points[a],
                points[b],
                points[c],
            )

            if orient_int(pa, pb, pc) == 0:
                continue

            if orient_int(pa, pb, pc) < 0:
                b, c = c, b
                pb, pc = pc, pb

            empty = True

            for d, point in enumerate(points):

                if d in (a, b, c):
                    continue

                if incircle_int(
                    pa,
                    pb,
                    pc,
                    point,
                ) > 0:

                    empty = False
                    break

            if empty:
                expected.add(
                    tuple(sorted((a, b, c)))
                )

        actual = {
            tuple(sorted(triangle))
            for triangle in result.triangles
        }

        assert actual == expected