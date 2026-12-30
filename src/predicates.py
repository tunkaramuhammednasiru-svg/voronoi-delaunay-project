from src.geometry import orientation


def incircle_determinant(a, b, c, d):
    """
    Calculate the in-circle determinant for points a, b, c, d.

    The sign is interpreted after normalizing triangle ABC
    to counterclockwise orientation.
    """

    ax = a.x - d.x
    ay = a.y - d.y

    bx = b.x - d.x
    by = b.y - d.y

    cx = c.x - d.x
    cy = c.y - d.y

    a2 = ax * ax + ay * ay
    b2 = bx * bx + by * by
    c2 = cx * cx + cy * cy

    determinant = (
        a2 * (bx * cy - by * cx)
        - b2 * (ax * cy - ay * cx)
        + c2 * (ax * by - ay * bx)
    )

    # The determinant's sign depends on triangle orientation.
    turn = orientation(a, b, c)

    if turn > 0:
        return determinant

    if turn < 0:
        return -determinant

    # A, B and C are collinear; no unique circumcircle exists.
    return 0.0


def point_in_circumcircle(a, b, c, d, epsilon=1e-9):
    """
    Return True if d is strictly inside the circumcircle of ABC.

    Assumes a non-collinear triangle.
    """
    if orientation(a, b, c) == 0:
        raise ValueError("Cannot test a circumcircle of a collinear triangle.")

    return incircle_determinant(a, b, c, d) > epsilon


def point_on_circumcircle(a, b, c, d, epsilon=1e-9):
    """
    Return True if d is approximately on the circumcircle of ABC.
    """
    if orientation(a, b, c) == 0:
        raise ValueError("Cannot test a circumcircle of a collinear triangle.")

    return abs(incircle_determinant(a, b, c, d)) <= epsilon



from src.geometry import orientation


def is_delaunay_triangle(points, triangle, other_points):
    """
    Check the empty circumcircle condition for one triangle.

    Returns False if any other supplied point lies strictly
    inside the triangle's circumcircle.

    Cocircular points are treated as non-interior.
    """

    a, b, c = triangle

    pa = points[a]
    pb = points[b]
    pc = points[c]

    if orientation(pa, pb, pc) == 0:
        raise ValueError("Triangle is degenerate.")

    for index in other_points:

        if index in triangle:
            continue

        if point_in_circumcircle(
            pa, pb, pc, points[index]
        ):
            return False

    return True