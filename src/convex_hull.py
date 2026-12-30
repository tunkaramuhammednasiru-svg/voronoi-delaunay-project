
from src.geometry import orientation


def convex_hull_indices(points, indices=None):
    """
    Compute the convex hull using the Monotone Chain algorithm.

    Parameters
    ----------
    points:
        Original Point list.

    indices:
        Optional subset of original point indices.

    Returns
    -------
    list[int]:
        Convex hull indices in counterclockwise order.

    Notes
    -----
    - Returned indices refer to the original points list.
    - Duplicate coordinates are removed.
    - Collinear interior points are removed from the hull.
    - For a fully collinear set, only the two endpoints
      are returned.
    """

    if indices is None:
        indices = list(range(len(points)))

    indices = list(indices)

    if not indices:
        return []

    # Validate indices.
    for i in indices:

        if not isinstance(i, int):
            raise TypeError(
                "Point indices must be integers."
            )

        if i < 0 or i >= len(points):
            raise IndexError(
                f"Point index {i} is out of range."
            )

    # Sort by coordinates.
    ordered = sorted(
        indices,
        key=lambda i: (
            points[i].x,
            points[i].y,
            i
        )
    )

    # Remove duplicate coordinates.
    unique = []

    seen_coordinates = set()

    for i in ordered:

        coordinate = (
            points[i].x,
            points[i].y
        )

        if coordinate not in seen_coordinates:

            seen_coordinates.add(coordinate)

            unique.append(i)

    # 1 or 2 unique points.
    if len(unique) <= 2:
        return unique

    # Build lower hull.
    lower = []

    for i in unique:

        while len(lower) >= 2:

            a = lower[-2]
            b = lower[-1]
            c = i

            turn = orientation(
                points[a],
                points[b],
                points[c]
            )

            # Remove clockwise turns and collinear
            # intermediate points.
            if turn <= 0:
                lower.pop()

            else:
                break

        lower.append(i)

    # Build upper hull.
    upper = []

    for i in reversed(unique):

        while len(upper) >= 2:

            a = upper[-2]
            b = upper[-1]
            c = i

            turn = orientation(
                points[a],
                points[b],
                points[c]
            )

            if turn <= 0:
                upper.pop()

            else:
                break

        upper.append(i)

    # Remove duplicated endpoints.
    lower.pop()
    upper.pop()

    hull = lower + upper

    return hull


def hull_edges(hull):
    """
    Return the cyclic edges of a convex hull.

    For a 2-point hull, returns one undirected edge.

    For a polygon, returns cyclic directed edges.
    """

    hull = list(hull)

    n = len(hull)

    if n < 2:
        return []

    if n == 2:
        return [
            (hull[0], hull[1])
        ]

    edges = []

    for i in range(n):

        u = hull[i]

        v = hull[
            (i + 1) % n
        ]

        edges.append(
            (u, v)
        )

    return edges


def is_counterclockwise(points, hull):
    """
    Check that a polygon hull is counterclockwise.

    For a hull containing fewer than 3 vertices,
    returns True because orientation is undefined.
    """

    if len(hull) < 3:
        return True

    signed_area_twice = 0.0

    for i in range(len(hull)):

        a = points[hull[i]]

        b = points[
            hull[(i + 1) % len(hull)]
        ]

        signed_area_twice += (
            a.x * b.y
            - b.x * a.y
        )

    return signed_area_twice > 0
