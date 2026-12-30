
"""
Independent brute-force Voronoi reference using half-plane clipping.

This implementation is intended for small datasets (up to 200 sites).
It does not use the Delaunay triangulation.
"""


def get_xy(point):
    if hasattr(point, "x") and hasattr(point, "y"):
        return float(point.x), float(point.y)

    return float(point[0]), float(point[1])


def remove_duplicate_vertices(polygon, tolerance):
    """Remove consecutive duplicate polygon vertices."""
    if not polygon:
        return []

    result = []

    for point in polygon:
        if not result:
            result.append(point)
            continue

        dx = point[0] - result[-1][0]
        dy = point[1] - result[-1][1]

        if dx * dx + dy * dy > tolerance * tolerance:
            result.append(point)

    if len(result) > 1:
        dx = result[0][0] - result[-1][0]
        dy = result[0][1] - result[-1][1]

        if dx * dx + dy * dy <= tolerance * tolerance:
            result.pop()

    return result


def clip_polygon(polygon, a, b, c, tolerance):
    """
    Clip a polygon against the half-plane:

        a*x + b*y <= c

    Uses the Sutherland-Hodgman polygon clipping algorithm.
    """
    if not polygon:
        return []

    output = []

    previous = polygon[-1]
    previous_value = (
        a * previous[0] + b * previous[1] - c
    )
    previous_inside = previous_value <= tolerance

    for current in polygon:
        current_value = (
            a * current[0] + b * current[1] - c
        )
        current_inside = current_value <= tolerance

        if current_inside != previous_inside:
            denominator = previous_value - current_value

            if denominator != 0:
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
        previous_inside = current_inside

    return remove_duplicate_vertices(output, tolerance)


def brute_force_voronoi(points):
    """
    Construct bounded Voronoi cells by clipping a rectangle
    against every other site's perpendicular-bisector half-plane.

    Returns:
        List of polygons, one for each input site.
    """
    coordinates = [get_xy(point) for point in points]

    if len(set(coordinates)) != len(coordinates):
        raise ValueError("Duplicate sites are not supported.")

    if not coordinates:
        return []

    xs = [p[0] for p in coordinates]
    ys = [p[1] for p in coordinates]

    span = max(
        max(xs) - min(xs),
        max(ys) - min(ys),
        1.0,
    )

   # Larger clipping window to capture distant Voronoi boundaries.
    margin = 100.0 * span + 1.0

    xmin = min(xs) - margin
    xmax = max(xs) + margin
    ymin = min(ys) - margin
    ymax = max(ys) + margin

    initial_polygon = [
        (xmin, ymin),
        (xmax, ymin),
        (xmax, ymax),
        (xmin, ymax),
    ]

    cells = []

    for i, pi in enumerate(coordinates):
        polygon = initial_polygon[:]

        for j, pj in enumerate(coordinates):
            if i == j:
                continue

            # Points x closer to pi than pj satisfy:
            #
            # 2(pj - pi) . x <= |pj|^2 - |pi|^2

            a = 2.0 * (pj[0] - pi[0])
            b = 2.0 * (pj[1] - pi[1])

            c = (
                pj[0] ** 2 + pj[1] ** 2
                - pi[0] ** 2 - pi[1] ** 2
            )

            tolerance = (
                1e-12
                * max(abs(a), abs(b), abs(c), span, 1.0)
            )

            polygon = clip_polygon(
                polygon,
                a,
                b,
                c,
                tolerance,
            )

            if not polygon:
                break

        cells.append(polygon)

    return cells




def extract_voronoi_adjacencies(
    points,
    cells,
    distance_tolerance=1e-9,
):
    """
    Extract genuine Voronoi adjacencies from clipped cell polygons.

    A polygon edge is accepted only if its two endpoints and
    midpoint are all on the nearest-site bisector of the same
    pair of sites.

    This prevents clipping-window edges from being mistaken
    for Voronoi boundaries.
    """

    adjacencies = set()

    def squared_distance(a, b):
        return (
            (a[0] - b[0]) ** 2
            + (a[1] - b[1]) ** 2
        )

    def is_nearest_tie(position, i, j):
        distances = [
            squared_distance(position, site)
            for site in points
        ]

        di = distances[i]
        dj = distances[j]
        minimum = min(distances)

        scale = max(1.0, di, dj, minimum)
        tolerance = distance_tolerance * scale

        return (
            abs(di - dj) <= tolerance
            and abs(di - minimum) <= tolerance
            and abs(dj - minimum) <= tolerance
        )

    for site_index, polygon in enumerate(cells):

        if len(polygon) < 2:
            continue

        for k in range(len(polygon)):
            p1 = polygon[k]
            p2 = polygon[(k + 1) % len(polygon)]

            dx = p2[0] - p1[0]
            dy = p2[1] - p1[1]

            if dx * dx + dy * dy <= 1e-18:
                continue

            midpoint = (
                (p1[0] + p2[0]) / 2.0,
                (p1[1] + p2[1]) / 2.0,
            )

            for other_index in range(len(points)):

                if other_index == site_index:
                    continue

                # A real Voronoi boundary must remain on the
                # same nearest-site bisector along the edge.
                if (
                    is_nearest_tie(p1, site_index, other_index)
                    and is_nearest_tie(p2, site_index, other_index)
                    and is_nearest_tie(midpoint, site_index, other_index)
                ):
                    adjacencies.add(
                        tuple(sorted((site_index, other_index)))
                    )

    return adjacencies

