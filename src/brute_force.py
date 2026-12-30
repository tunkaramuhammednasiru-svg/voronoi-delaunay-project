from src.geometry import Point


def clip_polygon(polygon, A, B, C, eps=1e-10):
    """
    Clips a polygon against the half-plane:

        A*x + B*y <= C

    Uses the Sutherland-Hodgman polygon clipping algorithm.

    polygon:
        List of (x, y) tuples.

    Returns:
        The clipped polygon.
    """

    if not polygon:
        return []

    result = []

    def signed_value(point):
        x, y = point

        return A * x + B * y - C

    def inside(point):
        return signed_value(point) <= eps

    def intersection(p1, p2):
        """
        Computes intersection between segment p1-p2
        and the clipping line A*x+B*y=C.
        """

        f1 = signed_value(p1)
        f2 = signed_value(p2)

        denominator = f1 - f2

        if abs(denominator) < eps:
            return p1

        t = f1 / denominator

        x = p1[0] + t * (p2[0] - p1[0])
        y = p1[1] + t * (p2[1] - p1[1])

        return (x, y)

    previous = polygon[-1]

    for current in polygon:

        previous_inside = inside(previous)
        current_inside = inside(current)

        # Case 1: Both points inside
        if previous_inside and current_inside:

            result.append(current)

        # Case 2: Leaving the clipping region
        elif previous_inside and not current_inside:

            result.append(
                intersection(previous, current)
            )

        # Case 3: Entering the clipping region
        elif not previous_inside and current_inside:

            result.append(
                intersection(previous, current)
            )

            result.append(current)

        # Case 4: Both outside
        # Add nothing.

        previous = current

    return result


def create_bounding_box(points, padding=1.0):
    """
    Creates an initial rectangle surrounding the point set.
    """

    min_x = min(p.x for p in points)
    max_x = max(p.x for p in points)

    min_y = min(p.y for p in points)
    max_y = max(p.y for p in points)

    width = max_x - min_x
    height = max_y - min_y

    scale = max(width, height, 1.0)

    margin = padding * scale

    return [
        (min_x - margin, min_y - margin),
        (max_x + margin, min_y - margin),
        (max_x + margin, max_y + margin),
        (min_x - margin, max_y + margin)
    ]


def voronoi_cell(site, points, bounding_box):
    """
    Computes the clipped Voronoi cell of one site.

    The cell is clipped to the supplied bounding box.
    """

    polygon = list(bounding_box)

    for other in points:

        if other.id == site.id:
            continue

        A = 2.0 * (other.x - site.x)

        B = 2.0 * (other.y - site.y)

        C = (
            other.x * other.x
            + other.y * other.y
            - site.x * site.x
            - site.y * site.y
        )

        polygon = clip_polygon(
            polygon,
            A,
            B,
            C
        )

        if not polygon:
            break

    return polygon


def brute_force_voronoi(points, padding=1.0):
    """
    Computes the Voronoi cells of all sites.

    Returns:
        Dictionary:

        {
            site_id: polygon
        }

    This is a clipped Voronoi diagram.
    """

    if len(points) == 0:
        return {}

    bounding_box = create_bounding_box(
        points,
        padding
    )

    cells = {}

    for site in points:

        cells[site.id] = voronoi_cell(
            site,
            points,
            bounding_box
        )

    return cells