from src.geometry import orientation


def lower_chain(points, indices):
    """
    Return the lower convex hull chain from left to right.

    For points sharing the same x-coordinate, retain the
    lowest point because only that point can contribute to
    the lower boundary.
    """
    ordered = sorted(
        set(indices),
        key=lambda i: (points[i].x, points[i].y, i)
    )

    if len(ordered) <= 1:
        return ordered

    # For each x-coordinate, retain the lowest point.
    unique_x = []

    for index in ordered:
        if not unique_x:
            unique_x.append(index)
            continue

        previous = unique_x[-1]

        if points[index].x == points[previous].x:
            # Sorted by y, so the first point is the lowest.
            continue

        unique_x.append(index)

    if len(unique_x) <= 2:
        return unique_x

    chain = []

    for index in unique_x:
        while len(chain) >= 2:
            turn = orientation(
                points[chain[-2]],
                points[chain[-1]],
                points[index]
            )

            if turn <= 0:
                chain.pop()
            else:
                break

        chain.append(index)

    return chain


def find_lower_common_tangent(points, left_hull, right_hull):
    """
    Correctness-oriented reference implementation.

    Returns:
        (left_vertex_index, right_vertex_index)

    The returned edge connects the lower boundaries of the
    left and right convex hulls.

    This implementation is NOT the final linear-time tangent
    algorithm.
    """

    if not left_hull or not right_hull:
        raise ValueError("Both hulls must contain at least one point.")

    # Combine hull vertices.
    combined = list(left_hull) + list(right_hull)

    # Compute the lower chain of the combined hull.
    chain = lower_chain(points, combined)

    left_set = set(left_hull)
    right_set = set(right_hull)

    candidates = []

    # Look for edges connecting a vertex from each hull.
    for i in range(len(chain) - 1):
        a = chain[i]
        b = chain[i + 1]

        if a in left_set and b in right_set:
            candidates.append((a, b))

        elif a in right_set and b in left_set:
            candidates.append((b, a))

    if not candidates:
        raise ValueError(
            "Could not find a cross-hull edge on the lower chain. "
            "Check whether the two subsets are properly separated "
            "or whether degenerate input is present."
        )

    # For the usual left-to-right split, there should generally
    # be one cross-hull edge on the lower chain.
    #
    # In ambiguous/degenerate cases, choose the candidate whose
    # midpoint has the smallest y-coordinate.
    def candidate_key(edge):
        a, b = edge

        midpoint_y = (
            points[a].y + points[b].y
        ) / 2.0

        return (
            midpoint_y,
            points[a].x,
            points[a].y,
            points[b].x,
            points[b].y,
        )

    return min(candidates, key=candidate_key)

def upper_chain(points, indices):
    """
    Return the upper convex hull chain from left to right.

    For points sharing the same x-coordinate, retain the
    highest point because only that point can contribute
    to the upper boundary.
    """
    ordered = sorted(
        set(indices),
        key=lambda i: (points[i].x, points[i].y, i)
    )

    if len(ordered) <= 1:
        return ordered

    # For each x-coordinate, retain the highest point.
    unique_x = []

    for index in ordered:
        if not unique_x:
            unique_x.append(index)
            continue

        previous = unique_x[-1]

        if points[index].x == points[previous].x:
            # Sorted by y, so replace the previous point
            # with the higher point.
            unique_x[-1] = index
            continue

        unique_x.append(index)

    if len(unique_x) <= 2:
        return unique_x

    chain = []

    for index in unique_x:
        while len(chain) >= 2:
            turn = orientation(
                points[chain[-2]],
                points[chain[-1]],
                points[index]
            )

            # Remove counterclockwise and collinear turns.
            if turn >= 0:
                chain.pop()
            else:
                break

        chain.append(index)

    return chain


def find_upper_common_tangent(points, left_hull, right_hull):
    """
    Correctness-oriented reference implementation.

    Returns:
        (left_vertex_index, right_vertex_index)

    The returned edge connects the upper boundaries of
    the left and right convex hulls.

    This is NOT the final linear-time tangent algorithm.
    """

    if not left_hull or not right_hull:
        raise ValueError("Both hulls must contain at least one point.")

    combined = list(left_hull) + list(right_hull)

    chain = upper_chain(points, combined)

    left_set = set(left_hull)
    right_set = set(right_hull)

    candidates = []

    for i in range(len(chain) - 1):
        a = chain[i]
        b = chain[i + 1]

        if a in left_set and b in right_set:
            candidates.append((a, b))

        elif a in right_set and b in left_set:
            candidates.append((b, a))

    if not candidates:
        raise ValueError(
            "Could not find a cross-hull edge on the upper chain. "
            "Check whether the two subsets are properly separated "
            "or whether degenerate input is present."
        )

    def candidate_key(edge):
        a, b = edge

        midpoint_y = (
            points[a].y + points[b].y
        ) / 2.0

        return (
            -midpoint_y,
            points[a].x,
            points[a].y,
            points[b].x,
            points[b].y,
        )

    return max(
        candidates,
        key=lambda edge: (
            (points[edge[0]].y + points[edge[1]].y) / 2.0,
            -points[edge[0]].x,
            -points[edge[1]].x,
        )
    )

def validate_common_tangent(
    points,
    left_hull,
    right_hull,
    tangent,
    tangent_type,
    epsilon=1e-9
):
    """
    Verify that a candidate tangent is a supporting line
    for both convex hulls.

    For a lower tangent, all hull vertices must be on or
    above the directed line from left to right.

    For an upper tangent, all hull vertices must be on or
    below that directed line.
    """

    a, b = tangent

    if a not in left_hull or b not in right_hull:
        return False

    p = points[a]
    q = points[b]

    for index in list(left_hull) + list(right_hull):
        r = points[index]

        turn = orientation(p, q, r)

        if tangent_type == "lower":
            if turn < -epsilon:
                return False

        elif tangent_type == "upper":
            if turn > epsilon:
                return False

        else:
            raise ValueError(
                "tangent_type must be 'lower' or 'upper'"
            )

    return True