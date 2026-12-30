from dataclasses import dataclass
from typing import Optional
import math


@dataclass(frozen=True)
class Point:
    """
    Represents a point in the 2D plane.

    Attributes:
        x: x-coordinate
        y: y-coordinate
        id: unique identifier for the point
    """

    x: float
    y: float
    id: int = 0

    def __repr__(self):
        return f"Point(id={self.id}, x={self.x}, y={self.y})"


# ---------------------------------------------------------
# 1. Euclidean distance
# ---------------------------------------------------------

def distance_squared(p: Point, q: Point) -> float:
    """
    Returns the squared Euclidean distance between two points.
    """

    dx = p.x - q.x
    dy = p.y - q.y

    return dx * dx + dy * dy


def distance(p: Point, q: Point) -> float:
    """
    Returns the Euclidean distance between two points.
    """

    return math.sqrt(distance_squared(p, q))


# ---------------------------------------------------------
# 2. Orientation test
# ---------------------------------------------------------

def orientation(a: Point, b: Point, c: Point) -> float:
    """
    Determines the orientation of three points.

    Returns:
        Positive: counterclockwise
        Negative: clockwise
        Zero: collinear
    """

    return (
        (b.x - a.x) * (c.y - a.y)
        -
        (b.y - a.y) * (c.x - a.x)
    )


def orientation_sign(
    a: Point,
    b: Point,
    c: Point,
    eps: float = 1e-12
) -> int:
    """
    Returns the sign of the orientation determinant.

    1  = counterclockwise
    -1 = clockwise
    0  = approximately collinear
    """

    value = orientation(a, b, c)

    if value > eps:
        return 1

    if value < -eps:
        return -1

    return 0


# ---------------------------------------------------------
# 3. Point-in-circumcircle test
# ---------------------------------------------------------

def incircle_determinant(
    a: Point,
    b: Point,
    c: Point,
    d: Point
) -> float:
    """
    Computes the incircle determinant.

    Assumes a, b, c are counterclockwise.

    Positive:
        d lies inside the circumcircle of triangle abc.

    Negative:
        d lies outside.

    Zero:
        d lies on the circumcircle.
    """

    ax = a.x - d.x
    ay = a.y - d.y

    bx = b.x - d.x
    by = b.y - d.y

    cx = c.x - d.x
    cy = c.y - d.y

    a_squared = ax * ax + ay * ay
    b_squared = bx * bx + by * by
    c_squared = cx * cx + cy * cy

    determinant = (
        a_squared * (bx * cy - by * cx)
        -
        b_squared * (ax * cy - ay * cx)
        +
        c_squared * (ax * by - ay * bx)
    )

    return determinant


def point_in_circumcircle(
    a: Point,
    b: Point,
    c: Point,
    d: Point,
    eps: float = 1e-12
) -> bool:
    """
    Determines whether d is inside the circumcircle of abc.

    The triangle abc must be counterclockwise.
    """

    det = incircle_determinant(a, b, c, d)

    return det > eps


# ---------------------------------------------------------
# 4. Circumcenter
# ---------------------------------------------------------

def circumcenter(
    a: Point,
    b: Point,
    c: Point
) -> Optional[Point]:
    """
    Computes the circumcenter of triangle abc.

    Returns None if the three points are collinear.
    """

    denominator = 2.0 * (
        a.x * (b.y - c.y)
        +
        b.x * (c.y - a.y)
        +
        c.x * (a.y - b.y)
    )

    if abs(denominator) < 1e-12:
        return None

    a_squared = a.x * a.x + a.y * a.y
    b_squared = b.x * b.x + b.y * b.y
    c_squared = c.x * c.x + c.y * c.y

    ux = (
        a_squared * (b.y - c.y)
        +
        b_squared * (c.y - a.y)
        +
        c_squared * (a.y - b.y)
    ) / denominator

    uy = (
        a_squared * (c.x - b.x)
        +
        b_squared * (a.x - c.x)
        +
        c_squared * (b.x - a.x)
    ) / denominator

    return Point(ux, uy)


# ---------------------------------------------------------
# 5. Collinearity test
# ---------------------------------------------------------

def are_collinear(
    a: Point,
    b: Point,
    c: Point,
    eps: float = 1e-12
) -> bool:
    """
    Returns True if three points are approximately collinear.
    """

    return abs(orientation(a, b, c)) < eps


# ---------------------------------------------------------
# 6. Normalize triangle orientation
# ---------------------------------------------------------

def make_ccw(
    a: Point,
    b: Point,
    c: Point
):
    """
    Returns triangle vertices in counterclockwise order.

    If the triangle is clockwise, b and c are swapped.
    """

    if orientation(a, b, c) < 0:
        return a, c, b

    return a, b, c