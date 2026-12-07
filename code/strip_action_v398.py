"""Strip bound for the square-angle upper spectral value and exact PL controls."""
import json
from fractions import Fraction as Q
from math import ceil, floor

from angular_windows_v328_v330 import area, arctan_enclosure
from global_controls_v397 import chamber
from polygon_orbit_census_v223 import census_polygon, pt
from residue_census_v331 import residue_distance


def strip_enclosure(width, height, terms=16):
    """Enclose the integrated angular bound using a containing rectangle."""
    w, h = sorted((Q(width), Q(height)), reverse=True)
    if h <= 0:
        raise ValueError("bounding rectangle needs two positive sides")
    lo, hi = arctan_enclosure(h/w, terms)
    return tuple(((w*w+h*h)*a+h*(w-h))/2 for a in (lo, hi))


def decimals(q, digits=6):
    """Outward base-ten integer bounds in units of 10**(-digits)."""
    return [floor(q*10**digits), ceil(q*10**digits)]


def analyze(polygon):
    points = [pt(x,y) for x,y in polygon]
    census = census_polygon(points)
    w,h = [max(t)-min(t) for t in zip(*polygon)]
    A = area(polygon)
    lo,hi = strip_enclosure(w,h)
    rows = []
    for square in census.squares:
        vertices = [(p.x,p.y) for p in square.vertices]
        delta = residue_distance(polygon,vertices)
        upper_action = A-delta
        if lo < upper_action <= hi:
            raise ArithmeticError("increase arctan precision to classify this action")
        rows.append({"side_squared":str(square.side_squared),
                     "upper_action":str(upper_action),
                     "allowed":upper_action <= lo,
                     "contacts_on_vertices":square.has_polygon_vertex})
    rows.sort(key=lambda row:Q(row["side_squared"]))
    return {"area":str(A), "width":str(w), "height":str(h),
            "bound_millionths":[decimals(lo)[0],decimals(hi)[1]],
            "charts":census.checked_edge_charts, "singular_charts":census.singular_charts,
            "squares":rows}


if __name__ == "__main__":
    import sys
    scales = [int(s) for s in sys.argv[1:]] or [1,4,16,64]
    print(json.dumps({s:analyze(chamber(s)) for s in scales},indent=2))
