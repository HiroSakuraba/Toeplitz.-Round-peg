"""Finite controls for the two global proposals in the v396+ brief."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from random import Random
import json

from angular_windows_v328_v330 import area, pi_enclosure, radius_squared
from floer_grading_v331 import Grader
from residue_census_v331 import certify, float_search, perturbed


def chamber(scale):
    """Big rectangle with a fixed small annex midway along the right wall."""
    left, bottom, top = 30-90*scale, 15-15*scale, 15+15*scale
    vertices = [(left,bottom),(30,bottom),(30,13),(32,13),(32,11),(38,11),
                (38,19),(32,19),(32,16),(30,16),(30,top),(left,top)]
    return perturbed([(Q(x),Q(y)) for x,y in vertices], Q(1,100), 1)


def grading_control(scale):
    polygon = chamber(scale)
    charts = float_search(polygon, qmax2=100)[0]
    squares, _ = certify(polygon, charts, Q(100))
    grader = Grader(polygon)
    total = area(polygon)
    upper = min(total, pi_enclosure(24)[0]*radius_squared(polygon)/2)
    witnesses = []
    for square, _ in squares.values():
        side2 = sum((a-b)**2 for a,b in zip(square[0],square[1]))
        for generator, action in zip(grader.square_generators(square),grader.par.square_actions(square)):
            if total/2 < action < upper and grader.grading(*generator) == 2:
                witnesses.append({"side_squared":str(side2), "action":float(action),
                                  "vertices":[[str(x),str(y)] for x,y in square]})
    if not witnesses:
        raise ArithmeticError("no witnesses found")
    return {"scale":scale, "area":str(total), "disk_radius_lower":15*scale-1,
            "witnesses":sorted(witnesses,key=lambda w:w["vertices"])}


def grid_control(samples=256):
    rng = Random(397)
    best = {}
    for n in (3,4):
        record = None
        accepted = 0
        while accepted < samples:
            r = rng.randrange(5,12)
            cuts = sorted(rng.sample([k for k in range(-r+1,r) if k],n-1))
            if not cuts[0] < 0 < cuts[-1]:
                continue
            xs = [-r-rng.randrange(3),*cuts,r+rng.randrange(3)]
            roof, depth = [], []
            for a,b in zip(xs,xs[1:]):
                dist = max(0,a,-b)
                z = r*r-dist*dist
                h = isqrt(z)
                minimum = h + (h*h < z)
                roof.append(rng.randint(minimum,r))
                depth.append(rng.randint(minimum,r))
            if any(a==b for heights in (roof,depth) for a,b in zip(heights,heights[1:])):
                continue
            boundary = set()
            def vertical(x,y,z):
                boundary.update((x,j) for j in range(min(y,z),max(y,z)+1))
            for i,(a,b) in enumerate(zip(xs,xs[1:])):
                boundary.update((x,y) for x in range(a,b+1) for y in (roof[i],-depth[i]))
                if i:
                    vertical(a,roof[i-1],roof[i])
                    vertical(a,-depth[i-1],-depth[i])
            vertical(xs[0],-depth[0],roof[0])
            vertical(xs[-1],-depth[-1],roof[-1])
            maximum = 0
            for (x,y),(u,v) in combinations(sorted(boundary),2):
                dx,dy = u-x,v-y
                for sign in (-1,1):
                    if ((x-sign*dy,y+sign*dx) in boundary and
                        (u-sign*dy,v+sign*dx) in boundary):
                        maximum = max(maximum,dx*dx+dy*dy)
            ratio2 = Q(maximum,r*r)
            if record is None or ratio2 < record[0]:
                record = (ratio2, {"cuts":xs,"roof":roof,"depth":depth,
                                   "radius":r,"max_side_squared":maximum})
            accepted += 1
        best[str(4*n)] = {"samples":accepted,"min_squared_ratio":str(record[0]),**record[1]}
    return best


if __name__ == "__main__":
    print(json.dumps({"graded_annex":[grading_control(s) for s in (1,4,16,64)],
                      "grid_disk":grid_control()},indent=2))
