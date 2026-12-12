"""Independent integer replay of the v411 tile witnesses, without the search."""
import csv
from fractions import Fraction as Q
from pathlib import Path

from polygon_orbit_census_v223 import pt, validate_jordan_polygon


def require(condition, message):
    if not condition:
        raise ValueError(message)


def edges(poly):
    return zip(poly, poly[1:]+poly[:1])


def crosses(a,b,o):
    x,y = a[0]-o[0], a[1]-o[1]
    u,v = b[0]-o[0], b[1]-o[1]
    return (y>0) != (v>0) and (x*v-y*u)*(v-y)>0


def interior(poly,p):
    x,y = p
    count = 0
    for a,b in edges(poly):
        if (min(a[0],b[0]) <= x <= max(a[0],b[0]) and
                min(a[1],b[1]) <= y <= max(a[1],b[1])):
            return False
        count += crosses(a,b,p)
    return count%2 == 1


def rect(a,b):
    return (min(a[0],b[0]),max(a[0],b[0]),min(a[1],b[1]),max(a[1],b[1]))


def gap(p,q):
    l,h,b,t = p
    L,H,B,T = q
    return max(0,l-H,L-h), max(0,b-T,B-t)


def completed(a,d):
    x,y = a
    u,v = d
    return (x+v-y, y+x-u), (u+v-y, v+x-u)


def verify(polygon, size, row):
    """Units are sixteenths. Rebuild the interfaces and count quadrant changes."""
    m = int(row['mesh'])
    require(m in (4,8,16) and 2 <= size and int(row['i']) == size, "scale")
    target = 2*(8*size-1)**2
    require(Q(row['side2_floor'])*256 == target, "wrong floor")
    cut = row['method'] == 'cut'
    require(cut or row['method'] == 'local', "no witness")
    validate_jordan_polygon([pt(x,y) for x,y in polygon])
    require(all(int(u)==u for v in polygon for u in v), "lattice")
    poly = [(16*int(x),16*int(y)) for x,y in polygon]
    walls = [rect(a,b) for a,b in edges(poly)]
    points = []
    for a,b in edges(poly):
        dx,dy = b[0]-a[0],b[1]-a[1]
        require(not dx*dy, "axis edges")
        steps = abs(dx+dy)*m//16
        points.extend((a[0]+dx*i//steps,a[1]+dy*i//steps) for i in range(steps))
    n = len(points)
    marked = set()
    for token in row["tiles"].split():
        bounds = token.split("-")
        require(len(bounds) <= 2 and all(x.isdecimal() for x in bounds), "tile format")
        first, last = int(bounds[0]), int(bounds[-1])
        require(0 <= first <= last < n*n, "tile number")
        marked.update(range(first,last+1))

    if cut:
        o = tuple(16*Q(row[k]) for k in ("center_x","center_y"))
        require(interior(poly,o), "center outside")
        for wall in walls:
            x,y = gap(rect(o,o),wall)
            require(max(0,x-1)**2+max(0,y-1)**2 >= target//2, "disk clearance")
        prefix = [0]
        for a,b in edges(points):
            prefix.append(prefix[-1] ^ crosses(a,b,o))

    tiles = [rect(a,b) for a,b in edges(points)]
    boundary = set()
    # Take the mod-two boundary of the proposed chain. For a moving
    # angle cut add the two fundamental seams from the angular lifts.
    if cut:
        for i in range(n):
            boundary.update(((0,0,i),(1,i,0)))
    for k in marked:
        i,j = divmod(k,n)
        boundary.symmetric_difference_update(((0,i,j),(0,(i+1)%n,j),
                                              (1,i,j),(1,i,(j+1)%n)))
    for k in (range(n*n) if cut else marked):
        i,j = divmod(k,n)
        x,y = gap(tiles[i],tiles[j])
        if max(0,x-2)**2+max(0,y-2)**2 < target:
            require(cut, "short tile in local chain")
            required = prefix[i]^prefix[j]^crosses(points[j],points[i],o)
            require(required == (k in marked), "incorrect angular lift on short tile")

    total = 0
    for axis,i,j in boundary:
        p,q = completed(points[i],points[j])
        u,v = completed(points[(i+axis)%n],points[(j+1-axis)%n])
        # If either signed coordinate is safe, its sign cannot change.
        # Count using the positive SECOND ray, independently of the search.
        if all(max(gap(rect(q,v),wall)) > 4 for wall in walls):
            if interior(poly,q):
                total += interior(poly,p) != interior(poly,u)
        else:
            require(all(max(gap(rect(p,u),wall)) > 4 for wall in walls), "unsafe edge")
    require(total%2 == 1-int(cut), "incorrect residual winding")
    return len(boundary)


def replay():
    from terrain_replay_v341 import fixtures
    path = Path(__file__).resolve().parents[1]/"results/v411/pair-cuts.csv"
    counts = {'cut':0,'local':0}
    total = 0
    with path.open() as f:
        for row,(kind,seed,_,_,_,i,poly) in zip(csv.DictReader(f),fixtures(),strict=True):
            require((kind,str(seed)) == (row['kind'],row['seed']), "fixture mismatch")
            total += verify(poly,i,row)
            counts[row['method']] += 1
    return counts,total


if __name__ == "__main__":
    print(replay())
