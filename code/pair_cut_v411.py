"""Two-point parity cuts for v411. Axis-aligned lattice polygons only.

Grid arithmetic uses bounded int64 arrays. Input clearance and the center
are checked over the rationals. Error is fixed at 1/16 in the input axes.
"""
from fractions import Fraction as Q
import csv
import sys

import numpy as np

from convex_shell_v307 import inside, pairs
from polygon_orbit_census_v223 import pt, validate_jordan_polygon
from radial_degree_v407 import _centers


def _vertices(polygon, mesh):
    if mesh not in (4, 8, 16):
        raise ValueError("subdivide each unit into 4, 8 or 16 steps")
    loop = validate_jordan_polygon([pt(*p) for p in polygon])
    if any(u.denominator != 1 or abs(u) > 64 for p in loop for u in (p.x,p.y)):
        raise ValueError("expected integer vertices in [-64,64]^2")
    vertices = []
    for p,q in pairs(loop):
        x,y = int(p.x)*mesh, int(p.y)*mesh
        dx,dy = int(q.x-p.x)*mesh, int(q.y-p.y)*mesh
        if dx*dy:
            raise ValueError("expected rectilinear edges")
        n = abs(dx+dy)
        if len(vertices)+n > 4096:
            raise ValueError("too many boundary intervals")
        vertices.extend((x+j*(dx//n), y+j*(dy//n)) for j in range(n))
    return loop, np.array(vertices, dtype=np.int64)


def _fields(points, mesh):
    """Boundary tube at lattice sites and strict interior on the reference."""
    x,y = points.T
    offset = points.min(axis=0)-mesh
    w,h = points.max(axis=0)-offset+mesh+1
    X,Y = (points-offset).T
    occupied = np.zeros((w,h), dtype=bool)
    occupied[X,Y] = True
    # Winding parity by horizontal ray, half-open at the upper endpoint.
    dy = np.roll(Y,-1)-Y
    crossings = np.zeros_like(occupied)
    vertical = dy != 0
    np.logical_xor.at(crossings, (X[vertical], (Y+np.minimum(0,dy))[vertical]), True)
    interior = (np.cumsum(crossings, axis=0)%2 == 1) & ~occupied
    reach = mesh//4  # 4e includes the motion of both trial points and boundary
    tube = np.zeros_like(occupied)
    for i in range(-reach,reach+1):
        for j in range(-reach,reach+1):
            tube[X+i,Y+j] = True

    def lookup(a,b):
        # Clipping to the exterior frame is safe for both fields.
        aa = np.clip(a-offset[0],0,w-1)
        bb = np.clip(b-offset[1],0,h-1)
        return tube[aa,bb], interior[aa,bb]
    return lookup


def _edge_bits(p, q, axis):
    """The bounding box of each moving point has lattice spans at most one."""
    def status(field):
        x,y,tube,positive,lookup = field
        X,Y = np.roll(x,-1,axis),np.roll(y,-1,axis)
        risky = tube | np.roll(tube,-1,axis) | lookup(x,Y)[0] | lookup(X,y)[0]
        return risky,positive
    bp,ip = status(p)
    bq,iq = status(q)
    # Count hits of the ray slightly above the positive first axis.
    return bp & bq, (~bp & ip & (iq ^ np.roll(iq,-1,axis)))


def _constraints(v, mesh, size):
    lookup = _fields(v, mesh)
    x,y = v.T
    dx,dy = x[None,:]-x[:,None], y[None,:]-y[:,None]
    def field(x,y):
        return x,y,*lookup(x,y),lookup
    P = field(x[:,None]+dy, y[:,None]-dx)
    Qc = field(x[None,:]+dy, y[None,:]-dx)
    # Edge at (i,j) on axis 1 separates cells (i-1,j) and (i,j).
    bad0,h0 = _edge_bits(P,Qc,1)
    bad1,h1 = _edge_bits(P,Qc,0)
    coeff = h0 ^ np.roll(h0,-1,0) ^ h1 ^ np.roll(h1,-1,1)
    const = int((int(h0[0,:].sum())+int(h1[:,0].sum()))%2)
    # A short tile has some endpoint pair in the two padded boxes below
    # the target. Work in sixteenths of a mesh step.
    def gap(z):
        lo = np.minimum(z,np.roll(z,-1))*16-mesh
        hi = np.maximum(z,np.roll(z,-1))*16+mesh
        return np.maximum(0,np.maximum(lo[:,None]-hi[None,:],lo[None,:]-hi[:,None]))
    short = 2*(gap(x)**2+gap(y)**2) < ((16*size-2)*mesh)**2
    return short.ravel(), coeff.ravel(), const, bad0, bad1


def _blocks(bad0, bad1, coeff):
    """Each unsafe edge prescribes a bit difference between neighboring tiles."""
    n = len(bad0)
    graph = {}
    for axis,bad in enumerate((bad0,bad1)):
        for i,j in zip(*np.nonzero(bad)):
            u = int(i*n+j)
            v = int((i-1)%n*n+j if axis == 0 else i*n+(j-1)%n)
            bit = int((i if axis == 0 else j)==0)
            graph.setdefault(u,[]).append((v,bit))
            graph.setdefault(v,[]).append((u,bit))
    for u in np.flatnonzero(coeff):
        graph.setdefault(int(u),[])
    while graph:
        root = next(iter(graph))
        stack, values = [root], {root:0}
        while stack:
            u = stack.pop()
            for v,b in graph.pop(u):
                val = values[u]^b
                if v in values:
                    if values[v] != val:
                        yield None
                        return
                else:
                    values[v] = val
                    stack.append(v)
        yield np.fromiter(values,dtype=int),np.fromiter(values.values(),dtype=bool)


def _forced_bits(v, center, mesh, ids):
    """Parity of the nearest integer to the lifted angular difference / 2pi."""
    x,y = (v*8 - np.array([int(8*center.x)*mesh,int(8*center.y)*mesh])).T
    X,Y = np.roll(x,-1), np.roll(y,-1)
    wraps = ((y>0)!=(Y>0)) & (x>0) & (X>0)
    lift = np.r_[False,np.cumsum(wraps[:-1])%2==1]
    i,j = ids//len(v), ids%len(v)
    cross = x[i]*y[j]-y[i]*x[j]
    # Principal arguments in (0,2pi]. On the negative axis take angle pi.
    upper = (y>0) | ((y==0) & (x<0))
    over = ((upper[i] & ~upper[j] & (cross<0)) |
            (~upper[i] & upper[j] & (cross>0)))
    return lift[i]^lift[j]^over


def _encode(ids):
    """Closed runs of tile numbers, flattened in row-major order."""
    out = []
    for k in sorted(map(int, ids)):
        if out and out[-1][1]+1 == k:
            out[-1][1] = k
        else:
            out.append([k,k])
    return " ".join(str(a) if a == b else f"{a}-{b}" for a,b in out)


def search(polygon, size, mesh=4):
    """First passing eighth-grid center at radius size/2-1/16. None is inconclusive."""
    if not isinstance(size,int) or not 2 <= size <= 128:
        raise ValueError("integer size between 2 and 128 required")
    loop,v = _vertices(polygon,mesh)
    short,coeff,const,bad0,bad1 = _constraints(v,mesh,size)
    chains, blocks = [], []
    for block in _blocks(bad0,bad1,coeff):
        if block is None:
            return None
        ids,relative = block
        blocks.append(block)
        parity = int(coeff[ids].sum())%2
        const ^= int((coeff[ids] & relative).sum())%2
        fixed = short[ids]
        if fixed.any():
            chains.append((ids[fixed],relative[fixed],parity))
        elif parity:
            return ("local",None,_encode(ids))
    if not chains:
        return None
    idx = np.concatenate([a for a,b,c in chains])
    rel = np.concatenate([b for a,b,c in chains])
    starts = np.cumsum([0]+[len(a) for a,b,c in chains[:-1]])
    mult = np.array([c for a,b,c in chains],dtype=bool)
    for _,p in _centers(loop,size):
        if not inside(p,loop):
            continue
        values = _forced_bits(v,p,mesh,idx)^rel
        if not np.array_equal(np.minimum.reduceat(values,starts),
                              np.maximum.reduceat(values,starts)):
            continue
        if (const+int((values[starts] & mult).sum()))%2 == 0:
            color = _forced_bits(v,p,mesh,np.arange(len(short)))
            for ids,relative in blocks:
                fixed = short[ids]
                if fixed.any():
                    root = (color[ids]^relative)[fixed][0]
                else:
                    root = np.count_nonzero(color[ids]^relative)*2 > len(ids)
                color[ids] = relative ^ root
            return ("cut",p,_encode(np.flatnonzero(color)))
    return None


def write_report(stream):
    from terrain_replay_v341 import fixtures

    out = csv.writer(stream, lineterminator="\n")
    out.writerow(("kind","seed","i","mesh","method","center_x","center_y","side2_floor","tiles"))
    for kind, seed, _, _, _, size, polygon in fixtures():
        for mesh in (4,8):
            result = search(polygon,size,mesh)
            if result:
                method,p,tiles = result
                out.writerow((kind,seed,size,mesh,method,p.x if p else "",p.y if p else "",
                              (Q(size)-Q(1,8))**2/2,tiles))
                break
        else:
            out.writerow((kind,seed,size)+("",)*6)


if __name__ == "__main__":
    write_report(sys.stdout)
