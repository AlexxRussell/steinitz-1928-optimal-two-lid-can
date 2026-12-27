#!/bin/sh
set -eu
export LC_ALL=C
umask 077
cat >polygon <<'END_LID_SOURCE'
"""Rational polygon certificate plus a separate floating point hull calculation.
Run with python3 polygon. No third party dependencies.
Coordinates (x,y) in the exact calculation mean (x, sqrt(3)*y).
"""
from fractions import Fraction as Q
from math import sqrt, isqrt, hypot, pi, cos, sin

N = 16
X = Q(1273, 2000)
Y = Q(1797, 2000)
c = Q(31, 2000)


def point(i):
    t = Q(i, N)
    return (Y+(X-Y-c)*t**2+c*t**4, X*t)


def rotate(p):
    x, y = p
    return ((-x-3*y)/2, (x-y)/2)


def opposite(p):
    return (-p[0], -p[1])


def cross(p, q):
    return p[0]*q[1]-q[0]*p[1]


def root(x):
    scale = 10**12
    a = isqrt(int(x*scale**2))
    assert a*a <= x*scale**2 < (a+1)**2
    return Q(a, scale), Q(a+1, scale)


def exact():
    side = [point(i) for i in range(-N, N)]
    lid = side + list(map(rotate, side)) + list(map(rotate, map(rotate, side)))
    assert point(N) == rotate(point(-N)) and len(set(lid)) == 6*N
    other = list(map(opposite, lid))
    area = mixed = upper = lower = Q(0)
    for p, q in zip(lid, lid[1:]+lid[:1]):
        e = (q[0]-p[0], q[1]-p[1])
        d = cross(p, e)
        assert d > 0
        assert all(cross(v, e) < d for v in lid if v not in (p, q))
        h = [cross(v, e) for v in other]
        f = max(h)
        assert h.count(f) == 1
        area += d/2
        mixed += f/2
        lo, hi = root(e[0]**2+3*e[1]**2+3*(d-f)**2/4)
        lower += lo
        upper += hi
    r, R = root(Q(3))
    v = (4*area+2*mixed)/3
    assert r*v > Q('7.13452')
    assert 2*(R*area+upper) < Q('20.33788')
    lo = (2*(r*area+lower))**3/(R*v)**2
    hi = (2*(R*area+upper))**3/(r*v)**2
    assert Q('165.267') < lo < hi < Q('165.27')
    print('Exact bounds on ratio (rounded for display)', float(lo), float(hi))
    return float(lo), float(hi)


def numerical():
    # Build a point cloud afresh, find its supporting sides by exhaustive
    # comparison, and integrate the triangulated surface by tetrahedra.
    top = []
    for j in range(3):
        a = 2*pi*j/3
        for i in range(-N, N):
            t = i/N
            x, y = .8985-.2775*t*t+.0155*t**4, .6365*sqrt(3)*t
            top.append((x*cos(a)-y*sin(a), x*sin(a)+y*cos(a), 1.))
    bottom = [tuple(-x for x in p) for p in top]
    F = V = 0.
    for ring, far in ((top, bottom), (bottom, top)):
        nside = 0
        for p in ring:
            for q in ring:
                if p == q:
                    continue
                u, v = q[1]-p[1], p[0]-q[0]
                def proj(a):
                    return a[0]*u+a[1]*v
                if max(map(proj, ring)) > proj(p)+1.e-11:
                    continue
                nside += 1
                for z in ((0., 0., p[2]), max(far, key=proj)):
                    e, f = [[b-a for a, b in zip(p, h)] for h in (q, z)]
                    m = [e[i-2]*f[i-1]-e[i-1]*f[i-2] for i in range(3)]
                    F += hypot(*m)/2
                    V += abs(sum(x*y for x, y in zip(m, p)))/6
        assert nside == 6*N
    print('Triangulated F, V, ratio', F, V, F**3/V**2)
    return F**3/V**2


if __name__ == '__main__':
    a, b = exact()
    assert a-1.e-9 < numerical() < b+1.e-9
END_LID_SOURCE
cat >boxes <<'END_LID_SOURCE'
"""Integer certificate for the scalar bounds in proof.md.
All arguments of check_box are closed endpoints, scaled by S.
Products take nonnegative inputs only. Run python3 boxes.
"""
from math import isqrt, prod
from collections import Counter

S = 10**15
pi = 3141592653589793
PI = pi+1
K = 16527*S//100


def lo(*xs):
    assert min(xs) >= 0
    return prod(xs)//S**(len(xs)-1)


def up(*xs):
    assert min(xs) >= 0
    d = S**(len(xs)-1)
    return (prod(xs)+d-1)//d


def down(x, y):
    assert x >= 0 and y > 0
    return x*S//y


def over(x, y):
    assert x >= 0 and y > 0
    return (x*S+y-1)//y


def root(x):
    return isqrt(x*S)+1


def floor_root(x):
    return isqrt(x*S)


def check_box(b, B, t, T):
    # Lower/upper endpoints for b, t are (b,B), (t,T).
    assert (b | B) % 2 == 0
    s, sh = 9*b//2, 9*B//2
    a, C, Ch, D, Dh = 2*b-S, 3*b-S, 3*B-S, S-B, S-b
    j, jh = s-S+2*t, sh-S+2*T
    mh = 3*B
    W = over(K, 2*lo(s,s,s))
    # Upper bound for (j-m)j-36t^2, a concave quadratic in t.
    # The derivative in b is positive throughout this rectangle.
    center32 = 6*B-2*S
    dist = max(0, center32-32*T, 32*t-center32)
    disc = up(sh//3,sh-S) - (sh-S) + over(up(center32,center32),32*S) - lo(dist,dist)//32
    if disc < 0:
        return 'variance', None
    # j/s^2 decreases in s, and the bracket is affine in t.
    deficit = max(over(up(K,s-S+2*x),3*lo(s,s))-4*lo(pi,S+x) for x in (t,T))
    if deficit < 0:
        return 'area', None
    if 3*B//2-S+2*T < 0:
        return 'height', None
    Z2 = over(up(W,deficit),2*pi)
    Z = root(Z2)
    R = down(2*(S+t),root(up(jh,mh)))
    H = over(up(W,root(up(jh,mh))),2*pi)
    J, Y = up(W,jh), up(W,3*B//2-S+2*T)
    var = over(up(W,disc),j)
    c, cl = over(6*T,j), down(6*t,jh)
    energy = 12*up(T,W)
    if J >= 8*S or Z >= S//4 or R <= S or c >= S//3:
        return 'split', None
    rc = over(S,floor_root(S-up(c,c)))
    if R <= 3*up(c,rc):
        return 'split', None

    # Iterate from the two crude bounds on sup |g| and integral g^2.
    G, N = 40*S, 11000*S
    L4 = up(c,root(Y))+root(var)
    L3 = up(c,Y)+up(L4,root(var))
    for _ in range(10):
        G2 = up(G,G)
        r = root(S+G2)
        f = over(r,r+S)
        rp2 = over(up(G2,N)+up(S+G2,L3),3*S+G2)
        rm = over(over(Y+up(f,f,L4,L4),2*S)+up(Z,root(rp2)),R)
        N = up(r+S,rm)
        V = N+energy
        P = 2*PI-2*lo(pi,C,R)+rm
        if P < 0:
            return 'contact', None
        err = up(f,rc,rc,var+2*up(c,root(up(Y,var))))
        e0 = err+up(Z,root(V))
        g0 = over(up(rc,P)+e0,lo(R+D,floor_root(2*pi)))
        g1 = over(err+up(Z,root(V+N)),lo(R,floor_root(pi)))
        G = over(g0,floor_root(2*pi))+over(g1,floor_root(pi))+root(over(3*(energy+up(g0,g0)),4*pi))
    # Use the r bound at entry to the last iteration.
    if (r > 3*S//2 or B >= 640*S//1000 or J >= 72*S//10
            or N >= 61*S//100 or V >= 43*S//10):
        return 'split', None
    errR = up(f,rc,rc,root(Y)+up(c,root(J)),root(var))
    ri = min(rm,over(errR+up(Z,root(rp2+up(r-S,rm)+2*up(PI,rc-S,rc-S))),R))
    hd = over(4*up(Ch,Z2),3*S)+over(up(P+ri,P+ri),lo(pi,C))
    low0 = over(up(e0,e0),2*lo(pi,2*R+D))
    low1 = up(Dh,g1,g1)+over(2*up(P,g1),floor_root(pi))
    # Frequencies at least 2, either together or separating the second.
    high = over(up(over(H,9*S)+up(29*S//100,Z),Y),D)
    e2 = over(err+up(Z,root(V+4*N)),floor_root(pi))
    A2 = over(3*up(c,e2)+up(H,root(up(var,H+over(2*Z,floor_root(pi))))),R-3*up(c,rc))
    tail = up(over(H,64*S)+up(76*S//1000,Z),Y)
    high = min(high,over(over(up(A2,A2),9*S)+tail,D))
    # Cost of an atom.
    length = over(var,lo(a+cl,a+cl))
    if up(r,B,length) >= S//2:
        return 'split', None
    atom = up(PI,length,length,over(up(B,B,r),C)+(S-a)//2)
    edge = lo(pi,down(S,Ch)+lo(down(S,Ch)+D,down(lo(a,a),S-lo(a,a))))
    base = up(W,sh-2*S+2*up(Ch,T))
    gap = edge-base-atom-hd-low0-low1-high
    if gap <= S//1000:
        return 'split', gap
    return 'strict', gap


def main():
    counts = Counter()
    cap = 200000
    pending = [(i*S//1000,(i+1)*S//1000,j*S//200,(j+1)*S//200,0)
               for i in range(630,667) for j in range(25)]
    least = S
    maxdepth = 0
    for _ in range(cap):
        if not pending:
            break
        b,B,t,T,depth = pending.pop()
        maxdepth = max(maxdepth,depth)
        kind, gap = check_box(b,B,t,T)
        counts[kind] += 1
        if kind == 'strict':
            least = min(least,gap)
        if kind == 'split':
            assert depth < 10, (b,B,t,T,gap)
            x,y = (b+B)//2,(t+T)//2
            pending.extend((i,j,k,l,depth+1) for i,j in ((b,x),(x,B)) for k,l in ((t,y),(y,T)))
    assert not pending and counts['strict'] > 0
    assert sum(counts.values()) == 925+4*counts['split']
    print(counts, 'depth', maxdepth, 'least certified gap in scale units', least, 'scale', S)


if __name__ == '__main__':
    main()
END_LID_SOURCE
python3 -IB polygon
python3 -IB boxes
