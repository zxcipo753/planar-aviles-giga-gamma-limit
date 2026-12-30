#!/usr/bin/env python3
"""Symbolic and finite checks for the Aviles-Giga manuscript.

Requires Python 3 and SymPy. No PDE theorem or infinite covering is
certified here. A failed check raises even under python -O.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import atan2, ceil, fsum, pi
import sympy as S


def require(value, message):
    if not value:
        raise AssertionError(message)


def zero(expr, message):
    result = S.factor(S.cancel(expr))
    require(result == 0, f"{message} failed, remainder {result}")


def unit(r):
    """Unit vector in rational half-angle coordinates."""
    return ((1-r*r)/(1+r*r), 2*r/(1+r*r))


def dot(p, q):
    return p[0]*q[0] + p[1]*q[1]


def phi(x, y):
    return S.Matrix((2*(x-x**3/3-x*y**2), -2*(y-y**3/3-y*x**2)))


def polynomial_flux():
    x, y, A, B, D, r, t = S.symbols("x y A B D r t", real=True)
    H = S.Matrix(((A, B), (B, D)))
    p = S.Matrix((x, y))
    c, s = unit(r)
    R = S.Matrix(((c, -s), (s, c)))
    F = R * phi(*(R.T*p))
    div = S.trace(F.jacobian(p) * H)
    zero(div - 2*(1-x*x-y*y)*((c*c-s*s)*(A-D)+4*c*s*B),
         "rotated flux divergence")
    zero((A-D)**2+4*B**2-(A*A+D*D+2*B*B-2*H.det()),
         "two squares and determinant")
    u = S.Function("u")(x, y)
    ux, uy = u.diff(x), u.diff(y)
    distribution = ((ux*uy).diff(x,y) - (uy**2).diff(x,2)/2
                    - (ux**2).diff(y,2)/2)
    zero(distribution - S.det(S.hessian(u, (x,y))), "null Lagrangian")
    b, a = unit(t)
    normal = R[:, 0]
    plus, minus = R*S.Matrix((a, b)), R*S.Matrix((-a, b))
    flux = (phi(*plus)-phi(*minus)).dot(normal)
    zero(flux - (c*c-s*s)*(2*a)**3/3, "normal jump and double angle")
    zero(2*S.integrate(a*a-x*x, (x, -a, a)) - (2*a)**3/3, "profile cost")
    rot45 = S.Matrix(((1,-1),(1,1)))/S.sqrt(2)
    jump_vector = plus-minus
    prod = []
    for basis in (S.eye(2), rot45):
        delta = basis*(phi(*(basis.T*plus))-phi(*(basis.T*minus)))
        prod.append(delta.dot(jump_vector))
    zero(sum(v*v for v in prod)-jump_vector.dot(jump_vector)**4/9,
         "variation of the polynomial cut measure")
    print("PASS  polynomial entropy, rotations, cut measure, Hessian determinant and profile")


def angular_and_disk():
    m, h, t = S.symbols("m h t", real=True)
    k = 2*(S.sin(h)-h*S.cos(h))
    zero(S.integrate((m+t)*S.sin(t), (t, -h,h))-k, "arc integral")
    det = k-S.Rational(2,3)*S.sin(h)**3
    zero(det.diff(h)-2*S.sin(h)*(h-S.sin(h)*S.cos(h)), "arc lower bound")
    zero(S.trigsimp((h-S.sin(h)*S.cos(h)).diff(h)-2*S.sin(h)**2),
         "monotone angular factor")
    zero(S.limit(k/(2*S.sin(h))**3, h, 0)-S.Rational(1,12), "small angles")
    # A global smooth periodic entropy cannot sign all the shallow jumps.
    f = S.Function("f")
    primitive = f(m).diff(m)
    moment = S.integrate(t**2, (t,-h,h))
    zero(S.limit(primitive*moment/(2*h)**3, h, 0)-primitive/12,
         "leading cubic coefficient")
    x, y, r, v, w = S.symbols("x y r v w", real=True)
    p, q = S.Matrix(unit(r)), S.Matrix(unit(v))
    z = S.Matrix((x, y))
    zero((z-t*p).dot(z-t*p)-(z.dot(z)-2*t*z.dot(p)+t*t),
         "distance to circular source")
    zero((w*p-h*q).dot(p-q) - (w+h)*(p-q).dot(p-q)/2,
         "cutoff jump sign")
    print("PASS  proper-arc entropy, small-angle coefficient and disk cutoff")


def lenses():
    vx, vt, d = S.symbols("vx vt d", real=True)
    zero(vx**2+(vt-d)**2-(vx**2+vt**2-d*(2*vt-d)), "vertical interpolation")
    # Supporting disks of the lower parabola. The unnormalized inward
    # normal is (-2*k*y,1) at abscissa y.
    x, y, k = S.symbols("x y k", real=True)
    zero(-2*k*y*(x-y)+k*(x*x-y*y)-k*(x-y)**2, "quadratic support")
    for j in range(7, 32):
        eps = Q(1, 2**j)
        width = 2-8*eps
        height = eps/4
        require((1-(1-4*eps)**2)/4 > height, "rectangle lies in lens")
        nlegs = ceil(2*width/eps**2)
        dx = width/nlegs
        require(eps**2/4 <= dx <= eps**2/2, "mesh bounds")
        length2 = dx**2+(2*height)**2
        require(eps**2/5 <= dx**2/length2 <= eps**2, "leg angle")
        require(nlegs**2*length2 <= (6/eps)**2, "total length")
        require((4*eps)**2+height**2 < (5*eps)**2, "connector trim")
        require(20*eps < 1, "two cap radii")
    print("PASS  lens support, interpolation and 25 auxiliary rational zigzag grids")


def sawtooth():
    # A rational minorant for sqrt(3)/2.
    require(Q(6,7)**2 < Q(3,4), "minorant")
    require(Q(63,64)*Q(6,7)-Q(1,16) > Q(3,4), "uniform outward margin")
    require((8+Q(1,8))*Q(16,3) < 48, "disk density constant")
    require(Q(3,2)**3/3 == Q(9,8), "join cost")
    require(Q(9,8)*Q(1,2)*Q(1,2) == Q(9,32), "arithmetic product")
    for j in range(4, 36):
        b, a = unit(Q(1, 2**j))
        require(0 < a <= Q(1,8) and b*b+a*a == 1, "two unit states")
        require(2*a*(b*Q(6,7)-a/2) > 3*a/2, "horizontal chord displacement")
        for r in (Q(1), a, a**2, Q(1,7)):
            line_count = 1+int(8*r/a)
            upper = line_count * 2*r*(2*a)**3/3
            require(upper <= 48*a*a*r, "cubic density")
    print("PASS  128 shallow-wall bounds, 32 horizontal displacements > 3a/2, "
          "join cost j(3/2) = 9/8, product (9/8)(1/2)^2 = 9/32")


def gap_series():
    t, h, T, z = S.symbols("t h T z", positive=True)
    jump = 2*h/S.sqrt(h*h+t*t)
    first = 2*h*S.asinh(t/h)
    third = 8*h*t/(3*S.sqrt(h*h+t*t))
    zero(S.simplify(first.diff(t)-jump), "variation primitive")
    zero(third.diff(t)-jump**3/3, "wall primitive")
    zero(2*third.subs(t,T)-16*h*T/(3*S.sqrt(h*h+T*T)), "two-sided gap cost")
    # z=sqrt(1+(h/T)^2) >= 1
    zero((z*z-1)/2-(1-1/z)-(z-1)**2*(z+2)/(2*z), "tail inequality")
    pos = Q(0)
    linear_lb, cubic_ub, harmonic = Q(0), Q(0), Q(0)
    for m in range(1, 513):
        n = 2**m
        half = Q(1, 8*m*m*n)
        pos += 2*half*n
        require(pos < Q(1,2), "compact family of gaps")
        require(4-pos**2 >= 1, "height bounded below")
        require(half <= Q(1,2**m), "logarithmic scale")
        # asinh(T/h) >= log(1/h) >= m log(2) > m/2
        linear_lb += 4*n*half*Q(m,2)
        cubic_ub += Q(16,3)*n*half
        harmonic += Q(1,m)
        require(linear_lb == harmonic/4, "block variation lower bound")
        require(cubic_ub == Q(8,3)*pos, "finite cubic block bound")
    print("PASS  two gap primitives, tail inequality and 512 auxiliary gap blocks")


def paths():
    # Use a rational cap |angle| <= 2 arctan(1/2). Use an x axis
    # as the forward axis, so the unit vectors have rational entries.
    cap = [unit(Q(i,20)) for i in range(-10,11)]
    excluded = [unit(Q(i,20)) for i in range(-40,41) if abs(i)>10]
    excluded.append((Q(-1),Q(0)))
    n = 0
    for p, q in combinations(cap, 2):
        s = tuple(x+y for x,y in zip(p,q))
        b2 = dot(s,s)/4
        a2 = (1-dot(p,q))/2
        require(b2+a2 == 1 and b2 >= Q(3,5)**2, "jump bisector")
        require(dot(p,s)==dot(q,s)==2*b2, "tangent projection")
        require(b2 >= (1-a2)**2, "tangential loss bound")
        for r in excluded:
            require(dot(r,s)<2*b2, "strict forbidden direction inequality")
            n += 1
    # Exact check of the cylindrical charging estimate for model jumps.
    # For a step with a>=xi we bound (1-b)*h/c by C/xi times
    # (1/2)*j(2a)*h. No mass is shared between the open time strips.
    xi, c = Q(1,16), Q(3,5)
    endpoints = [Q(1,2**m) for m in range(50)]
    for i, (top, bot) in enumerate(zip(endpoints, endpoints[1:])):
        b, a = unit(Q(i+1,100))
        dt = top-bot
        require(dt>0 and b>=c and 1-b<=a*a, "step loss")
        charge = (2*a)**3*dt/6
        if a >= xi:
            require((1-b)*dt/c <= Q(3,4)*charge/(xi*c), "large angle charge")
        else:
            require((1-b)*dt/c <= xi**2*dt/c, "small angle charge")
    print(f"PASS  {n} auxiliary direction exclusions and 49 step charges")


def strip_sources():
    # Work modulo b^2=1-a^2 using a rational parametrization.
    y, h, r, D = S.symbols("y h r D", real=True)
    b, a = unit(r)
    x2 = a*a*(D**2-h**2/4)
    L2 = a*a*h**2/4+x2/a**2
    first = D+b*h/2
    second = D-b*h/2
    zero(x2+(b*D+h/2)**2-first**2, "first cone radius")
    zero(x2+(b*D-h/2)**2-second**2, "second cone radius")
    zero(first*second-L2, "radius product")
    zero(1+b*b*x2/(a**4*D**2)-L2/(a*D)**2, "wall length factor")
    zero(x2*(1/first-1/second)**2
         + ((b*D+h/2)/first-(b*D-h/2)/second)**2
         - (a*h)**2/L2, "weighted wall jump squared")
    z, H, A = S.symbols("z H A", positive=True)
    integrand = 1/(A**2*H**2/4+z**2/A**2)
    primitive = 2*S.atan(2*z/(A**2*H))/H
    zero(S.diff(primitive, z)-integrand, "wall majorant primitive")
    zero(S.limit(primitive,z,S.oo)*2-2*S.pi/H, "integrated majorant")
    # Test the straight-line estimates without representing the exponentially
    # large collection of sites. h=2^-ceil(a^-2) <= a^2/2 follows from
    # 2^n >= 2n (n>=1). Test with the upper endpoint h=a^2/2 instead.
    for k in range(6, 86):
        b, a = unit(Q(1, 2**k))
        h0 = a*a/2
        require(a <= Q(1,32) and b >= Q(3,4), "strip slope range")
        require(2*(1-b)-h0 >= a*a/2, "lower plane crossing bound")
        require(4*(1-b) <= 4*a*a, "upper plane crossing bound")
        require(b/2-h0 >= Q(1,4), "vertical component at the plane")
        require(1-b > 0 and 4*a < 8*a, "active site and free margin")
        # A hyperbola point with X/a and h/2 legs of an exact right triangle.
        hh = a**4
        for i in range(1, 13):
            q = Q(i+1)
            x = a*hh*(q-1/q)/4
            dval = hh*(q+1/q)/4
            mid = Q(3)
            time = mid + b*dval
            ri, rj = dval+b*hh/2, dval-b*hh/2
            val = b*(mid-hh/2)+ri
            require(val == b*(mid+hh/2)+rj < time, "active tie below plane")
            for offset in (-5, -3, 3, 5):
                site = mid + offset*hh/2
                residual = val-b*site
                require(residual < 0 or residual**2 < x*x+(time-site)**2,
                        "strict comparison with outer sites")
    print("PASS  weighted hyperbolas, integrated cost and 960 auxiliary source ties")



def determinant_and_flatness():
    """The flux columns use physical coordinates."""
    t, z = S.symbols("t z", real=True)
    x, y = S.symbols("x y", real=True)
    c, d = unit(t)
    b, a = unit(z)
    rot = S.Matrix(((c,-d),(d,c)))
    rot45 = S.Matrix(((1,-1),(1,1)))/S.sqrt(2)
    second = rot45*phi(*(rot45.T*S.Matrix((x,y))))
    for coord, expected in zip(second, [2*y-4*y**3/3, 2*x-4*x**3/3]):
        zero(coord-expected, "second flux expansion")
    def pair(p):
        return S.Matrix.hstack(phi(*p), second.subs({x:p[0],y:p[1]}, simultaneous=True))
    P = rot*S.Matrix((b,a))
    N = rot*S.Matrix((b,-a))
    F = (pair(P)-pair(N)).applyfunc(S.cancel)
    target = S.Rational(32,3)*a**4*(1-2*a*a/3)
    zero(F[0,0]*F[1,1]-F[1,0]*F[0,1]-target, "two-flux determinant")
    zero(target - S.Rational(32,9)*a**4*(1+2*b*b), "positive remainder")
    # Rotations of both physical columns for arbitrary (not only unit) inputs.
    P0 = S.Matrix((x, y))
    C, S2 = c*c-d*d, 2*c*d
    frame = S.Matrix(((C, -S2), (S2, C)))
    for v in pair(rot*P0)-rot*pair(P0)*frame.T:
        zero(v, "off-circle double-angle law")
    A = S.symbols("A", real=True)
    plus, minus = S.Matrix((x+A,y)), S.Matrix((x-A,y))
    delta_pair = pair(plus) - pair(minus)
    D = 1-x*x-y*y-A*A
    off = 16*A*A*(D+2*A*A/3)*(1-2*x*x-2*A*A/3)
    zero(delta_pair.det()-off, "off-circle chord determinant")
    wells = (1-plus.dot(plus))**2 + (1-minus.dot(minus))**2
    zero(wells-2*D**2-8*A*A*x*x, "off-circle paired defects")
    ep = S.symbols("ep", positive=True)
    scale = ep**S.Rational(3,2)
    amp = ep/scale
    zero(scale**2*amp**6-1, "critical sixth moment")
    zero(scale**2*amp**4-ep, "subcritical fourth moment")
    zero(ep*scale**2*(amp/scale)**2-1, "Hessian concentration scale")
    zero(scale**2*amp**4/ep-1, "well concentration scale")
    delta = Q(1,1000)
    require(Q(1,2)-Q(1,20)-2*delta > Q(1,3), "skip drop")
    require(Q(1,2)+Q(1,20)<1, "skip length")
    require(4*delta < Q(1,2), "vortex second difference")
    for j in range(21, 90):
        K = 2**j
        a0 = delta/(200*K*K)
        require(Q(800,K)<delta/2, "inner scale estimate")
        require(2*a0 < delta/(4*K), "exceptional density separation")
        require(K*delta/(2*K) < delta, "last crossing below R/K")
    print("PASS  unit and off-circle determinants, critical scaling and scale separations")


def kinetic_pair_geometry():
    """The two-point determinant inequality and the two opposite sectors."""
    x, y, h, k, a, b = S.symbols("x y h k a b", real=True)
    def det(p, q):
        return p[0]*q[1]-p[1]*q[0]
    u, v, d = (x,y), (h,k), (h-x,k-y)
    zero(det(u,d)-det(u,v), "first radial determinant")
    zero(det(v,d)-det(u,v), "second radial determinant")
    zero(det((a*x,a*y),d)*det((b*h,b*k),d)-a*b*det(u,v)**2,
         "common radial sign")
    directions = [unit(Q(i,8)) for i in range(-16,17)] + [(Q(-1), Q(0))]
    trials = guarded = 0
    for p,q in combinations(directions,2):
        # (p-q) rotated by a quarter turn is a strict witness.
        r = (q[1]-p[1],p[0]-q[0])
        require(det(p,r)==1-dot(p,q)==-det(q,r)>0, "strict sectors")
        for sign in (-1,1):
            z = (r[0]*sign,r[1]*sign)
            for w in directions:
                trials += 1
                if det(p,z)*det(w,z)>=0 and det(q,z)*det(w,z)>=0:
                    guarded += 1
                    require(det(w,z)==0, "sector radial necessity")
    require((trials, guarded) == (38148, 100), "sector coverage")
    print(f"PASS  radial determinant, {trials} sector trials, {guarded} guarded radial checks")


def height_charge():
    """The arclength and height costs, with x=tan(theta)."""
    x, h = S.symbols("x h", positive=True)
    r = S.sqrt(1+x*x)
    b, a = 1/r, x/r
    theta = S.atan(x)
    ell = 2*(x-theta)
    k = 2*(a-b*theta)
    zero(ell-k/b, "strip mass per unit height")
    zero(h*ell-(h*r)*k, "charge in height and in arclength")
    zero(ell-2*(r*a-theta), "maximizing support function")
    phi = S.symbols("phi", real=True)
    trial = 2*(r*S.sin(phi)-phi)
    zero(trial.diff(phi).subs(phi,theta), "stationary angle")
    zero(trial.diff(phi,2).subs(phi,theta)+2*x, "angular curvature")
    slope = ell.diff(x)/r.diff(x)
    zero(slope-2*x/r, "speed derivative")
    zero(slope.diff(x)/r.diff(x)-2/(x*r*r), "radial convexity")
    zero(4-slope**2-4/r**2, "Lipschitz constant two")
    zero(S.limit(ell,x,0), "continuous join at speed one")
    zero(S.limit(slope,x,0), "derivative at speed one")
    zero(S.limit(k,x,S.oo)-2, "zero price slope")
    zero(2*a**3-k-2*b*(theta-a*b), "upper comparison with cubic cost")
    zero((theta-a*b).diff(x)-2*x*x/(1+x*x)**2, "upper comparison sign")
    # Rational time intervals with varying slopes and true strip lengths.
    total, duration = Q(0), Q(0)
    for m in range(1,129):
        c,d = unit(Q(m,256))
        dt = Q(1,2**m)
        length = dt/c
        require(c>=Q(1,2) and dt<=length<=2*dt<4*dt, "strip fits")
        require(c*c+d*d==1 and length*c==dt, "height drop")
        # Compare two objective values without evaluating either angle.
        # For c=cos theta, the derivative of r sin(phi)-phi changes sign.
        require((c+1)/(2*c)>=1 and (c/2)/c<1, "opposite derivative signs")
        total += length
        duration += dt
        require(duration<=total<=2*duration, "bounded total length")
    require(duration==1-Q(1,2**128), "exact tail of steps")
    print("PASS  convex height charge, both endpoints and 128 height strips")


def signed_fans():
    """The turning identity for many rays and an unequal saddle."""
    t, h, M = S.symbols("t h M", real=True, positive=True)
    a, b = S.sin(h), S.cos(h)
    kx = 2*(a-h*b)
    ky = 2*(b-(S.pi/2-h)*a)
    # V=sin(h)|x|-cos(h)|y|. Two boundary components for -b<t<0.
    # Two convex x=0 rays, two concave y=0 rays, all of unit length.
    corners = 4*S.integrate(t*S.sin(t),(t,S.pi/2-h,S.pi-h))
    flux = 4*(a-b)
    euler = 2*(0-(-b)) + (M-0)
    rhs = 2*S.pi*euler-(2*S.pi*M-flux)-flux-corners
    zero(S.trigsimp(rhs-2*(ky-kx)), "saddle with four rays")
    for endpoint in (0,S.pi/4,S.pi/2):
        zero((rhs-2*(ky-kx)).subs(h,endpoint), "degenerate saddle")
    # Max of n evenly spaced unit planes and its negative, h=pi/n.
    # The negative has n disjoint caps for -1<t<-cos(h), then an annulus.
    n = S.symbols("n", integer=True, positive=True)
    for sign in (-1,1):
        weights = t if sign==1 else S.pi-t
        turns = 2*n*S.integrate(weights*S.sin(t),(t,0,h))
        chi = M if sign==1 else M+n*(1-b)
        edge_flux = sign*2*n*a
        rhs = 2*S.pi*chi - (2*S.pi*M-edge_flux) - edge_flux - turns
        zero(S.trigsimp(rhs+sign*n*kx), "regular fan and inverted fan")
    print("PASS  unequal saddle, its limiting cases and regular fans of both signs")


def turning_formula():
    """Both signs of a wedge on the unit disk, including the branch at pi."""
    alpha = S.symbols("alpha", real=True, nonnegative=True)
    r, M = S.symbols("r M", positive=True)
    a, b = S.sin(alpha), S.cos(alpha)
    k = 2*(a-alpha*b)
    angle = S.integrate(r*S.sin(r), (r,0,alpha))
    supplement = S.integrate(r*S.sin(r), (r,0,S.pi-alpha))
    full = S.integrate(r*S.sin(r), (r,0,S.pi))
    # Convex sublevels first appear at -b. Concave sublevels have
    # two components between -1 and -b and one above -b.
    corners_plus = 2*(angle+supplement)
    corners_minus = 2*(2*full-angle-supplement)
    for sign, euler, corners in [(1,M+b,corners_plus),
                                  (-1,M+2-b,corners_minus)]:
        net_flux = sign*4*a
        arc_term = 2*S.pi*M-sign*4*a
        right = 2*S.pi*euler-arc_term-net_flux-corners
        zero(S.trigsimp(right+sign*2*k), "signed disk identity on a wedge")
        for endpoint in (0, S.pi/2):
            zero((right+sign*2*k).subs(alpha,endpoint), "endpoint wedge")
    zero(corners_plus+corners_minus-4*S.pi, "opposite corner sum")
    # The radial cone has no wall. Its negative has annular sublevels
    # up to height zero, contributing Euler characteristic zero there.
    zero(2*S.pi*M-2*S.pi*(M-1)-2*S.pi, "outward radial cone")
    zero(2*S.pi*M-2*S.pi*(M+1)+2*S.pi, "inward radial cone")
    print("PASS  integrated turning on both wedges, endpoint angles and radial cones")


def triangulated_disk(n, diagonal_mask):
    """Adjacency bitsets and boundary order of a triangulated square."""
    nbr = [0 for _ in range(n*n)]
    def connect(i,j):
        nbr[i] |= 1 << j
        nbr[j] |= 1 << i
    for y in range(n):
        for x in range(n):
            i = x+y*n
            if x+1<n:
                connect(i,i+1)
            if y+1<n:
                connect(i,i+n)
            if x+1<n and y+1<n:
                if (diagonal_mask >> (y*(n-1)+x)) & 1:
                    connect(i,i+n+1)
                else:
                    connect(i+1,i+n)
    ring = (list(range(n)) + [y*n+n-1 for y in range(1,n)]
            + list(range(n*n-2,n*n-n-1,-1)) + [y*n for y in range(n-2,0,-1)])
    require(len(ring)==len(set(ring))==4*n-4, "boundary indexing")
    return nbr, ring


def crossing(mask, ring):
    return sum(((mask >> i) ^ (mask >> j)) & 1
               for i,j in zip(ring,ring[1:]+ring[:1]))


def component_counts(nbr, mask, rim, marks):
    """A strict PL sign component is captured by its vertices and edges."""
    touching = interior = marked = 0
    while mask:
        frontier = mask & -mask
        comp = 0
        while frontier:
            bit = frontier & -frontier
            comp |= bit
            frontier ^= bit
            frontier |= nbr[bit.bit_length()-1] & mask & ~comp
        mask ^= comp
        if comp & rim:
            touching += 1
        else:
            interior += 1
        if comp & marks:
            marked += 1
    return touching, interior, marked


def finite_topology():
    total = 0
    interior_seen = omitted_seen = 0
    # Exhaust all sign assignments for every 3x3 triangulation of this
    # type, and for one alternating triangulation on a 4x4 grid.
    for n, choices in [(3,range(16)), (4,[0b101010101])]:
        for diag in choices:
            nbr, ring = triangulated_disk(n,diag)
            rim = sum(1 << i for i in ring)
            mark_ring = ring[::3]
            marks = sum(1 << i for i in mark_ring)
            allbits = (1 << (n*n))-1
            # Direct each row to its left endpoint. A positive bit
            # denotes a source price below the test value.
            right = sum(1 << i for i in range(n*n) if i % n)
            for below in range(allbits+1):
                above = below ^ allbits
                bp, ip, mp = component_counts(nbr,below,rim,marks)
                bm, im, mm = component_counts(nbr,above,rim,marks)
                ends = crossing(below,ring)
                require(2*(bp+bm)==2+ends, "two signs on disk boundary")
                miss = ends-crossing(below,mark_ring)
                require(0 <= 2*(bp-mp) <= miss, "unmarked lower components")
                require(0 <= 2*(bm-mm) <= miss, "unmarked upper components")
                require(ip <= bin(below & (above<<1) & right).count("1"),
                        "upward exits of interior components")
                require(im <= bin(above & (below<<1) & right).count("1"),
                        "dual upward exits")
                interior_seen += ip+im
                omitted_seen += bp+bm-mp-mm
                total += 1
    require(total==73728 and min(interior_seen,omitted_seen)>0, "topology coverage")
    # A deleted inner vertex with polygonal link. Forcing the vertex
    # above the level splits connections only across its link.
    nbr,ring = triangulated_disk(4,0b101010101)
    rim = sum(1 << i for i in ring)
    center = 5
    link = [i for i in (0,1,2,6,10,9,8,4) if nbr[center] & (1<<i)]
    require(all(nbr[i] & (1<<j) for i,j in zip(link,link[1:]+link[:1])),
            "link is a cycle")
    split = 0
    for mask in range(1<<16):
        if not (mask & (1<<center)):
            continue
        before = component_counts(nbr,mask,rim,rim)[0]
        after = component_counts(nbr,mask ^ (1<<center),rim,rim)[0]
        require(0 <= after-before <= crossing(mask,link), "detouring a hole")
        split += after>before
    require(split>0, "nontrivial splitting occurs")
    print(f"PASS  {total} signed PL disks, directed exits, marks and 32768 hole tests")


def coupled_holes():
    """Paired sublevel counts. Integrate between all integer breakpoints.

    Four open vertex stars are disjoint. Their centers can be lifted
    independently for either potential. A fixed tree of directed edges
    guides all vertices to one boundary vertex, sharing its final edges.
    No eikonal estimate on these PL examples is used.
    """
    n, size = 5, 25
    holes = [6,8,16,18]
    bits = (1<<size)-1
    count = changed = shared = nonzero = 0
    def trace_variation(vals, order):
        return sum(abs(vals[i]-vals[j]) for i,j in zip(order,order[1:]+order[:1]))
    for diag in [0, 65535, 0x5A5A, 0xA5A5, 0x8E71, 0xC133]:
        nbr, ring = triangulated_disk(n, diag)
        rim = sum(1<<j for j in ring)
        links = []
        for i in holes:
            around = [i+d for d in (-6,-5,-4,1,6,5,4,-1)]
            link = [j for j in around if nbr[i] & (1<<j)]
            require(all(nbr[j] & (1<<k) for j,k in zip(link,link[1:]+link[:1])),
                    "cyclic interior link")
            require(not set(holes).intersection(link), "disjoint open stars")
            links.append(link)
        edges = [(i,j) for i,j in combinations(range(size),2) if nbr[i]>>j & 1]
        triangles = [(i,j,k) for i,j in edges for k in range(j+1,size)
                     if (nbr[i]&nbr[j])>>k & 1]
        require(size-len(edges)+len(triangles)==1 and len(triangles)==32, "PL disk")
        cells = [[(1<<i)|(1<<j) for i,j in edges],
                 [(1<<i)|(1<<j)|(1<<k) for i,j,k in triangles]]
        def chi(mask):
            return (bin(mask).count("1") - sum(mask&e==e for e in cells[0])
                    + sum(mask&f==f for f in cells[1]))
        # The paths coalesce on the middle column and point upwards.
        arcs = []
        for i in range(size):
            x = i%n
            if x!=2:
                arcs.append((i,i+1 if x<2 else i-1))
            elif i>=n:
                arcs.append((i,i-n))
        require(all(nbr[i]>>j & 1 for i,j in arcs), "directed walk edges")
        for seed in range(48):
            u = [((seed+1)*(i*i+5*i+11) + (i+7)**3 + (seed^i))%23-11
                 for i in range(size)]
            v, w = u.copy(), [-z for z in u]
            for j in holes:
                v[j] += 1+(3*j+seed)%12
                w[j] += 1+(7*j+2*seed)%13
            tvals = sorted(set([-25,25]+u+v+[-z for z in w]))
            budget = sum(max(0,vals[j]-vals[i]) for vals in (v,w) for i,j in arcs)
            boundary_tv = trace_variation(u,ring)
            link_tv = sum(trace_variation(u, link) for link in links)
            sum_b = sum_interior = sum_cross = sum_link = sum_up = sum_chi = 0
            for lo,hi in zip(tvals,tvals[1:]):
                # Midpoint thresholds are represented at twice their value.
                dt, double_t = hi-lo, lo+hi
                below = sum(1<<i for i in range(size) if 2*v[i]<double_t)
                upper = sum(1<<i for i in range(size) if 2*w[i]<-double_t)
                base = sum(1<<i for i in range(size) if 2*u[i]<double_t)
                require((below & upper)==0, "two sublevels do not intersect")
                require((below|upper)&rim==rim, "opposite signs on rim")
                cuts = crossing(base,ring)
                cuts_h = sum(crossing(base,link) for link in links)
                # On each full link with k>0 crossings each sign has k/2 pieces.
                split_budget = sum(max(0,crossing(base,link)-2) for link in links)
                bound = interiors = curr_chi = up = 0
                for mask in [below,upper]:
                    bm, im, _ = component_counts(nbr,mask,rim,rim)
                    opposite_i = component_counts(nbr,bits^mask,rim,rim)[1]
                    cm = chi(mask)
                    require(cm==bm+im-opposite_i, "Euler loss from holes")
                    jumps = sum((mask>>i & 1) and not (mask>>j & 1) for i,j in arcs)
                    require(im<=jumps, "shared directed upward crossings")
                    bound += bm
                    interiors += im
                    curr_chi += cm
                    up += jumps
                require(2*bound<=2+cuts+2*split_budget, "two signs, one link budget")
                require(curr_chi<=bound+up, "Euler bound and exits")
                sum_b += dt*bound
                sum_interior += dt*interiors
                sum_cross += dt*cuts
                sum_link += dt*cuts_h
                sum_up += dt*up
                sum_chi += dt*curr_chi
                changed += 2*bound>2+cuts
                shared += up>interiors>0
                nonzero += curr_chi<bound+interiors
                count += 1
            require((sum_cross,sum_link,sum_up)==(boundary_tv,link_tv,budget),
                    "integrated boundary and directed coarea")
            require(sum_interior<=budget, "integrated price bound")
            require(2*sum_b<=100+boundary_tv+2*link_tv, "integrated boundary bound")
            require(2*sum_chi<=100+boundary_tv+2*(link_tv+budget),
                    "two-sign integrated turning count")
    require(min(changed,shared,nonzero)>0, "genuine splits, exits and holes")
    require(count==5934, "integrated level count")
    print(f"PASS  {count} exact level intervals on 288 paired PL disks with four lifted stars")


def boundary_caps():
    x, R, k, sigma, z = S.symbols("x R k sigma z", positive=True)
    tbase = (sigma-k)*R+k*x*x/R
    zero(S.diff(tbase,R)+k+k*x*x/R**2-sigma, "cap coarea derivative")
    # For a lower parabola the reflection defect of a horizontal state
    # is at most twice the absolute slope. At the opposite edge angle
    # the inward normal must still have a positive component.
    b, a = unit(z)
    m = a/4
    zero((1-b*b)-a*a, "inward unit normalization")
    zero(a-b*m-a*(1-b/4), "lower arc margin")
    for j in range(1,81):
        b,a = unit(Q(1,2**j))
        k0 = a/8
        require(0<k0<=Q(1,4) and 2*k0*b < a/2, "strict inflow")
        for coord in (Q(0),Q(1,2),Q(3,4),Q(1)):
            slope = 2*k0*coord
            reflected = ((1-slope**2)/(1+slope**2), 2*slope/(1+slope**2))
            require(dot(reflected,reflected)==1, "reflected unit vector")
            require((reflected[0]-1)**2+reflected[1]**2 <= (4*k0)**2,
                    "horizontal reflection")
            require(a-b*slope > a/2, "inward margin at sample")
            require(-k0-k0*coord**2+k0/4 < -k0/2, "dilation margin")
    print("PASS  free-boundary cap derivatives and 320 inflow tests")


def clipping_and_translation():
    t = S.symbols("t", real=True)
    # Match the value and first two derivatives of the angular coefficient.
    theta, a0, a1, a2 = S.symbols("theta a0 a1 a2", real=True)
    b0 = -a1*S.cos(2*t)/4 + a2*S.sin(2*t)/8
    b1 = -a1*S.sin(2*t)/4 - a2*S.cos(2*t)/8
    angular = -2*b0*S.sin(2*theta) + 2*b1*S.cos(2*theta) + a0 + a2/4
    for j, target in enumerate((a0, a1, a2)):
        zero(S.trigsimp(S.diff(angular, theta, j).subs(theta, t)-target),
             f"two polynomial productions, angular match of order {j}")
    c, s = S.cos(t), S.sin(t)
    p, perp = S.Matrix((c, s)), S.Matrix((-s, c))
    U = S.Matrix(((1,-1),(1,1)))/S.sqrt(2)
    for frame, coefficient in ((S.eye(2), -4*c*s), (U, 2*(c*c-s*s))):
        flux = frame*phi(*(frame.T*p))
        for entry in flux.diff(t) - coefficient*p:
            zero(S.trigsimp(S.expand(entry)), "polynomial angular coefficient")
    q = S.Matrix((1, 0))
    b = S.Function("b")(t)
    Y = (1-c)*b
    B = Y.diff(t)*p-Y*perp
    for expr in B.diff(t)-(Y.diff(t, 2)+Y)*p:
        zero(S.expand(expr), "angular entropy derivative")
    zero(S.trigsimp(B.dot(q-p)+(1-c)**2*b.diff(t)),
         "two-state entropy contraction")
    w = S.symbols("w", real=True)
    H = S.sqrt(1-w*w)+w*S.asin(w)
    zero(H.diff(w)-S.asin(w), "convex free-edge integrand")
    zero(H.diff(w, 2)-1/S.sqrt(1-w*w), "free-edge second derivative")
    a, b, f1, f2, g1, g2 = S.symbols("a b f1 f2 g1 g2")
    J = S.Matrix([[f1, f2], [g1, g2]])
    R = S.Matrix([[0, -1], [1, 0]])
    h = S.Matrix([a, b])
    for expr in J*h-h*J.trace()-R*J.T*R*h:
        zero(expr, "translation decomposition")
    r, eps = S.symbols("r eps", positive=True)
    # Radial test in the frame with n=(1,0).  slope stands for r L'(r).
    w, tang, weight, slope = S.symbols("w tang weight slope", real=True)
    z = S.Matrix((w, tang))
    ref = S.Matrix((-1, 0))
    diff0 = phi(*z) - phi(*ref)
    diff1 = U*(phi(*(U.T*z))-phi(*(U.T*ref)))
    radial = (weight+slope)*diff0[0]+2*weight*diff1[1]
    target = S.Rational(4, 3)*(weight*(1+w)**2*(2-w)+slope*(1+w**3))
    zero(S.rem(S.expand(radial-target), tang**2+w**2-1, tang),
         "radial test on the unit circle")
    zero(target.subs({weight: 1, slope: 0})-(2-w)*(2+2*w)**2/3,
         "disk fourth-power density")
    zero(1+w**3-3*(1+w)/4-(1+w)*(w-S.Rational(1, 2))**2,
         "logarithmic radial test")
    zero(16*S.pi*r**2-3*r*(S.Rational(8, 3)*2*S.pi*r),
         "reversed distance saturates the disk estimate")
    core = 2*S.pi*r*(2/eps+(1-(r/eps)**2)**2/eps)
    zero(S.integrate(core, (r, 0, eps))-7*S.pi*eps/3, "disk core energy")
    zero(4*S.sqrt(2)/2*S.sqrt(2)**3/3-S.Rational(8, 3), "square walls")
    print("PASS  angular matching and contraction, convexity, translation, radial tests, disk core and square")


def fejer_and_traces():
    count = 0
    for j in range(-19, 20):
        c, s = unit(Q(j, 7))
        x, y = Q(1), Q(0)
        u, v = Q(0), Q(0)
        chord2 = (1-c)**2+s*s
        for n in range(1, 36):
            u, v = u+x, v+y
            x, y = c*x-s*y, s*x+c*y
            if n < 2:
                continue
            K = (u*u+v*v)/n
            require(chord2*K == ((1-x)**2+y*y)/n, "Fejer kernel identity")
            prod = -(1-c)**2*Q(4, 3)*(K-1)
            hi = chord2**2/3
            require(hi-4*chord2/(3*n) <= prod <= hi,
                    "two-sided clipping inequalities")
            count += 1
    require(count == 1326, "Fejer sample count")
    for j in range(-100, 101):
        ny, nx = unit(Q(j, 101))
        nu = (nx, ny)
        slope = -nx/ny
        length = 1/ny
        require(length**2 == 1+slope**2, "surface factor")
        q0 = (slope/length, -1/length)
        diff = tuple(a-b for a,b in zip(q0,nu))
        width = Q(1, 2)*length
        require(width*dot(diff,diff)**2/3 == length*Q(8, 3),
                "inner strip jump cost")
        for flux in ((1,0), (0,1)):
            require(width*dot(diff,flux) == -length*dot(nu,flux),
                    "oriented boundary flux")
    print(f"PASS  {count} rational Fejer checks and 201 tilted graph normals")


def oriented_tails():
    """Discrete marginal laws test the contraction, not diffuse recovery."""
    laws = count = 0
    distinct = set()
    for r in range(1, 5):
        for weights in product((1, 2, 4), repeat=r):
            atoms = {sign*(k+1): Q(w, 2*sum(weights))
                     for k,w in enumerate(weights) for sign in (-1,1)}
            laws += 1
            distinct.add(tuple(atoms.items()))
            for k in range(-r-1, r+1):
                s = Q(2*k+1, 2)
                tail = sum((w*((0 < s < z)-(z < s < 0))
                            for z,w in atoms.items()), Q(0))
                for t in (Q(1, 7), Q(2, 3), Q(1)):
                    b, a = unit(t)
                    step = a if s > 0 else -a
                    normal = sum(w*(a if s>z else -a) for z,w in atoms.items())
                    require(step-normal == 2*a*tail, "oriented marginal tail")
                    defect = 1-b*b-normal*normal
                    require(2*a*tail*defect*(step+normal) == defect**2,
                            "well energy from the oriented tail")
                    count += 1
    require((laws, count) == (120, 3276), "marginal count")
    require(len(distinct)==90, "distinct probability laws")
    print(f"PASS  {count} exact step profiles for {laws} weight lists ({len(distinct)} distinct laws)")


def normal_comparison():
    """Circle comparison, nonlinear BV weights and local energy splitting."""
    a, b, D = S.symbols("a b D", real=True)
    # Lower semicircle in rational coordinates, |a|, |b| < 1.
    c, s = unit(a)
    v, u = unit(b)
    q, e = (u, -v), (s, -c)
    m = s/c
    gap = (q[0]-e[0], q[1]-e[1])
    zero(D*(gap[1]-m*gap[0])-D*dot(gap, gap)/(2*c),
         "normal comparison at two points of the same circle")
    x, y = S.symbols("x y", real=True)
    A = S.Matrix((x, y))
    for k in (1, 2, 3):
        # Derivative divided by |z-e|^(k-1) away from the center.
        M = S.eye(2)+(k-1)*A*A.T/(x*x+y*y)
        for vec, eig in ((A,k), (S.Matrix((-y,x)),1)):
            for item in M*vec-eig*vec:
                zero(item, "radial and tangential eigenvalues")
    r, t = S.symbols("r t", positive=True)
    zero((r+t)**2-(r-t)**2-4*r*t, "local energy splitting")
    zero((r*a+t*b)**2 - (r+t)*(r*a*a+t*b*b) + r*t*(a-b)**2,
         "weighted variance")
    require(Q(1,64)+Q(1,16)<Q(1,12)<Q(1,8)<Q(1,4), "translated collar balls")
    # Normalize the width of the perturbation to epsilon^(3/2).
    z = S.symbols("z", positive=True)
    zero(3 + z*(-3/z), "supercritical norm exponent")
    zero(1+3+2*(-3/z-S.Rational(3,2))-(1-6/z), "bending exponent")
    zero(3-1-12/z-(2-12/z), "potential exponent")
    print("PASS  tangent-ball comparison, variation weights, splitting and concentration scales")


def collar_geometry():
    """Algebra for ordered nearest points and the two contacts in one indentation."""
    x, y, b, B, z, Z, step = S.symbols("x y b B z Z step", real=True)
    def dist2(X, foot, height):
        return (X-foot)**2 + (y-height)**2
    saving = (dist2(x,B,Z)-dist2(x,b,z)
              + dist2(x+step,b,z)-dist2(x+step,B,Z))
    zero(saving-2*step*(B-b), "order of horizontal feet")
    D, D1 = S.symbols("D D1", positive=True)
    u, v = (x-b)/D, (x+step-B)/D1
    zero(D*(u-v)-(B-b-step+(D1-D)*v), "separated feet")
    a, t = S.symbols("a t", positive=True)
    foot = a*t/(1+a*a)
    zero(b*b+(t-a*b)**2-t*t/(1+a*a)-(1+a*a)*(b-foot)**2,
         "nearest point on a tent side")
    count = 0
    for n in range(2, 34):
        slope = Q(1, 2**n)
        copies = 4**n // (n*n)
        require(Q(1, 2*n*n) <= copies*slope**2 <= Q(1, n*n), "slope budget")
        for j in range(20, 29):
            depth = Q(j, 16)  # in units of the strip width
            ratio = depth/(1+slope**2)
            require(1 < ratio < 2, "feet in the straight portions")
            distance2 = depth*ratio
            require(1 < distance2 < 4, "ridge in the strip")
            jump2 = (2*slope*ratio)**2/distance2
            require(jump2 == 4*slope**2/(1+slope**2), "ridge amplitude")
            count += 1
    require(count == 288, "tent samples")
    print(f"PASS  order of feet, secant identity and {count} rational tent samples")


def signed_turns_and_cuts():
    """Test the endpoint signs in summation by parts and the cut normalization."""
    M, ref = S.symbols("M ref")
    for n in range(1, 9):
        theta = S.symbols(f"theta0:{n+1}")
        V = S.symbols(f"V0:{n+1}")
        direct = sum((M-V[j])*(theta[j]-theta[j-1]) for j in range(1, n+1))
        endpoints = (M-V[n])*(theta[n]-ref) - (M-V[1])*(theta[0]-ref)
        interior = sum((V[j+1]-V[j])*(theta[j]-ref) for j in range(1, n))
        zero(direct-endpoints-interior, "signed graph turns with reference angle")

    # On the departing side of a contact fold the gap grows at speed
    # |q-p| along its unit normal. The two old values agree on the other side.
    cases = 0
    for k in range(1, 33):
        b, a = unit(Q(k, 32))
        q, p = (b, a), (b, -a)
        chord = 2*a
        flux = abs(phi(*q)[1]-phi(*p)[1])
        require(flux == chord**3/3, "normal flux at contact")
        for sigma in (Q(1, 8), Q(1, 2), Q(15, 16)):
            span = 1-sigma  # normalize delta to one
            width = span/chord
            require(width*chord**4/(3*span) == flux, "truncated average at contact")
            if k == 32:
                require(width == span/2 and flux == Q(8, 3), "reversed trace")
            cases += 1
    require(cases == 96, "contact fold count")
    print(f"PASS  8 symbolic signed turn sums and {cases} exact truncated cut averages")


def polygonal_graphs():
    """Affine states on graph boxes, oriented with the region on the left.

    Positive vertical derivative gives a deformation onto a bottom interval
    for every nonempty strict sublevel. Thus the Euler integral is M-min V.
    """
    residuals = []
    reflex = 0
    for n in range(3, 10):
        for pattern in range(8):
            top = [(j/n, 1+((j*7+pattern*3+j*j*(pattern+1)) % 13)/21)
                   for j in range(n, -1, -1)]
            vertices = [(0., 0.), (1., 0.)]+top
            edges = [(c-a,d-b) for (a,b),(c,d) in
                     zip(vertices,vertices[1:]+vertices[:1])]
            for index in range(-4, 5):
                ny, nx = map(float, unit(Q(index, 5)))
                p = nx,ny
                V = [dot(p,pt) for pt in vertices]
                M = max(V)+1.
                turns, flux = [], []
                for i,(a,b) in enumerate(edges):
                    c,d = edges[i-1]
                    turn = atan2(c*b-d*a,c*a+d*b)
                    reflex += turn < 0
                    turns.append((M-V[i])*turn)
                    normal = b*nx-a*ny
                    tangent = abs(a*nx+b*ny)
                    flux.append(normal+atan2(tangent,normal)*tangent)
                residuals.append(abs(2*pi*(M-min(V))-fsum(turns)-fsum(flux)))
    require(len(residuals)==504 and reflex>0, "reflex graph cases")
    require(max(residuals)<1.e-11, "affine polygonal turning identity")
    print(f"PASS  {len(residuals)} affine polygon tests, max residual {max(residuals):.3g}")



if __name__ == "__main__":
    polynomial_flux()
    angular_and_disk()
    lenses()
    sawtooth()
    gap_series()
    paths()
    strip_sources()
    determinant_and_flatness()
    kinetic_pair_geometry()
    height_charge()
    turning_formula()
    signed_fans()
    finite_topology()
    coupled_holes()
    boundary_caps()
    clipping_and_translation()
    fejer_and_traces()
    oriented_tails()
    normal_comparison()
    collar_geometry()
    signed_turns_and_cuts()
    polygonal_graphs()
    print("EXIT 0  Symbolic and finite checks passed. The analytic proof is not machine-certified.")
