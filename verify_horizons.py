#!/usr/bin/env python3
"""Reproduce finite examples in Observer-relative horizons and constitutive
accessibility in TCGS–SEQUENTION. Run with Python 3.9+ (standard library only).

Use --v1, --v2, --v31 or --v32 to reproduce the respective earlier verification output.

Copyright © 2026 Henry Arellano-Peña. Licensed under CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/

The checks enumerate small instances and verify the constants of the analytical
bounds. They use no observational data and do not replace the general proofs.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import cosh, dist, exp, isclose, log, log1p, sinh, sqrt


def require(condition, context):
    """Keep validation active even when Python is run with -O."""
    if not condition:
        raise AssertionError(context)


def close(a, b):
    require(isclose(a, b, rel_tol=1e-12, abs_tol=1e-13), (a, b))


def cube(n):
    return tuple(product((0, 1), repeat=n))


def project(word, indices):
    return tuple(word[i] for i in indices)


def differences(u, v):
    return frozenset(i for i, (a, b) in enumerate(zip(u, v)) if a != b)


def minimal_sets(records, answers):
    sets = {differences(a, b) for (a, f), (b, g) in
            combinations(zip(records, answers), 2) if f != g}
    return {s for s in sets if not any(t < s for t in sets)}


def corruptions(word, b, e):
    """All binary messages reachable with up to b flips and e flagged erasures."""
    indices = range(len(word))
    for ne in range(min(e, len(word)) + 1):
        for erased in combinations(indices, ne):
            remaining = [i for i in indices if i not in erased]
            for nb in range(min(b, len(remaining)) + 1):
                for flipped in combinations(remaining, nb):
                    yield tuple(None if i in erased else bit ^ (i in flipped)
                                for i, bit in enumerate(word))


def unambiguous(records, answers, b, e):
    table = {}
    for word, answer in zip(records, answers):
        for message in corruptions(word, b, e):
            if table.setdefault(message, answer) != answer:
                return False
    return True


def check_decoding(legacy=False):
    # Every nonconstant binary target on four preparations. The codebook
    # contains repetitions, and projection can identify different preparations.
    words = tuple((x, x, y, y, x ^ y) for x, y in cube(2))
    tests = 0
    for answers in cube(4):
        if len(set(answers)) == 1:
            continue
        groups = minimal_sets(words, answers)
        for mask in cube(5):
            indices = tuple(i for i in range(5) if mask[i])
            restricted = tuple(project(w, indices) for w in words)
            distance = min(len(group.intersection(indices)) for group in groups)
            for b, e in product(range(3), repeat=2):
                decoded = unambiguous(restricted, answers, b, e)
                require(decoded == (distance >= 2*b + e + 1),
                        (answers, indices, b, e, distance))
                tests += 1

    # Section 9. A relation among registered words makes C sufficient.
    for constrained in (False, True):
        records = tuple(w for w in cube(3) if not constrained or sum(w) % 2 == 0)
        answers = tuple(x ^ y for x, y, z in records)
        expected = {(0, 2), (1, 2)} if constrained else {(0,), (1,)}
        require(minimal_sets(records, answers) == set(map(frozenset, expected)),
                "incorrect distinguishing sets for the record image")
        singles = [unambiguous([(w[i],) for w in records], answers, 0, 0)
                   for i in range(3)]
        require(singles == [False, False, constrained], singles)
    print(f"Decoding   {tests} exhaustive target/subset/budget tests passed. "
          + ("Parity at C requires the preparation constraint." if legacy else
             "C suffices on the parity image and fails on the full word set."))


def minimum_span(n, q, omitted):
    """Brute force the shortest qualifying interval on the unit lattice."""
    size = (q + 1) * n
    target = set(range(n)) - {omitted}
    for width in range(size):
        for start in range(size - width):
            counts = Counter(i % n for i in range(start, start + width + 1))
            if all(counts[j] >= q for j in target):
                return width
    raise AssertionError((n, q, omitted))


def check_cyclic():
    tests = 0
    for n, q in product(range(2, 11), range(1, 6)):
        reach = Q(2*q*n - 3, 4)
        for omitted in [None, *range(n)]:
            radius = Q(minimum_span(n, q, omitted), 2)
            expected = reach + (Q(1, 4) if omitted is None else -Q(1, 4))
            require(radius == expected, (n, q, omitted, radius))
            tests += 1
    print(f"Cyclic     {tests} full and reduced radii passed for n=2..10, q=1..5. "
          "Opposite margins = h/4.")


def check_delay_experiment():
    # Units of h/4. Sample every incidence change and each interval between
    # consecutive changes, including the two unbounded outside intervals.
    words = cube(4)
    full = tuple(sum(w) % 2 for w in words)
    sites = range(0, 32, 4)
    edges = sorted({x + shift for x in sites for shift in (-5, 5)})
    probes = edges + [Q(a+b, 2) for a, b in zip(edges, edges[1:])]
    probes += [edges[0]-1, edges[-1]+1]

    def observed(y, budget):
        labels = [i % 4 for i, x in enumerate(sites) if abs(x-y) <= budget]
        return tuple(project(w, labels) for w in words)

    for y in probes:
        # Each fibre has equal counts of both answers, so every deterministic
        # decoder, including the optimal one, succeeds on exactly eight inputs.
        outcomes = observed(y, 5)
        counts = Counter(zip(outcomes, full))
        require(all(counts[z, 0] == counts[z, 1] for z in set(outcomes)), y)
        require(sum(max(counts[z, 0], counts[z, 1]) for z in set(outcomes)) == 8, y)
    for j in range(4):
        reduced = tuple(f ^ w[j] for f, w in zip(full, words))
        require(unambiguous(observed(4*(j+2), 5), reduced, 0, 0), j)
    require(unambiguous(observed(6, 7), full, 0, 0), "generous budget")
    print("Delay      Full parity 8/16 at 1.25h, 16/16 at 1.75h. "
          "All four three-label tasks pass at 1.25h.")


def check_geometry():
    vertices = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    side = dist(vertices[0], vertices[1])
    for n, predicted in ((3, 1/sqrt(3)), (4, sqrt(6)/4)):
        for face in combinations(vertices, n):
            center = [sum(col)/n for col in zip(*face)]
            for vertex in face:
                close(dist(center, vertex)/side, predicted)

    # A binary translation around a triangle must fix both possible root bits.
    for a, b, c in cube(3):
        consistent = [(x, y, z) for x, y, z in cube(3)
                      if (x ^ y, y ^ z, z ^ x) == (a, b, c)]
        require(len(consistent) == (0 if a ^ b ^ c else 2), (a, b, c))
    print(f"Geometry   Unit-side face and tetrahedron radii "
          f"{1/sqrt(3):.6f}, {sqrt(6)/4:.6f}. All binary triangle calibrations checked.")


def check_grid():
    # Section 7. Exact rational checks, squaring inequalities that involve
    # sqrt(3). Convexity in d leaves two endpoints of the upper envelope.
    hmax = Q(1, 40)
    A, B, C = Q(91, 100), Q(3, 100), Q(2, 100)
    require(B*hmax == Q(3, 4000), "delta range")
    require((A-C)**2 > Q(3, 4), "nearest grid group excludes the candidate")
    require((2-C)**2 > Q(3, 4), "nearest center is in the grid")
    require(Q(1, 20) + 1 + 2*hmax == Q(11, 10), "maximum d")

    # At d=sqrt(3)h, subtract (1-Bh)^2 and divide by h. The resulting
    # increasing affine expression is negative throughout 0 < h <= 1/40.
    linear, quadratic = 2*A-2, A*A+3-2*A
    require((linear, quadratic) == (Q("-0.18"), Q("2.0081")), "envelope")
    require(0 < quadratic-B*B and linear+2*B+(quadratic-B*B)*hmax < 0,
            "near endpoint")
    far = Q(11, 10)
    cutoff = Q(987, 1000)
    excess = (1 + A*hmax)**2 + far**2 - cutoff
    require(0 < excess and 3*excess**2 < (2*far)**2, "far endpoint")
    require(cutoff < (1-B*hmax)**2, "contracted reach")
    for k in range(6, 101):
        m = k-5
        require(6+m-1 == k and 6*m >= k, k)
    c0 = (0.05*float(B)/sqrt(3))**3/6
    bound = float(excess+cutoff) - 2*float(far)/sqrt(3)
    print(f"Grid       Both envelope bounds passed for 0 < h <= 1/40. "
          f"Far bound {bound:.6f}, c0 = {c0:.6g}.")


def check_clocks():
    # H=1, a(t0)=1, R=1. Evaluate the return leg from its launch time.
    for d, expected in [(0.8, (True, True, True, True, False)),
                        (1.4, (False, True, False, False, False))]:
        delay = -log1p(-d/2)
        ratio = exp(-delay)
        close(ratio, 1-d/2)
        returned = tuple(exp(-(delay+tau)) > d/2 for tau in (0, log(2)))
        actual = (d < 1, d < 2, ratio > 0.4, *returned)
        require(actual == expected, (d, actual))
        print(f"Clocks     d/R = {d:.1f}, H*delay = {delay:.6f}, "
              f"frequency ratio = {ratio:.2f}, table = "
              + " ".join("Y" if item else "N" for item in actual))
    for tau in (-2, 0, 2):
        t, x = sinh(tau), cosh(tau)
        close(t-x, -exp(-tau))
        close(t+x, exp(tau))


def check_statistics():
    # Under either parity there are two equiprobable underlying bit pairs.
    p = (Q(1, 20), Q(1, 10))
    laws = [Counter(), Counter()]
    for x, noise in product(cube(2), repeat=2):
        weight = Q(1, 2)
        for prob, flip in zip(p, noise):
            weight *= prob if flip else 1-prob
        output = tuple(a ^ b for a, b in zip(x, noise))
        laws[x[0] ^ x[1]][output] += weight
    require(all(sum(law.values()) == 1 for law in laws), "normalization")
    risks = {}
    for indices in [(), (0,), (1,), (0, 1)]:
        left, right = Counter(), Counter()
        for law, marginal in zip(laws, (left, right)):
            for output, prob in law.items():
                marginal[project(output, indices)] += prob
        outcomes = cube(len(indices))
        tv = sum(abs(left[z]-right[z]) for z in outcomes)/2
        # Exhaustive binary decision tables, including both constant rules.
        risk = min(sum((left[z] if bit else right[z]) for z, bit in
                       zip(outcomes, rule))/2 for rule in cube(len(outcomes)))
        require(risk == (1-tv)/2, (indices, tv, risk))
        risks[indices] = risk
    require(all(risks[j] == Q(1, 2) for j in [(), (0,), (1,)]), risks)
    require(risks[0, 1] == sum(p)-2*p[0]*p[1] == Q(14, 100), risks)
    require(Q(10, 100) < risks[0, 1] < Q(15, 100), "risk thresholds")
    entropy = -sum(w*log(w) for w in (0.99, 0.01))
    require(round(entropy, 4) == 0.0560 and round(log(2), 4) == 0.6931, entropy)
    print(f"Statistics Bayes risk single = {float(risks[0,]):.2f}, "
          f"joint = {float(risks[0, 1]):.2f}. "
          f"Entropy = {entropy:.4f} vs log count = {log(2):.4f} nats.")


def check_sharper_grid(refine=True):
    """Check the two refined Section 7 estimates without building the full grid."""
    from math import ceil, floor, isqrt, pi

    delta = Q(3, 4000)
    old_h = delta / Q("0.03")
    old_radius = Q("0.05") / old_h
    c0 = (0.05 * 0.03 / sqrt(3))**3 / 6
    require(old_radius == 2, "original central radius in grid steps")
    old_cube = (2*isqrt(int(old_radius**2 / 3)) + 1)**3
    old_ball = sum(i*i + j*j + l*l <= old_radius**2
                   for i, j, l in product(range(-2, 3), repeat=3))
    require((old_cube, old_ball) == (27, 33), "original central grid counts")
    old_factor = c0 / float(delta**3)
    close(old_factor, 4/(9*sqrt(3)))
    print(f"Original   c0 = {c0:.10g}. At delta = 3/4000 the lower bound is "
          f"{old_factor:.4f} k. Central groups per copy: {old_cube} in the "
          f"cube, {old_ball} in the ball.")

    # Projection onto the most displaced axis bounds the squared distance
    # to the opposite guard below by r^2 + 1/4 + r/sqrt(3).
    A, B = Q("0.505"), Q("0.49")
    h, limit = delta/B, Q(1, 640)
    guard, r = Q("0.5"), Q("0.625")
    grid, central, cover = Q("0.63"), Q("0.499"), Q("0.497")
    require(h <= limit, "mesh bound")
    gap = 1 - guard**2 - r**2
    require(gap > 0 and r**2 > 3*gap**2, "guard confinement")
    require(guard + central < 1-delta, "central point passes all guards")
    for slack in (grid-r, central-cover):
        require(slack > 0 and 3*limit**2 < 4*slack**2, "rounding radius")
    require(A > Q(1, 2), "axial exclusion by a - h/2 > 1")

    # At the near endpoint d=sqrt(3)h, the difference of squares,
    # divided by h, is affine and increasing. Bound it at h=1/640.
    slope = (1-A)**2 + 2 - B**2
    require(slope > 0 and 2*(A+B-1) + slope*limit < 0, "near envelope")
    far = Q("1.13")
    require(grid + central <= far, "range of other centers")
    excess = (1 + A*limit)**2 + far**2 - (1-delta)**2
    require(excess > 0 and 3*excess**2 < 4*far**2, "far envelope")

    # Direct distances in one grid cell and to representative grid offsets.
    # Test squared distances to all six sites, without using the envelope.
    a = 1 + A*h
    sites = [tuple(sign*a if i == axis else 0 for i in range(3))
             for axis, sign in product(range(3), (-1, 1))]

    site_checks = 0

    def nearest_squared(point):
        nonlocal site_checks
        site_checks += len(sites)
        return min(sum((u-v)**2 for u, v in zip(point, site)) for site in sites)

    for signs in product((-1, 1), repeat=3):
        corner = tuple(sign*h/2 for sign in signs)
        require(nearest_squared(corner) > 1, "cell corner exclusion")
    for step in (1, 2, 100, 400):
        for offset in product((-step, 0, step), repeat=3):
            point = tuple(i*h for i in offset)
            if 0 < sum(x*x for x in point) <= far**2:
                require(nearest_squared(point) < (1-delta)**2, offset)
    require(site_checks == 6*(8 + 4*26), "representative distance count")
    for k in (6, 7, 10, 100):
        m = k-5
        require(m <= k and 6+m-1 == k and 6*m >= k, "copy count")

    # In the folded half-cube the extreme points below the bisector have
    # patterns (0,0,0), (1/2,0,0), (1/2,1/4,0) up to permutation.
    vertices = [(0, 0, 0), (2, 0, 0), (2, 1, 0)]
    require(max(sum(x*x for x in v) for v in vertices) == 5, "BCC radius")
    # Independent integer sample in units of 1/16 of the cell spacing.
    worst = max(min(sum(i*i for i in v), sum((8-i)**2 for i in v))
                for v in product(range(9), repeat=3))
    require(Q(worst, 16**2) == Q(5, 16), "BCC sample and tight vertex")
    s = 4*float(delta)/sqrt(5)
    close(s*sqrt(5)/4, float(delta))
    c1 = 4*pi/18 * float((cover*B)**3)
    c2 = 5*sqrt(5)*pi/24
    close(c2/float(delta**3), 2*(4*pi/3)/s**3)

    # Rational enclosures certify the rounding of the large integer bounds.
    # For pi use Machin's identity and the alternating series for atan(1/n).
    def atan_bounds(n):
        partial = sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(12))
        return partial, partial + Q(1, 25*n**25)

    p, q = atan_bounds(5)
    u, v = atan_bounds(239)
    pi_lo, pi_hi = 16*p-4*v, 16*q-4*u
    scale = 10**16
    root = isqrt(5*scale**2)
    coef_lo = 5*Q(root, scale)*pi_lo/24
    coef_hi = 5*Q(root+1, scale)*pi_hi/24
    safe = Q("0.01")
    require(4*pi_lo*(cover*B)**3/18 > safe, "lower coefficient")
    lower = ceil(6*safe/delta**3)
    upper = floor(1 + 6*coef_lo/delta**3)
    require(upper == floor(1 + 6*coef_hi/delta**3), "upper rounding")
    require((lower, upper) == (142222223, 20814265870), "endpoint bounds")
    print(f"Refined    Lower coefficient {c1:.10f} > 0.01. "
          f"BCC upper coefficient {c2:.10f}.")
    print(f"Endpoint   {lower:,} <= M(6, 3/4000) <= {upper:,} "
          "(using 0.01 for the lower coefficient).")



    if refine:
        # Keep the actual volume coefficient for k=6 and certify the ceiling
        # with rational bounds on pi. No float is used in the rounding.
        factor = Q(4, 3)*(cover/h)**3
        lo = ceil(factor*pi_lo)
        hi = ceil(factor*pi_hi)
        require(lo == hi == 143404318, "unrounded volume certificate")
        require(cover/h == Q(24353, 75), "radius used for volume")
        require(central/h == Q(24451, 75), "central lattice radius")
        N = floor((central/h)**2)
        require(N == 106284, "integer squared radius")
        # Count all integer triples by horizontal columns, then count them
        # independently in a nonnegative, ordered octant with symmetry weights.
        radius = isqrt(N)
        total = 0
        for i in range(-radius, radius+1):
            span = isqrt(N-i*i)
            for j in range(-span, span+1):
                total += 2*isqrt(N-i*i-j*j)+1
        # In each orbit take 0 <= i <= j <= l. Signs give 2 per positive
        # entry and permutations give 1, 3 or 6. Sum the l>j tail at once.
        symmetry = 0
        for i in range(isqrt(N//3)+1):
            for j in range(i, isqrt((N-i*i)//2)+1):
                last = isqrt(N-i*i-j*j)
                require(last >= j, "ordered coordinate domain")
                weight = (2 if i else 1)*(2 if j else 1)
                symmetry += weight*(2 if j else 1)*(1 if i == j else 3)
                symmetry += weight*2*(3 if i == j else 6)*(last-j)
        require(total == symmetry == 145138925, "central integer triple count")
        require(lower < lo < total < upper, "refinement order")
        r_limit = (sqrt(10)-1)/(2*sqrt(3))
        close(r_limit*r_limit+r_limit/sqrt(3)+0.25, 1)
        require(r_limit < float(r), "six guards")
        print(f"Volume     Unrounded volume gives M >= {lo:,}. "
              f"Guard radius supremum {r_limit:.9f}.")
        print(f"Lattice    Two counts give {total:,} necessary central groups. "
              f"{total:,} <= M(6, 3/4000) <= {upper:,}.")


def check_vortex(compare_images=True):
    """Derive the three records from independent sampled phase contours."""
    from cmath import exp as cexp, phase
    from math import fsum, pi

    def circulation(center, radius, weights, points, direction=1):
        # L = 1. A smooth, nonconstant, nowhere-zero prefactor has no winding.
        values = []
        for j in range(points):
            z = center + radius*cexp(2j*pi*direction*j/points)
            psi = cexp(0.14j*z)*z**weights[0]*(z-1)**weights[1]
            require(abs(psi) > 1e-7, "contour hits a core")
            values.append(psi)
        steps = [phase(b/a) for a, b in zip(values, values[1:]+values[:1])]
        require(max(map(abs, steps)) < pi/2, "refine winding discretization")
        number = fsum(steps)/(2*pi)
        close(number, round(number))
        return round(number)

    masks = cube(3)
    weights = cube(2)
    answers = tuple(x ^ y for x, y in weights)
    checks = 0
    windings = 0
    images = []
    for radius, expected, groups in [
            (0.5, (0, 0, 1, 1), [(0, 2), (1,)]),
            (1.5, (0, 1, 1, 2), [(0, 2), (1, 2)])]:
        paths = ((0, 0.125), (1, 0.125), (0, radius))
        result = []
        for w in weights:
            raw = []
            for center, r in paths:
                incidence = sum(w[i] for i in (0, 1) if abs(center-i) < r)
                for N, sense, shift in product((64, 256), (-1, 1), (0, 0.02j)):
                    observed = circulation(center+shift, r, w, N, sense)
                    require(observed == sense*incidence, (w, r, observed))
                    windings += 1
                raw.append(observed)  # final direction is positive
            result.append(tuple(raw))
        require(tuple(row[-1] for row in result) == expected, result)
        words = tuple(tuple(x % 2 for x in row) for row in result)
        images.append(dict(zip(weights, words)))
        require(minimal_sets(words, answers) == set(map(frozenset, groups)), words)
        for mask in masks:
            J = tuple(i for i in range(3) if mask[i])
            restricted = tuple(project(row, J) for row in words)
            for b, e in product(range(2), range(3)):
                good = unambiguous(restricted, answers, b, e)
                distance = min(sum(mask[i] for i in group) for group in groups)
                require(good == (distance >= 2*b + e + 1), (J, b, e))
                checks += 1
            if all(mask):
                require(unambiguous(restricted, answers, 0, 1) == (radius > 1),
                        "one erasure")
        bits = ''.join(str(row[-1]) for row in words)
        print(f"Carrier    rho/L = {radius}. Raw C = {expected}, parity C = {bits}.")
        # With simultaneous release, check the best receiver position among all
        # singletons and midpoints on three collinear sites (sufficient in 1-D).
        for locations in ((0, 5, 8), (0, 2, 9), (8, 4, 0), (1, 2, 3)):
            candidates = {(a+c)/2 for a, c in product(locations, repeat=2)}
            feasible = []
            for y in candidates:
                for reach in sorted({abs(x-y) for x in locations}):
                    J = tuple(i for i, x in enumerate(locations) if abs(y-x) <= reach)
                    if unambiguous(tuple(project(w, J) for w in words), answers, 0, 0):
                        feasible.append(reach)
                        break
            a, b, c = locations
            predicted = min(abs(a-b), abs(c-b))/2 if radius < 1 else 0
            close(min(feasible), predicted)
    print(f"Carrier    {windings} winding checks and {checks} decoder checks passed. "
          "Eight timing comparisons passed.")


    if compare_images:
        small, large = images
        require(set(small) == set(large) == set(cube(2)), "identical domains")
        require(len(set(small.values())) == len(set(large.values())) == 4,
                "both measurement maps injective")
        for a, b in weights:
            require(small[a, b] == (a, b, a), "smaller contour")
            require(large[a, b] == (a, b, a ^ b), "larger contour")
            require((small[a, b][2] ^ large[a, b][2]) == b, "bit difference")
        parity_image = {w for w in cube(3) if sum(w) % 2 == 0}
        require(set(large.values()) == parity_image, "image equals (9.2)")
        require(len(set(small.values()) & parity_image) == 2, "image overlap")
        print("Images     Four common inputs. Two four-word images. "
              "The third bit changes exactly when m2 = 1.")


def check_clearance():
    """Independent closed-tube and circle intersection checks, in units L=1."""
    total = 0
    for eps in (Q(1, 16), Q(1, 32), Q(1, 64)):
        # Include all three boundary points and test either side of each.
        for i in range(1, 257):
            r = Q(i, 128)
            allowed = eps < r < 1-eps or r > 1+eps
            # Direct tube test: for every preparation, the entire metric disk
            # around each occupied site must be inside or outside the circle,
            # with tangency forbidden. Check squared distances to the sites.
            uniform = True
            for w in cube(2):
                for j in (0, 1):
                    if not w[j]:
                        continue
                    outside = j*j > (r+eps)**2
                    inside = r > eps and j*j < (r-eps)**2
                    uniform = uniform and (outside or inside)
            require(uniform == allowed, (eps, r))
            if r in (eps, 1-eps, 1+eps):
                require(not uniform, "closed tube includes the boundary")
            if allowed:
                incidence = tuple(int(j*j < r*r) for j in (0, 1))
                require(incidence == ((1, 0) if r < 1 else (1, 1)), (eps, r))
            total += 1
    print(f"Corridor   {total} radii/clearance tests passed, including tangencies.")


def check_loss_count():
    """Check the finite counting implication, conditional on joint continuation."""
    tests = 0
    for n in range(1, 7):
        for D in cube(n):
            for q in range(1, sum(D)+1):
                for lost in cube(n):
                    excluded = sum(d*l for d, l in zip(D, lost))
                    survives = sum(d*(1-l) for d, l in zip(D, lost))
                    require((survives < q) == (excluded >= sum(D)-q+1),
                            "count for one distinguishing set")
                    tests += 1
    print(f"Extension  {tests} finite loss-count cases passed. "
          "Physical extendibility is an assumption of this check.")



def verify_support_search():
    """Compare enumeration of sufficient sets and of supports on weighted lines."""
    # Double all completion times so every operation below is integral.
    from random import Random
    rng = Random(32017)
    cases = 0
    for n in range(3, 9):
        for _ in range(24):
            x = [rng.randrange(-8, 9) for i in range(n)]
            eta = [rng.randrange(-5, 5) for i in range(n)]
            q = rng.randint(1, min(3, n))
            groups = [set(rng.sample(range(n), rng.randint(q, n)))
                      for j in range(rng.randint(2, 7))]

            def sufficient(J):
                return all(len(G & J) >= q for G in groups)

            # A feasible interval opens at the largest of the pair delays.
            def time2(J):
                return max(eta[i]+eta[j]+abs(x[i]-x[j]) for i in J for j in J)

            brute = min(time2(J) for J in
                        (set(i for i in range(n) if mask >> i & 1)
                         for mask in range(1, 1 << n)) if sufficient(J))
            candidates = []
            for size in (1, 2):
                for I in combinations(range(n), size):
                    left = max(eta[i]+x[i] for i in I)
                    right = max(eta[i]-x[i] for i in I)
                    t, y = left+right, left-right
                    actual = {i for i in range(n) if 2*eta[i]+abs(2*x[i]-y) <= t}
                    if sufficient(actual):
                        candidates.append(t)
            require(candidates and min(candidates) == brute, "support search")
            cases += 1

    # In 3D the regular tetrahedron needs all four sites as a support.
    vertices = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    require(all(sum(p[i] for p in vertices) == 0 for i in range(3)), "centroid")
    require(all(sum(x*x for x in p) == 3 for p in vertices), "radius squared")
    for p in vertices:
        # The opposite face has radius squared 8/3 at -p/3.
        require(all(sum((3*u+v)**2 for u, v in zip(q, p)) == 24
                    for q in vertices if q != p), "face test")
    print(f"Supports   {cases} weighted-line tasks agree with exhaustive search. "
          "Four-site tetrahedral support checked.")


def verify_simplex():
    """Exact inequalities used in Proposition 7.3."""
    from math import isqrt, ceil
    D = Q(3, 4000)
    r, g, test = Q(".67"), Q(".46"), Q(".525")
    deficit = 1-r*r-g*g
    require(deficit > 0 and (2*r*g)**2 > 3*deficit**2, "guard containment")
    require(test+g < 1-D, "witness set")
    require(1+Q(".01")*D-D/200 > 1, "net")
    split = Q(".66")
    require(3*D < Q("3.1")*D < split and split*Q(".8") > test, "orientation")
    # At 3.1 delta, divide by delta and evaluate the decreasing bound at D.
    require(Q("3.1")*(Q(2, 3)-Q("3.1")*D) > Q("2.02"), "near endpoint")
    for H, t in [(Q(1, 3), split), (Q(".60"), split), (Q(".60"), r+test)]:
        require(t*(2*H-t) > Q("2.02")*D, "far endpoint")
    cap = Q("1.014")
    require((Q("2.02")+Q("3.1")**2*D)/2 < cap, "polar bound")

    # Alternating arctangent series with Machin's identity.
    def bounds(x):
        lo = sum(Q((-1)**i, (2*i+1)*x**(2*i+1)) for i in range(12))
        return lo, lo+Q(1, 25*x**25)
    a, b = bounds(5)
    c, d = bounds(239)
    p_lo, p_hi = 16*a-4*d, 16*b-4*c
    scale = 10**14
    u = isqrt(3*scale**2)
    z_lo, z_hi = Q(u, scale), Q(u+1, scale)
    c2 = p_lo*test**2/(3*z_hi*cap**2)
    c3 = p_lo*test**3/(6*z_hi*cap**3)
    c3_upper = p_hi*test**3/(6*z_lo*cap**3)
    require(c2 > Q(".16") and c3 > Q(".04"), "exclusion volumes")
    lower = ceil(3*c3/D**3)
    require(lower == ceil(3*c3_upper/D**3) == 298359249, "three copies")
    print(f"Simplex    Coefficients {float(c2):.9f} and {float(c3):.9f}. "
          f"M(6, 3/4000) >= {lower:,}.")


def verify_pairs():
    """Check scale-uniform inequalities for Appendix A, using rational arithmetic."""
    # Planar convexification, outer approximation, and return to the anchor ball.
    require(Q(1, 3)-Q(9, 400)-Q(5, 36) > 0, "weighted squared-distance gap")
    require(Q(1, 8)*(2-Q(1, 4))-Q(1, 64) > 0, "net projection gap")
    require(Q(1, 3)-Q(1, 16)-Q(1, 8) == Q(7, 48), "transferred slack")

    # For 0 < h <= H the worst endpoints after dividing by h are rational.
    H = Q("0.0001")
    low, high = Q("1.385"), Q("1.445")
    require(low**2 < 1+Q(".96")**2 and
            high**2 > 1+Q("1.04")**2+Q(".04")**2, "norm interval")
    require(Q(".7")*H < Q(".01")**2, "grid reaches all guarded coordinates")
    require(Q(1, 2)/(1+Q(".6")*H) > Q(".49"), "A penalty")
    require(Q("1.0032")/(2*(1-Q(".02")*H)) < Q(".502"), "graph penalty")
    A_up = Q(".54")/low + (2/low-Q(".49"))*Q(".175")
    require(A_up < Q(".56") < Q(".60")/(1+Q(".6")*H), "A unit rejection")
    require(Q(".04")/high > Q(".02")/(1-Q(".02")*H), "B unit rejection")
    require(Q(".96")/high-Q(".502")*Q(".02") > Q(".65") and
            2/high-Q(".502") > Q(".88"), "graph score")
    require(min(Q(".65"), Q(".88")*Q(".7")) > Q(".61"), "grid margin")
    require(Q(".995")+Q(".003") < 1-H/100, "central guard margin")
    print("Pairs      Planar convexification, outer approximation, and saddle "
          "inequalities passed.")



def check_complete_records():
    """Verify factorization, pooling and the binary decision bound on four inputs."""
    records = tuple(cube(4))  # all binary-valued maps on four alternatives
    binary_rules = tuple(cube(2))
    total = blocked = 0
    for r in records:
        recover = {tuple(rule[t] for t in r) for rule in binary_rules}
        for post in binary_rules:
            gr = tuple(post[t] for t in r)
            after = {tuple(rule[t] for t in gr) for rule in binary_rules}
            require(after <= recover, "no new answer from processing")
        for f in records:
            collisions = [(i, j) for i, j in combinations(range(4), 2)
                          if r[i] == r[j] and f[i] != f[j]]
            require(bool(collisions) == (f not in recover), "factorization")
            if collisions:
                blocked += 1
                # On a cross-answer pair the same Bernoulli law must serve both.
                require(min(max(p, 1-p) for p in (Q(j, 10) for j in range(11)))
                        == Q(1, 2), "binary minimax probability")
            for s in records:
                joint = tuple(2*x + y for x, y in zip(r, s))
                exact = any(tuple(rule[t] for t in joint) == f for rule in records)
                require(exact == all(s[i] != s[j] for i, j in collisions),
                        "target-specific augmentation")
                total += 1
    require((blocked, total) == (196, 4096), "counts for binary records")
    print(f"Records    {blocked} obstructed map/target pairs. "
          f"All {total} two-record recovery tests passed.")


def check_sky_response():
    """Check the linear algebra with rational test matrices, not fitted CMB data."""
    def dot3(x, y):
        return sum(a*b for a, b in zip(x, y))

    def minus(x, y):
        return tuple(a-b for a, b in zip(x, y))

    def scale(k, u):
        return tuple(k*a for a in u)

    def cross(x, y):
        return tuple(x[i]*y[j]-x[j]*y[i] for i, j in ((1, 2), (2, 0), (0, 1)))

    def sq(x):
        return dot3(x, x)

    def project(x, d):
        return scale(Q(dot3(x, d), sq(d)), d) if sq(d) else (0, 0, 0)

    def residual(x, directions):
        for d in directions:
            x = minus(x, project(x, d))
        return x

    def row_basis(rows):
        basis = []
        for row in rows:
            r = residual(row, basis)
            if sq(r):
                basis.append(r)
        return basis

    axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    ranks = Counter()
    gains = contrasts = 0
    for p, q in product(product((-1, 0, 1), repeat=3), repeat=2):
        rows = (p, q)
        basis = row_basis(rows)
        ranks[len(basis)] += 1
        normal = cross(p, q)
        line = p if sq(p) else q
        if sq(normal):
            n = normal
        elif sq(line):
            n = next(cross(line, a) for a in axes if sq(cross(line, a)))
        else:
            n = axes[0]
        require(sq(n) > 0 and not dot3(p, n) and not dot3(q, n),
                "nonzero invisible profile")
        for w in axes:
            u = residual(w, basis)
            # Independent projection by rank, using the cross product in rank two.
            direct = project(w, normal) if sq(normal) else minus(w, project(w, line))
            require(direct == u, "projection by rank")
            require(all(not dot3(u, x) for x in rows), "two equal records")
            require(dot3(w, u) == sq(u), "antipodal lower bound")
            require(not sq(residual(minus(w, u), basis)), "attaining row estimator")
            contrasts += 1
            for s in (p, (1, 1, 0), (1, 0, 1), (0, 1, -1)):
                v = residual(s, basis)
                predicted = Q(dot3(u, v)**2, sq(v)) if sq(v) else Q(0)
                updated = residual(w, row_basis((s, p, q)))
                require(sq(u)-sq(updated) == predicted, "gain per squared radius")
                gains += 1
    require(ranks == Counter({0: 1, 1: 104, 2: 624}), "matrix rank counts")
    # The article's worked example uses radius squared 6.
    t, e = (1, 1, 1), (0, 1, 2)
    n, w = (1, -2, 1), (0, 1, 0)
    for sign in (1, -1):
        a = scale(sign, n)
        require(sq(a) == 6 and (dot3(t, a), dot3(e, a)) == (0, 0)
                and dot3(w, a) == -2*sign, "worked pair")
    for extra, error2 in (((), 4), (((1, 2, 3),), 4), (((1, 0, 1),), 0)):
        require(6*sq(residual(w, row_basis((t, e)+extra))) == error2,
                "exact worst-case error")
    require(minus(t, (1, 0, 1)) == w, "exact added-channel decoder")
    print(f"Sky        {sum(ranks.values())} illustrative matrices, "
          f"{contrasts} contrast tests and {gains} gain tests passed.")
    print("Example    Sharp errors 2, 2, 0 for two rows, a redundant row, "
          "and an informative row, respectively.")

    # Bound sharpness via two profiles with identical perturbed measurements.
    cases = 0
    for epsilon, nu in product((Q(k, 8) for k in range(-16, 17)),
                                (Q(j, 8) for j in range(17))):
        sharp = min(Q(2), nu/abs(epsilon)) if epsilon else Q(2)
        t = sharp/2
        reports = []
        for sign in (-1, 1):
            a = scale(sign*t, n)
            noise = -2*epsilon*sign*t
            require(sq(a) <= 6 and abs(noise) <= nu, "allowed witness")
            y1, y2 = dot3((1, 1, 1), a), dot3((0, 1, 2), a)
            z = y1+y2+epsilon*(a[0]+a[2])+noise
            reports.append((y1, y2, z))
            require(abs(a[1]) == sharp, "sharp endpoints")
        require(reports == [(0, 0, 0)]*2, "colliding reports")
        # Test the attaining rule on small integer profiles and both noise signs.
        for a in ((1, -2, 1), (0, 1, 0), (2, 1, -1), (-1, 1, 2)):
            y1, y2 = sum(a), a[1]+2*a[2]
            for noise in (-nu, nu):
                z = y1+y2+epsilon*(a[0]+a[2])+noise
                estimate = (y1-(z-y1-y2)/epsilon
                            if epsilon and nu < 2*abs(epsilon) else Q(y1, 3))
                require(abs(estimate-a[1]) <= sharp, "attaining rule")
        cases += 1
    print(f"Precision  {cases} response/noise pairs passed, including zero response, "
          "zero noise and equality at the threshold.")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    versions = parser.add_mutually_exclusive_group()
    versions.add_argument("--v1", action="store_true",
                        help="Run only the first edition's verification cases.")
    versions.add_argument("--v2", action="store_true",
                          help="Reproduce the checks and output of the second edition.")
    versions.add_argument("--v31", action="store_true",
                          help="Reproduce the verification output of version 3.1.")
    versions.add_argument("--v32", action="store_true",
                          help="Reproduce the verification output of version 3.2.")
    args = parser.parse_args()
    check_decoding(legacy=args.v1 or args.v2)
    check_cyclic()
    check_delay_experiment()
    check_geometry()
    check_grid()
    check_clocks()
    check_statistics()
    if not args.v1:
        check_sharper_grid(refine=not args.v2)
        check_vortex(compare_images=not args.v2)
        check_clearance()
        check_loss_count()
    if not (args.v1 or args.v2 or args.v31):
        verify_support_search()
        verify_simplex()
        verify_pairs()
        if not args.v32:
            check_complete_records()
            check_sky_response()
    print("All checks passed.")
