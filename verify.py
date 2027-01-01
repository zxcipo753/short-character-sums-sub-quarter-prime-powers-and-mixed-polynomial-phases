#!/usr/bin/env python3
"""Exact finite tests for short character sums. Requires Python 3.8 or later.

Run with python3 -I -B -W error verify.py. No files or third-party packages
are needed. The analytic estimates and limiting arguments are in the paper.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, factorial, gcd, isqrt, prod


# The prime cube, from contact sampling to the interval estimate.
def check_cube_exponents():
    # Powers of H in the grid and the scalar argument.
    gamma = F(1, 20000)
    m = F(1, 2)
    pair_loss = 2
    intersection_loss = 3 * pair_loss
    directions_loss = 1 + intersection_loss
    assert m > gamma * directions_loss
    density_loss = intersection_loss + 2
    side_loss = density_loss - 1
    sumset_loss = 1 + 5 * density_loss
    assert (directions_loss, side_loss, sumset_loss) == (7, 7, 41)
    rectangle_loss = 2 * side_loss
    common_area_loss = 2 * rectangle_loss + 2
    common_side_loss = common_area_loss + 1
    ratio_count_loss = directions_loss + common_area_loss + 2
    chain_loss = 4 * sumset_loss + 2 * common_side_loss + side_loss
    diagonal_loss = 2 * sumset_loss + side_loss
    assert (common_side_loss, ratio_count_loss, chain_loss, diagonal_loss) == (31, 39, 233, 89)
    k_loss = max(chain_loss, diagonal_loss) + side_loss
    diff = 1 + 1 + 5
    ratio = 2 * diff
    shifted = 1 + ratio + 5
    pivot = 1 + shifted + 1 + 5
    assert (k_loss, diff, ratio, shifted, pivot) == (240, 7, 14, 20, 27)
    total = 2 * ratio_count_loss + k_loss * pivot + side_loss
    assert total == 6565 and total * gamma < m
    # Constants used in the dense-graph extraction.
    assert F(1, 4) - F(64, 512) == F(1, 8)
    assert 4 * F(1, 32) + 2 * F(1, 8) < 1

    beta = F(1, 10**6)
    k = 2 * 10**6
    delta = F(1, 2_000_000)
    eta = F(1, 30_000_000_000_000)
    assert beta * k == 2 and gamma == 50 * beta
    for u in (1, 2):
        assert (u - beta) / u < 1
    height = beta / 2
    # Compare the two-digit estimate to the weaker one obtained
    # by allowing an extra factor p^(2 beta) for the final digit.
    vertical = beta + 2 * height
    e3 = 2 - gamma
    bases = ((-2 + beta) + 3 + e3 + 6 * height) / 6
    assert bases == m - 23 * beta / 3 < m
    prefixes = 1 + bases
    exceptional = prefixes + vertical
    assert exceptional == 3 * m - 17 * beta / 3
    length = 3 * (F(1, 4) - delta)
    a = length - 2 * beta
    an = a + length
    assert 0 < a < length < 1 and a + beta - length == -beta
    assert 1 < an == 3 * m - 5 * beta < 3
    transfer = (an - exceptional) / 2
    deletion = min(beta, beta / 2) / 2
    assert transfer == beta / 3
    assert (an-prefixes)/2 == 4*beta/3
    assert min(transfer, deletion, height) > beta / 5
    assert beta / (5 * k) == 3 * eta < beta
    print("Exact exponents passed. delta =", delta, "eta =", eta)


def check_sampling():
    # Condition on the marked function. Count all no-match samples.
    cases = 0
    for n in range(3, 25):
        for size in range(2, n):
            for matches in range(1, n):
                miss = F(comb(n - 1 - matches, size - 1), comb(n - 1, size - 1))
                assert miss <= F(n - matches, n) ** (size - 1)
                if 2 * matches * (size - 1) >= n:
                    # (1-x)^j <= 1/(1+jx) for 0 <= x <= 1.
                    assert 1 - miss >= F(1, 3)
                cases += 1
    print("Marked-sample counts passed.", cases, "cases")


def unit_indices(p, depth=3):
    """Use a directly enumerated cyclic list as an independent character model."""
    q = p**depth
    order = (p - 1) * p**(depth-1)
    for g in range(2, q):
        if g % p == 0:
            continue
        indices = {}
        v = 1
        while v not in indices:
            indices[v] = len(indices)
            v = v * g % q
        if len(indices) == order:
            assert v == 1
            assert all((x in indices) == (x % p != 0) for x in range(q))
            return indices
    raise AssertionError("No generator in the test unit group")


def jet(p, x, shifts):
    if any((x + b) % p == 0 for b in shifts):
        return None
    inv = [pow(x + b, -1, p**2) for b in shifts]
    return sum(inv) % (p**2), -sum(t * t for t in inv) % p


def principal(p, indices):
    p2 = p**2
    half = pow(2, -1, p2)
    log = [(t - p * t * t * half) % p2 for t in range(p2)]
    assert len(set(log)) == p2
    for t, u in product(range(p2), repeat=2):
        assert log[(t + u + p*t*u) % p2] == (log[t] + log[u]) % p2
    c = indices[1 + p] // (p - 1) * pow(log[1], -1, p2) % p2
    assert c % p != 0
    for v in range(p2):
        assert indices[1 + p*v] == (p - 1) * (c * log[v] % p2)
    return c


def lift_tests():
    regular = excluded = removed = checked = 0
    contacts = Counter()
    for p, bmax, k in [(5, 4, 2), (7, 6, 3), (11, 8, 3), (13, 9, 4)]:
        p2, q, order = p*p, p**3, (p-1)*p*p
        idx = unit_indices(p)
        c = principal(p, idx)
        half = pow(2, -1, p)
        subsets = list(combinations(range(1, bmax+1), k))
        n = len(subsets)
        repeat_mass = bmax**k - n * factorial(k)
        assert 0 <= repeat_mass <= comb(k, 2) * bmax**(k-1)
        for x in range(p):
            cells = {}
            for b in subsets:
                pair = jet(p, x, b)
                if pair is None:
                    excluded += 1
                    assert all(any((x + p*t + v) % p == 0 for v in b) for t in range(p2))
                    continue
                regular += 1
                u, v = pair
                cells[b] = u, v
                initial = sum(idx[x + z] for z in b)
                for t in range(p2):
                    # A different base representative changes the high digit linearly.
                    if t < p:
                        assert jet(p, x + p*t, b) == ((u + p*t*v) % p2, v)
                    direct = sum(idx[(x + p*t + z) % q] for z in b)
                    fourier = initial + (p - 1)*c*(t*u + p*t*t*half*v)
                    # Equality of exponents for a generator implies equality
                    # after multiplication by every character index.
                    assert (direct - fourier) % order == 0
                    checked += 1
            value = Counter(u % p for u, v in cells.values())
            tangent = Counter((u % p, v) for u, v in cells.values())
            contacts[1] += sum(h for h in value.values() if h > 1)
            contacts[2] += sum(h for h in tangent.values() if h > 1)
            # Test both jet orders using the stricter cut floor(n/p^j).
            good = [(u, v) for u, v in cells.values()
                    if value[u % p] <= 1 + n // p and tangent[u % p, v] <= 1 + n // p2]
            removed += len(cells) - len(good)
            assert max(Counter(u % p for u, v in good).values(), default=0) <= 1 + n // p
            assert max(Counter((u % p, v) for u, v in good).values(), default=0) <= 1 + n // p2
            assert sum(h*h for h in Counter(good).values()) <= (1 + n // p2)*len(good)
    assert checked == 250_224
    assert contacts[1] and contacts[2] and excluded and removed
    print("Lift identity passed.", checked, "tuple-lifts,", regular, "regular tuples,",
          excluded, "poles,", removed, "toy deletions,", contacts[2], "tangent incidences")


def reduce_p2(p, coefficients):
    """Reduce an integer combination of roots modulo Phi_(p^2)."""
    top = p*(p-1)
    return [coefficients[i] - coefficients[top + i % p] for i in range(top)]


def gauss_tests():
    # Evaluate the complete lift polynomial and its squared norm.
    classes = Counter()
    for p in (5, 7, 11, 13):
        p2 = p*p
        for d, v in product(range(p2), range(p)):
            coeff = p*v*pow(2, -1, p)
            hist = Counter((t*d + t*t*coeff) % p2 for t in range(p2))
            hist = {i: a for i, a in enumerate(reduce_p2(p, hist)) if a}
            sq = Counter()
            for a, na in hist.items():
                for b, nb in hist.items():
                    sq[(a-b) % p2] += na*nb
            expected = 0 if d % p else (p**3 if v else (p**4 if d == 0 else 0))
            assert reduce_p2(p, sq) == [expected] + [0]*(p2-p-1)
            classes["unmatched" if d % p else "simple" if v else "full" if not d else "zero"] += 1
    assert len(classes) == 4
    print("Exact squared Gauss norms passed.", dict(classes))


def frequency_tests():
    # Compare a sixth moment by direct evaluation in the cyclotomic ring
    # with its expansion by equality of frequency sums.
    examples = strict = 0
    for p in (7, 11, 13):
        p2 = p*p
        for c, upper in [(1, 0), (p+2, 1), (p2-1, 3)]:
            params = [0, 1, 2, p-1]
            ts = [y + p*((upper*y*y + 2*y + upper) % p) for y in params]
            f = [(c*t % p2, c*t*t*pow(2, -1, p) % p) for t in ts]
            assert [(r*pow(c, -1, p) % p, 2*s*pow(c, -1, p) % p) for r, s in f] == [
                (y, y*y % p) for y in params]
            weights = [(2 + j**3 + upper*j) % p2 for j in range(len(f))]
            triples = defaultdict(list)
            projected = Counter()
            for inds in product(range(len(f)), repeat=3):
                r = sum(f[j][0] for j in inds) % p2
                s = sum(f[j][1] for j in inds) % p
                triples[r, s].append(sum(weights[j] for j in inds) % p2)
                projected[r % p, s] += 1
            before = sum(len(v)**2 for v in triples.values())
            after = sum(v*v for v in projected.values())
            assert before <= after
            strict += int(before < after)
            rhs = Counter()
            for ws in triples.values():
                for a, b in product(ws, repeat=2):
                    rhs[(a-b) % p2] += p**3
            lhs = Counter()
            for u, v in product(range(p2), range(p)):
                phases = [(w + r*u + p*s*v) % p2 for w, (r, s) in zip(weights, f)]
                cube = Counter((a+b+c0) % p2 for a, b, c0 in product(phases, repeat=3))
                for a, na in cube.items():
                    for b, nb in cube.items():
                        lhs[(a-b) % p2] += na*nb
            assert reduce_p2(p, lhs) == reduce_p2(p, rhs)
            examples += 1
    assert strict
    print("Weighted sixth moments passed.", examples, "cases,", strict, "strict projections")


def parabola_tests():
    cases = 0
    for p in (5, 7, 11, 13, 17):
        for n in range(1, isqrt(p) + 1):
            for ys in combinations(range(p), n):
                pairs = Counter(((a+b) % p, (a*a+b*b) % p) for a, b in product(ys, repeat=2))
                assert max(pairs.values()) <= 2
                points = {(u, (v + u*u) % p) for u, v in pairs}
                assert len(points) == len(pairs) <= p
                triples = Counter(((a+b+c) % p, (a*a+b*b+c*c) % p)
                                  for a, b, c in product(ys, repeat=3))
                energy = sum(v*v for v in triples.values())
                incidences = 0
                lines = set()
                assert max(triples.values()) <= 2*n
                for rank, ((w1, w2), mult) in enumerate(triples.most_common()):
                    slope, intercept = 2*w1 % p, (w2-w1*w1) % p
                    assert (slope, intercept) not in lines
                    lines.add((slope, intercept))
                    hits = sum((v-slope*u-intercept) % p == 0 for u, v in points)
                    assert mult <= 2*hits
                    if rank < p:
                        incidences += hits
                assert energy <= 6*n*incidences
                cases += 1
    print("Triple-sum and line counts passed.", cases, "parabola subsets")


def projective_tests():
    # Send the line y=0 to infinity by [x:y:z] -> [z-x:x:y].
    count = 0
    for p in (5, 7, 11, 13):
        image = {(x, y): ((1-x)*pow(y, -1, p) % p, x*pow(y, -1, p) % p)
                 for x in range(p) for y in range(1, p)}
        assert len(set(image.values())) == p*(p-1)
        for a in range(p):
            directions = {}
            for (x, y), (u, v) in image.items():
                direction = (x-a)*pow(y, -1, p) % p
                intercept = v if a == 0 else (u + (a-1)*pow(a, -1, p)*v) % p
                previous = directions.setdefault(direction, intercept)
                assert previous == intercept
                count += 1
            assert len(directions) == len(set(directions.values())) == p
    print("Projective changes passed.", count, "point-direction pairs")


def dilation_tests():
    same = pivot = 0
    for p in (5, 7, 11):
        for n in range(2, min(5, p)+1):
            for a in combinations(range(p), n):
                differences = {(x-y) % p for x, y in product(a, repeat=2)}
                ratios = {x*pow(y, -1, p) % p for x, y in product(differences, repeat=2) if y}
                if len(ratios) == p:
                    same += 1
                else:
                    r = next(z for z in ratios if (z+1) % p not in ratios)
                    assert len({(x+(r+1)*y) % p for x, y in product(a, repeat=2)}) == n*n
                    pivot += 1
                energy = 0
                size = []
                for w in range(p):
                    counts = Counter((x-w*y) % p for x, y in product(a, repeat=2))
                    size.append(len(counts))
                    e = sum(j*j for j in counts.values())
                    assert e*len(counts) >= n**4
                    energy += e
                assert energy == p*n*n + n**3*(n-1)
                for s, t in product(range(p), repeat=2):
                    assert size[s*t % p]*n <= size[s]*size[t]
                    for sign in (1, -1):
                        assert size[(s+sign*t) % p]*n**6 <= size[1]**5*size[s]*size[t]
    assert same and pivot
    print("Scalar collisions and dilation bounds passed.", same, "full ratio sets,", pivot, "pivots")


def check_cube_intervals():
    cases = 0
    for p in (5, 7, 11, 13):
        q = p**3
        idx = unit_indices(p)
        order = len(idx)
        for n in sorted({2, p//2, p-1, p+1, 2*p+3}):
            for amax in range(1, min(n, p-1)+1):
                divisor_count = sum(amax//d for d in range(1, amax+1))
                for start in (-9*q-2, -p-1, 0, p-2, q-1, 31*q+p//2, 10**14+1):
                    v = Counter()
                    for a in range(1, amax+1):
                        inverse = pow(a, -1, q)
                        for x in range(start+1, start+n+1):
                            z = x*inverse % q
                            v[z] += 1
                            for b in (1, 2, 4):
                                left, right = (x+a*b) % q, (z+b) % q
                                assert (left in idx) == (right in idx)
                                if left in idx:
                                    assert (idx[left]-idx[a]-idx[right]) % order == 0
                    vp = Counter()
                    for z, val in v.items():
                        vp[z % p] += val
                    vp2 = Counter()
                    for z, val in v.items():
                        vp2[z % (p*p)] += val
                    for mod, counts in ((p, vp), (p*p, vp2), (q, v)):
                        assert sum(counts.values()) == amax*n
                        square = sum(x*x for x in counts.values())
                        upper = (1+2*amax*n//mod)*(amax**2+2*n*divisor_count)
                        assert square <= upper
                        cases += 1
    print("Interval projections passed.", cases, "projected counts")


def check_nonresidue():
    # Write u/sqrt(e) = (1/4 - delta)/(1/4 - delta/2).
    delta = F(1, 2_000_000)
    ratio = (F(1, 4) - delta) / (F(1, 4) - delta/2)
    assert 0 < ratio < 1 and 2 * ratio**2 > 1  # e > 2 suffices for u > 1.
    assert 4 * (F(1, 4) - delta/2) == 1 - 2 * delta
    # Test the smooth-number count, including nonunits when X >= p.
    cases = primitive = 0
    for p in (5, 7, 11, 13):
        indices = unit_indices(p)
        order = len(indices)
        # Nontriviality at 1 + p^2 tests primitivity. In a cyclic group
        # of order m the kernel of character j has size gcd(m, j).
        for j in range(order):
            is_primitive = (j * indices[1+p*p]) % order != 0
            assert is_primitive == (j % p != 0)
            if is_primitive:
                assert gcd(order, j) <= p-1
                assert order // gcd(order, j*indices[1+p]) == p*p
                primitive += 1
        for x in (p-1, p, 2*p+3, p*p+1):
            primes = [n for n in range(2, x+1)
                      if all(n % d for d in range(2, isqrt(n)+1))]
            units = [n for n in range(1, x+1) if n % p]
            assert len(units) == x - x//p
            for y in range(1, x+1):
                large = [r for r in primes if r > y]
                exceptions = {n for n in units if any(n % r == 0 for r in large)}
                assert len(exceptions) <= sum(x//r for r in large)
                # All character powers trivial on the unit primes up to y.
                g = order
                for r in primes:
                    if r <= y and r != p:
                        g = gcd(g, indices[r])
                assert all(indices[n] % g == 0 for n in units if n not in exceptions)
                cases += 1
    print("Smooth-number and unit counts passed.", cases, "cases,", primitive, "primitive powers")


# Progressions, the lifted cubic and its inclusion matrix.
def check_prime_power_exponents():
    g = F(1, 10**7)
    ratio = (3 + 5)*2 + 1 + 1
    fiber = 17*ratio
    cube = 2**7
    final = max(ratio*cube, fiber + cube)
    good = 2*(5+2*10)
    defect = 10+3*good
    assert (ratio, fiber, cube, final, good, defect) == (18, 306, 128, 2304, 50, 160)
    assert (cube+36*fiber)*g < 1
    assert (cube+final)*g < F(1, 2)
    assert (cube+defect*final)*g < 1
    delta, eta = F(1, 2*10**10), F(1, 10**23)
    for j in (2, 3, 4):
        beta = F(1, 10**(10 if j == 4 else 6))
        k = (j-1)/beta
        assert k.denominator == 1
        ell = F(7, 10) if j == 2 else j*(F(1, 4)-beta/2)
        an = 2*ell-2*beta
        assert 1 < an < 2 and ell < 1
        if j == 2:
            pref = 1+2*beta
        elif j == 3:
            pref = 1+(3-F(1, 20000)+4*beta)/6
        else:
            pref = 1+(12-g+7*beta)/12
            assert pref == 2-993*beta/12
        saving = beta/(8 if j == 4 else 5)
        assert min((an-pref)/2, beta/2, beta/(2*(j-1))) > saving
        assert saving/(k*j) > 5*eta
        if j >= 3:
            assert ell <= j*(F(1, 4)-delta)
    assert F(1, 4)-delta-F(2, 9) > F(1, 40)
    for j in range(5, 1100):
        r = (j+7)//8 if j < 100 else 2*j//11
        d = (j-1)//r if j < 100 else 5
        D = j-d*r
        assert 2 <= d <= 7 and 9*r <= 2*j and j <= 100*D and D <= r
        if j >= 100:
            assert 6*r-j > 3 and 7*r-6 >= j and D >= 10
            assert F(D, 2)-3 >= F(D, 6)
    # The inducing character has the same set of nonunits.
    for j in range(3, 180):
        threshold = j*(F(1, 4)-delta)
        assert threshold > F(j, 5) + j*eta
        assert threshold > F(1, 2) + j*eta
        for i in range(2, j+1):
            if 5*i >= j:
                assert i*5*eta >= j*eta
                assert threshold >= (F(7, 10) if i == 2 else i*(F(1, 4)-delta))
    print('Prime-power exponent and progression checks passed.')


def check_fourth_power_phases():
    """Check the three lift coordinates against a full-period character."""
    cases = 0
    for p in (5, 7, 11):
        q = p**4
        period = p**3
        idx = unit_indices(p, 4)
        log_one = (1 - p*pow(2, -1, period) + p*p*pow(3, -1, period)) % period
        assert idx[1+p] % (p-1) == 0
        c = idx[1+p]//(p-1)*pow(log_one, -1, period) % period
        assert c % p
        for x in range(p):
            for shifts in combinations(range(1, min(p, 7)), 3):
                if any((x+b) % p == 0 for b in shifts):
                    continue
                initial = sum(idx[x+b] for b in shifts)
                inv = [pow(x+b, -1, period) for b in shifts]
                u = [((-1)**(a+1)*pow(a, -1, p**(4-a))
                      *sum(v**a for v in inv)) % p**(4-a) for a in (1, 2, 3)]
                # Taylor coefficient of f at index a-1 equals a U_a modulo p.
                for a in (1, 2, 3):
                    assert (a*u[a-1] - (-1)**(a-1)*sum(v**a for v in inv)) % p == 0
                for t in range(period):
                    direct = sum(idx[(x+p*t+b) % q] for b in shifts)
                    phase = t*u[0] + p*t*t*u[1] + p*p*t**3*u[2]
                    assert (direct-initial-(p-1)*c*phase) % len(idx) == 0
                    cases += 1
        for t in range(period):
            freq = tuple(c*t**a % p**(4-a) for a in (1, 2, 3))
            lift = t % (p*p)
            bounded = tuple(w*pow(c, -1, m) % m
                            for w, m in zip(freq, (p*p, p*p, p)))
            assert bounded == (lift, lift**2 % (p*p), lift**3 % p)
    assert cases == 241_400
    print("Fourth-power lift and projection identities", cases)



def matrix_test():
    triples = list(combinations(range(7), 3))
    quads = list(combinations(range(7), 4))
    a = [[F(int(set(t) <= set(s))) for t in triples] for s in quads]
    n = len(a)
    assert n == 35 == len(triples)
    for i, t in enumerate(triples):
        for j, u in enumerate(triples):
            assert sum(row[i]*row[j] for row in a) == int(i == j)+comb(len(set(t)&set(u)), 2)
    det = F(1)
    for i in range(n):
        t = next(j for j in range(i, n) if a[j][i])
        if t != i:
            det *= -1
            a[t], a[i] = a[i], a[t]
        det *= a[i][i]
        for j in range(i+1, n):
            c = a[j][i]/a[i][i]
            a[j] = [v-c*w for v, w in zip(a[j], a[i])]
    assert det == -47_775_744 == -4*3**6*2**14
    print('Exact inclusion determinant:', det)


def cube_lift_tests():
    count = 0
    for p in (5, 7, 11):
        R = p*p
        half = pow(2, -1, R)
        for variant in (0, 1):
            s = [x+p*((variant*x**4+2*x**3+3*x+2) % p) for x in range(p)]
            for y in range(p):
                for h in product(range(1, p), repeat=4):
                    w = [s[(y+sum(h[i] for i in range(4) if mask >> i & 1)) % p] for mask in range(16)]
                    def diff(mask, v):
                        return sum((-1)**(bin(mask^j).count('1'))*v[j] for j in range(16) if j & mask == j)
                    d4 = diff(15, w)
                    sq = diff(15, [v*v for v in w])
                    assert d4 % p == sq % p == 0
                    rhs = (y+sum(h))*d4
                    for i in range(4):
                        d3 = diff(15 ^ (1 << i), w)
                        assert d3 % p == 0
                        rhs += h[i]*d3
                    assert (sq-2*rhs) % R == 0
                    count += 1
            for z, a in product(range(p), repeat=2):
                r, t = s[(z+a) % p], s[(z-a) % p]
                u = (r-t)*half % R
                assert u % p == a
                assert (u*u - (r*r+t*t)*half + z*(r+t)-z*z) % R == 0
            for y, h1, h2, h3 in product(range(p), repeat=4):
                z = (y+(h1+h2+h3)*half) % p
                odd = [y+h1, y+h2, y+h3, y+h1+h2+h3]
                a = [(v-z) % p for v in odd]
                assert (z-a[3]) % p == y
                assert [(x+a[3]) % p for x in a[:3]] == [h1, h2, h3]
                d = sum(s[v % p] for v in odd)-sum(s[v % p] for v in (y,y+h1+h2,y+h1+h3,y+h2+h3))
                assert d == sum(s[(z+x) % p]-s[(z-x) % p] for x in a)
            for k in range(1, p):
                assert len({(a-p*k*b) % R for a,b in product(s, repeat=2)}) == p*p
            def plus(a, b):
                return ((a[0]+b[0]) % R, (a[1]+b[1]) % R, (a[2]+b[2]) % p)
            def red(a):
                return tuple(x % p for x in a)
            points = [(t,t*t % R,t**3 % p) for t in s]
            tri = Counter(plus(plus(a,b),c) for a,b,c in product(points, repeat=3))
            assert len(set(map(red, tri))) == len(tri) == comb(p+2,3) and max(tri.values()) <= 6
            full, proj = Counter(), Counter()
            for a, na in tri.items():
                for b, nb in tri.items():
                    v = plus(a,b)
                    full[v] += na*nb
                    proj[red(v)] += na*nb
            assert sum(full.values()) == p**6
            assert sum(x*x for x in full.values()) < sum(x*x for x in proj.values())
    assert count == 240_704
    print('Lifted cubic energy, ring, center and square-difference checks passed:', count, 'four-cubes')


def log_tests():
    cases = 0
    for p,j in [(5,4),(7,4),(101,5),(103,8),(101,9),(107,16),(2,100),(3,101),(5,105),(7,110),(2,137)]:
        r = (j+7)//8 if j < 100 else 2*j//11
        d = (j-1)//r if j < 100 else 5
        R, q = p**r, p**j
        assert all(k*r-valuation(k, p) >= j for k in range(d+1, j+20))
        coeff = []
        for k in range(1, d+1):
            pp = p**valuation(k, p)
            coeff.append((-1)**(k+1)*(R**k//pp)*pow(k//pp,-1,q) % q)
        def lg(x):
            return sum(c*pow(x,k,q) for k,c in enumerate(coeff, 1)) % q
        for a,b in product(range(-4, 9),repeat=2):
            assert (lg(a+b+R*a*b)-lg(a)-lg(b)) % q == 0
            assert lg(a) % (p*R) == R*(a % p)
            cases += 1
        for x in range(1, 18):
            if x % p == 0:
                continue
            inv = pow(x,-1,q)
            for step in (1,2,3,-5,p):
                values = [lg(inv*(13+step*i)) for i in range(d+1)]
                for _ in range(d):
                    values = [(b-a) % q for a,b in zip(values, values[1:])]
                expected = (-1)**(d+1)*factorial(d-1)*R**d*pow(inv*step,d,q)
                assert values == [expected % q]
    assert cases == 1_859
    print('Truncated logarithm and leading difference checks passed:', cases, 'addition tests')


# Higher prime powers, smooth moduli and polynomial phases.
def divisors(n):
    return [i for i in range(1, n + 1) if n % i == 0]


def valuation(n, p):
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


# Integer polynomials in increasing order of degree.
def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a)


def add(a, b, sign=1):
    c = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        c[i] += x
    for i, x in enumerate(b):
        c[i] += sign * x
    return trim(c)


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return trim(c)


def factors(xs):
    d = (1,)
    for x in xs:
        d = mul(d, (x, 1))
    return d


def deriv(a):
    return tuple(i*a[i] for i in range(1, len(a))) or (0,)


def evaluate(a, x):
    v = 0
    for t in reversed(a):
        v = v*x + t
    return v


def translate(a, y, step=1):
    # Coefficients of a(y + step Z), with padding preserved.
    return tuple(step**i * sum(c * comb(j, i) * y**(j-i)
                                 for j, c in enumerate(a) if j >= i)
                 for i in range(len(a)))


def content(a, p):
    return min(valuation(x, p) for x in a if x)


def check_mixed_parameters():
    cases = extended = 0
    for d, eps in product((1, 2, 3, 4, 10, 99, 1000),
                          (F(1, 1000000), F(1, 100), F(1, 50), F(3, 4))):
        e = min(eps, F(1, 100))
        D = d*(d+1)//2
        beta = e/(D+2)
        rho, eta = beta/40, beta/4
        J = ceil(2/rho)
        loss = rho*eta/(2*J)
        assert 0 < 2*eta < beta and eta == 10*rho
        assert 11*rho < 35*rho < beta-4*rho
        assert 1 + 1/(9*rho) <= J
        ah = F(1, 2)+2*e-2*beta
        assert F(1, 2) < ah < 1
        assert ah-F(1, 2)-D*beta-3*eta == e-3*eta > loss > 0
        if J <= 100000:
            c0 = rho / (6 * 2**(J+1) * 2**J)
            k = 10//c0 + 1
            assert k*rho > 5 and k*c0/2 > 5
            assert min(beta/2, loss/(4*k), (e-3*eta)/(4*k)) > 0
            extended += 1
        cases += 1
    weight_tests = 0
    for parts in ((), ((2, 3), (3, 3)), ((2, 5), (3, 4), (5, 5), (7, 3)),
                  ((2, 6), (3, 7), (5, 3), (11, 2))):
        odd = [p for p, a in parts if p != 2 and a % 2]
        for flags in product((0, 1), repeat=len(odd)):
            chosen = {p for p, bit in zip(odd, flags) if bit}
            S = prod(p**(a//2 + (p in chosen)) for p, a in parts)
            inv_w2 = prod(p for p in odd if p not in chosen)
            assert prod(p**a for p, a in parts) <= 2*S*S*inv_w2
            weight_tests += 1
    print("parameter cases", cases, "| large-integer checks", extended,
          "| local weight products", weight_tests)


def fval(xs, x, m):
    return sum(pow(x+t, -1, m) for t in xs) % m


def slope(xs, x, p):
    return -sum(pow(x+t, -2, p) for t in xs) % p


def check_digits():
    # At precision zero the common subtrahend must be the zero function.
    # At x = 0 both functions below are regular. Subtracting 2/Z
    # would introduce a pole in each of them.
    assert fval((1, 1), 0, 7) == fval((2, 3), 0, 7) == 2
    for ts in ((1, 1), (2, 3)):
        den = factors(ts)
        assert den[0] % 7 and deriv(den)[0]*pow(den[0], -1, 7) % 7 == 2
        assert (-2*den[0]) % 7 != 0
    leaves = gains = jumps = 0
    for p, m, B in ((5, 3, 6), (7, 2, 5)):
        tuples = list(combinations_with_replacement(range(1, B+1), 3))
        for a, b in combinations(tuples, 2):
            da, db = factors(a), factors(b)
            num = add(mul(deriv(da), db), mul(deriv(db), da), -1)
            root = content(num, p)
            assert (root > 0) == (sorted(t % p for t in a) == sorted(t % p for t in b))
            nodes = [(0, num, root)]
            for j in range(m):
                children = []
                for x, poly, level in nodes:
                    for y in range(p):
                        z = x + y*p**j
                        if j == 0 and any((z+t) % p == 0 for t in a+b):
                            continue
                        lifted = translate(poly, y, p)
                        new = content(lifted, p)
                        assert new >= level
                        if new > level:
                            h = tuple(c//p**level for c in poly)
                            jet = translate(h, y)
                            assert all(v % p == 0 for v in jet[:new-level])
                            gains += 1
                            jumps += new-level >= 2
                        children.append((z, lifted, new))
                nodes = children
            for x, _, level in nodes:
                df = fval(a, x, p**(m+1)) - fval(b, x, p**(m+1))
                ds = slope(a, x, p)-slope(b, x, p)
                assert (level >= m) == (df % p**m == 0)
                assert (level >= m+1) == (df == 0 and ds == 0)
                leaves += 1
    assert jumps > 0
    print("digit leaves", leaves, "| precision gains", gains, "| multiple gains", jumps)


def check_bins():
    # Unequal preimages in each of several precision classes. We take
    # eta = 1/20 here and compare twentieth powers, without rounding.
    p, L = 5, 3
    w = {(a+5*r, b+5*s, (a*b+2*b+r) % 5 + 5*s): 1+(a+2*b+3*r+s) % 9
         for a, b, r, s in product(range(5), range(5), range(4), range(3))
         if (a+3*b+2*r+s) % 7}
    check_weighted_recursion(w, p, L)
    # Common first digit. At y=0, changing c alone gains two digits
    # after substitution. Two lighter entries also force a deletion.
    shared = {(1+p*a, p*b, p*c): 2+(a+b+c) % 2
              for a, b, c in product(range(p), repeat=3)}
    shared[1, 0, 0] = shared[1, 0, p] = 1
    matches = check_weighted_recursion(shared, p, L)
    assert any(0 < l < t for l, t in matches)
    assert any(0 < l < t-1 for l, t in matches)


def check_weighted_recursion(w, p, L):
    parents = []
    maxmass = []
    bins = {}
    for l in range(L+1):
        groups = defaultdict(list)
        for f in w:
            groups[tuple(x % p**l for x in f)].append(f)
        parents.append(groups)
        maxmass.append(max(sum(w[f] for f in g) for g in groups.values()))
        if l:
            for group in groups.values():
                idx = sum(w[f] for f in group).bit_length()-1
                for f in group:
                    bins[f, l-1] = idx
    lost = kept = pieces = 0
    matches = Counter()
    for y in range(p):
        bad = set()
        for l in range(L):
            for group in parents[l].values():
                buckets = defaultdict(lambda: defaultdict(list))
                for f in group:
                    h = tuple((x//p**l) % p for x in f)
                    buckets[bins[f, l]][h].append(f)
                for reductions in buckets.values():
                    n = len(reductions)
                    for u in range(1, L-l+1):
                        jets = {h: tuple(x % p for x in translate(h, y)[:u])
                                for h in reductions}
                        count = Counter(jets.values())
                        for h, pre in reductions.items():
                            if ((count[jets[h]]-1)*p**u)**20 > n**20*p:
                                bad.update(pre)
        lost += sum(w[f] for f in bad)
        kept += sum(w[f] for f in w if f not in bad)
        for t in range(1, L+1):
            parts = defaultdict(list)
            for f in w:
                if f not in bad:
                    key = tuple(x % p**t for x in translate(f, y, p))
                    parts[key, tuple(bins[f, l] for l in range(t))].append(f)
            for fs in parts.values():
                pieces += 1
                ref = fs[0]
                masses = Counter()
                for f in fs:
                    l = next((i for i in range(t) if any((a-b) % p**(i+1)
                              for a, b in zip(ref, f))), t)
                    masses[l] += w[f]
                assert masses[t] <= maxmass[t]
                for l in range(t):
                    if masses[l] > 0:
                        matches[l, t] += 1
                    assert (masses[l]*p**(t-l))**20 <= p*(2*maxmass[l])**20
    assert min(lost, kept) > 0 and matches
    print("weighted pieces", pieces, "| matches by (ell, t)", dict(matches),
          "| mass removed/kept", lost, kept)
    return matches


# A phase a denotes exp(2 pi i a/r). Dictionaries of counts are
# elements of the integral group ring of Z/r. No floating point is used.
def convolve(a, b, r, sign=1):
    c = Counter()
    for x, n in a.items():
        for y, m in b.items():
            c[(x+sign*y) % r] += n*m
    return c


def check_norm(phases, p, r, expected):
    counts = Counter(phases)
    coeff = convolve(counts, counts, r, -1)
    coeff[0] -= expected
    # Vanishing modulo Phi_r, r a power of p.
    step = r//p
    assert all(coeff[t] == coeff[t % step] for t in range(r))


def check_fibers():
    cases = Counter()
    examples = {}
    for p, a, B in ((2, 2, 6), (2, 3, 6), (2, 5, 6), (2, 6, 6),
                    (3, 3, 6), (3, 4, 5), (3, 5, 5), (5, 3, 5), (7, 3, 6)):
        m, q = a//2, p**a
        base = p**m
        for x in range(base):
            xs = [t for t in range(1, B+1) if (t+x) % p]
            tuples = list(combinations_with_replacement(xs, 3))
            for left, right in combinations(tuples, 2):
                def ratio(z):
                    return prod(z+b for b in left)*pow(prod(z+b for b in right), -1, q) % q

                df = (fval(left, x, p*base)-fval(right, x, p*base)) % (p*base)
                ds = (slope(left, x, p)-slope(right, x, p)) % p
                parity_split = p == 2 and a % 2
                step = base*(2 if parity_split else 1)
                r = q//step
                quadratic = p != 2 and a % 2
                for y in range(x, x+step, base):
                    inv = pow(ratio(y), -1, q)
                    phases = []
                    for t in range(r):
                        value = ratio(y+step*t)*inv % q
                        assert (value-1) % step == 0
                        v = (value-1)//step
                        phase, predicted = v, t*df
                        if quadratic:
                            half = pow(2, -1, r)
                            phase -= base*v*v*half
                            predicted += base*t*t*ds*half
                        assert (phase-predicted) % r == 0
                        phases.append(phase % r)
                    if df % base:
                        kind, norm = "first zero", 0
                    elif quadratic and ds:
                        kind, norm = "Gauss", r*r//p
                    elif quadratic and df:
                        kind, norm = "second zero", 0
                    else:
                        kind, norm = "constant", r*r
                    check_norm(phases, p, r, norm)
                    cases[kind] += 1
                    if p == 7 and x == 0:
                        examples[left, right] = norm
    # Check every printed column of the example at p = 7 and x = 0.
    for a, b, values, slopes, norm in (
        ((1, 1, 1), (1, 1, 2), (3, 27), (4, 3), 0),
        ((1, 1, 1), (1, 2, 3), (3, 10), (4, 0), 7**3),
        ((1, 1, 1), (3, 4, 5), (3, 31), (4, 4), 0),
        ((1, 3, 6), (2, 2, 2), (26, 26), (1, 1), 7**4),
    ):
        assert (fval(a, 0, 49), fval(b, 0, 49)) == values
        assert (slope(a, 0, 7), slope(b, 0, 7)) == slopes
        assert examples[a, b] == norm
    print("lift norms", sum(cases.values()), dict(cases))


def rational(blocks, hs):
    # Direct subset expansion of G_l. Keep coincident factors.
    signs = []
    shifts = []
    for bits in product((0, 1), repeat=len(hs)):
        signs.append((-1)**sum(bits))
        shifts.append(sum(i*b*h for i, b, h in zip(bits, blocks, hs)))
    a = (0,)
    for i, sign in enumerate(signs):
        a = add(a, factors(shifts[:i]+shifts[i+1:]), sign)
    assert all(c % prod(blocks) == 0 for c in a)
    return tuple(c//prod(blocks) for c in a), factors(shifts)


def phase(a, b, n, m, c=1):
    denominator = evaluate(b, n)
    if gcd(denominator, m) != 1:
        return None
    return c*evaluate(a, n)*pow(denominator, -1, m) % m


def prime_powers(n):
    for p in range(2, n+1):
        if n % p == 0:
            g = valuation(n, p)
            yield p, g
            n //= p**g
        if n == 1:
            break


def root_classes(pol, p, u, w):
    degree = max(1, len(pol)-1)
    precision = (u-w+degree-1)//degree
    roots = {x % p**precision for x in range(p**u)
             if evaluate(pol, x) % p**u == 0}
    assert len(roots) <= degree
    return precision, roots


def check_smooth():
    transitions = mixed = taylor = clusters = 0
    for blocks, R in (((6, 2), 45), ((6, 5), 63), ((4, 2, 3), 16),
                      ((5, 5), 25), ((2, 3, 2), 9), ((3, 3, 3), 7),
                      ((2,), 3**6), ((7,), 5**4)):
        s = R*prod(blocks)
        for i, b in enumerate(blocks):
            old = s//prod(blocks[:i])
            new = old//b
            W = prod(p**g for p, g in prime_powers(old) if new % p)
            V = old//W
            assert b % W == 0 and gcd(W, V) == 1 and V == (b//W)*new
            for hs in product(range(1, 4), repeat=i+1):
                a, f = rational(blocks[:i], hs[:-1])
                u, v = rational(blocks[:i+1], hs)
                r = b*hs[-1]
                assert v == mul(f, translate(f, r))
                assert tuple(b*t for t in u) == add(mul(a, translate(f, r)),
                                                    mul(translate(a, r), f), -1)
                c = (s-1)*pow(W, -1, V)
                for n in range(V):
                    left = phase(a, f, n, V, c)
                    right = phase(a, f, n+r, V, c)
                    target = phase(u, v, n, new, s-1)
                    assert (target is None) == (left is None or right is None)
                    if target is not None:
                        assert (left-right) % V == target*(V//new)
                        mixed += 1 < W < b
                    transitions += 1
        sum_gcd = 0
        for hs in product(range(1, 4), repeat=len(blocks)):
            a, f = rational(blocks, hs)
            pol = add(mul(deriv(a), f), mul(deriv(f), a), -1)
            lead = factorial(len(blocks)+1)*prod(hs)
            assert pol[-1] == -lead and len(pol)-1 <= 2**(len(hs)+1)
            sum_gcd += gcd(R, lead)
            for p, g in prime_powers(R):
                m, u = p**g, g//2
                w = content(pol, p)
                assert w <= valuation(lead, p)
                if w < u:
                    root_classes(pol, p, u, w)
                    clusters += 1
                if u == 0:
                    continue
                step = p**(g-u)
                for n in range(step):
                    val = phase(a, f, n, m)
                    if val is None:
                        continue
                    slope_mod = evaluate(pol, n)*pow(evaluate(f, n), -2, m) % m
                    vals = [phase(a, f, n+step*i, m) for i in range(p**u)]
                    assert vals == [(val+i*step*slope_mod) % m for i in range(p**u)]
                    if evaluate(pol, n) % p**u:
                        check_norm(vals, p, m, 0)
                    taylor += 1
        assert sum_gcd <= 3**len(blocks)*factorial(len(blocks)+1)*len(divisors(R))**len(blocks)
    # The cleared derivative for shifts 7 and 1 attains the quartic bound.
    a, f = rational((7, 1), (1, 1))
    assert a == (8, 2) and f == factors((0, 7, 1, 8))
    pol = add(mul(deriv(a), f), mul(deriv(f), a), -1)
    assert len(pol) == 5 and content(pol, 7) == 0
    precision, roots = root_classes(pol, 7, 6, 0)
    assert precision == 2 and len(roots) == 4
    assert sum(evaluate(f, x) % 7 != 0 for x in roots) == 2
    clusters += 1
    assert min(mixed, transitions, taylor, clusters) > 0
    print("period transitions", transitions, "| simultaneous full/partial consumption",
          mixed, "| Taylor fibers", taylor, "| root tests", clusters)


def divide_monic(coeffs, divisor):
    assert divisor[-1] == 1 and len(divisor) > 1
    a = list(coeffs)
    quotient = [0] * max(1, len(a)-len(divisor)+1)
    while len(a) >= len(divisor):
        i = len(a)-len(divisor)
        v = quotient[i] = a[-1]
        for j, c in enumerate(divisor):
            a[i+j] -= v*c
        top = a.pop()
        assert top == 0
    return trim(quotient), trim(a or [0])


def cyclotomic(m):
    polys = {}
    for d in divisors(m):
        f = (-1,) + (0,)*(d-1) + (1,)
        for e, poly in polys.items():
            if d % e == 0:
                f, rem = divide_monic(f, poly)
                assert rem == (0,)
        polys[d] = f
    return polys[m]


def check_fourier():
    frequencies = 0
    for S, x, B in ((12, -4, 9), (45, 6, 13), (60, 31, 17), (72, -39, 19)):
        args = list(range(x+1, x+B+1))
        by_tuple = Counter(sum(pow(t, -1, S) for t in ts) % S
                           for ts in product(args, repeat=3) if gcd(prod(ts), S) == 1)
        # Explicit orthogonality at every target using a finite group ring.
        hist = Counter(pow(t, -1, S) for t in args if gcd(t, S) == 1)
        conv = convolve(convolve(hist, hist, S), hist, S)
        assert conv == by_tuple
        phi = cyclotomic(S)
        assert len(phi)-1 == sum(gcd(t, S) == 1 for t in range(S))
        for target in range(S):
            sums = Counter()
            for v, n in conv.items():
                for a in range(S):
                    sums[a*(v-target) % S] += n
            sums[0] -= S*by_tuple[target]
            # For composite S, proper subgroups can also sum to zero.
            _, rem = divide_monic([sums[j] for j in range(S)], phi)
            assert rem == (0,)
        for a in range(1, S):
            s, c = S//gcd(a, S), a//gcd(a, S)
            extra = [p for p, g in prime_powers(S) if s % p]
            direct = Counter(a*pow(t, -1, S) % S for t in args if gcd(t, S) == 1)
            inclusion = Counter()
            for r in range(len(extra)+1):
                for sub in combinations(extra, r):
                    e = prod(sub)
                    for t in args:
                        if t % e == 0 and gcd(t//e, s) == 1:
                            v = c*pow(e, -1, s)*pow(t//e, -1, s) % s
                            inclusion[v*(S//s)] += (-1)**r
            assert all(direct[j] == inclusion[j] for j in range(S))
            frequencies += 1
    print("reduced Fourier frequencies", frequencies)


def local(m, order):
    # Explicit small primitive characters. Map nonunits to None.
    def value(n):
        if gcd(n, m) != 1:
            return None
        if m in (3, 5):
            return 0 if pow(n, (m-1)//2, m) == 1 else order//2
        if m in (8, 16):
            t = (n if n % 4 == 1 else -n) % m
            return ((t-1)//4)*(order//(m//4))
        assert m == 27
        v = (n*n-1)//3
        return ((v-3*v*v*pow(2, -1, 9)) % 9)*(order//9)

    tab = [value(n) for n in range(m)]
    for x, y in product(range(m), repeat=2):
        if tab[x] is not None and tab[y] is not None:
            assert tab[x*y % m] == (tab[x]+tab[y]) % order
    p, _ = next(prime_powers(m))
    assert any(tab[x] not in (0, None) and (x-1) % (m//p) == 0 for x in range(m))
    return tab


def tuple_phase(tab, z, ts, order):
    phases = [tab[(z+t) % len(tab)] for t in ts]
    return None if None in phases else sum(phases) % order


def check_mixed():
    translations = fibers = collisions = deleted = 0
    B, k = 5, 3
    tuples = list(product(range(1, B+1), repeat=k))
    for mods in ((5,), (27, 5), (16, 3), (16, 27), (8, 27, 5)):
        q = prod(mods)
        order = 4 * 9 // gcd(4, 9)
        tabs = [local(m, order) for m in mods]
        bases = [p**(g//2) for m in mods for p, g in prime_powers(m)]
        U = prod(bases)
        tab = []
        for z in range(q):
            vals = [t[z % len(t)] for t in tabs]
            tab.append(None if None in vals else sum(vals) % order)
        for d in (1, 2, 3):
            coeff = (7, 5, 4, 1)[:d+1]
            vectors = {ts: tuple(sum(x**j for x in ts) for j in range(1, d+1))
                       for ts in tuples}
            assert len(set(vectors.values())) <= k**d*B**(d*(d+1)//2)
            for x in range(U):
                admissible = [ts for ts in tuples if gcd(prod(x+t for t in ts), U) == 1]
                # An arbitrary nonconstant deletion rule on the base only.
                dropped = {ts for ts in admissible if (sum(ts)+2*x) % 7 == 1}
                good = [ts for ts in admissible if ts not in dropped]
                grouped = defaultdict(list)
                for ts in good:
                    grouped[vectors[ts]].append(ts)
                # Sum of the squared moduli for the integer power sums, with the common denominators removed.
                lhs = Counter()
                for z in range(x, q, U):
                    for group in grouped.values():
                        terms = Counter(tuple_phase(tab, z, ts, order) for ts in group)
                        terms.pop(None, None)
                        lhs.update(convolve(terms, terms, order, -1))
                # Independently form each pair correlation as a product of local sums.
                rhs = Counter()
                for group in grouped.values():
                    for ts, us in product(group, repeat=2):
                        term = Counter({0: 1})
                        for loc, u in zip(tabs, bases):
                            part = Counter()
                            for z in range(x % u, len(loc), u):
                                a = tuple_phase(loc, z, ts, order)
                                b = tuple_phase(loc, z, us, order)
                                if None not in (a, b):
                                    part[(a-b) % order] += 1
                            term = convolve(term, part, order)
                        if d == 2 and term and sorted(ts) != sorted(us):
                            collisions += 1
                        rhs.update(term)
                assert lhs == rhs
                fibers += 1
                # Compare the k-fold product before grouping with the expansion
                # after grouping, for several representations of the same z.
                for z in (x, x+U, x+2*U):
                    for a in (1, 7, 11):
                        n = a*z - (1+a % 3)*q
                        assert n*pow(a, -1, q) % q == z % q
                        shift_poly = translate(coeff, n, a)[1:]
                        single = Counter()
                        for t in range(1, B+1):
                            v = tab[(n+a*t) % q]
                            if v is not None:
                                offset = evaluate(coeff, n+a*t)-evaluate(coeff, n)
                                single[(v-tab[a % q]+offset) % order] += 1
                        direct = Counter({0: 1})
                        for _ in range(k):
                            direct = convolve(direct, single, order)
                        expansion, error = Counter(), Counter()
                        for ts in admissible:
                            char = tuple_phase(tab, z, ts, order)
                            if char is not None:
                                offset = sum(b*v for b, v in zip(shift_poly, vectors[ts]))
                                dest = error if ts in dropped else expansion
                                dest[(char+offset) % order] += 1
                        assert direct == expansion + error
                        assert sum(error.values()) <= len(dropped)
                        deleted += sum(error.values())
                        translations += 1
    assert collisions and deleted
    print("mixed expansions", translations, "| grouped CRT fibers", fibers,
          "| quadratic matching pairs with distinct multisets", collisions)


def check_mixed_intervals():
    cases = 0
    for q, H, A in ((125, 21, 8), (135, 19, 8), (432, 23, 15),
                    (1080, 30, 12), (1575, 51, 17)):
        units = [a for a in range(1, A+1) if gcd(a, q) == 1]
        spacings = sum(1+H*gcd(a, b)//max(a, b) for a, b in product(units, repeat=2))
        assert spacings <= A*A + 2*H*sum(len(divisors(j)) for j in range(1, A+1))
        for M in (-10**12-1, -4, 0, 10**16+5):
            counts = Counter(n*pow(a, -1, q) % q for a in units
                             for n in range(M+1, M+H+1))
            for V in divisors(q):
                projection = Counter()
                for z, w in counts.items():
                    projection[z % V] += w
                pairs = sum(w*w for w in projection.values())
                assert pairs <= (1+2*A*H//V)*spacings
                assert sum(projection.values()) == H*len(units)
                cases += 1
    print("interval projections", cases)


def check_complete_sums():
    """Check the first two coefficients of the finite-field L-polynomial.

    Use x(x-1)/(x-2) and 1/x^2 + 1/x. For each, the modulus of the
    polynomial character has degree three. Compute trace and norm in
    the quadratic extension independently of the monic-polynomial sums.
    """
    tests = 0
    for p in (5, 7, 11, 13):
        nonsquare = next(x for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)
        gen = next(g for g in range(2, p) if len({pow(g, i, p) for i in range(p-1)}) == p-1)
        indices = {pow(gen, i, p): i for i in range(p-1)}
        for additive in (False, True):
            order = p if additive else p-1
            phi = cyclotomic(order)

            def zero(hist):
                return divide_monic([hist[i] for i in range(order)], phi)[1] == (0,)

            def monic_phase(poly):
                if additive:
                    a, b, c = (poly + (0,))[:3]
                    if a == 0:
                        return None
                    inv = pow(a, -1, p)
                    return ((b*inv)**2 - (2*c+b)*inv) % p
                a, b, c = (evaluate(poly, i) % p for i in range(3))
                if not a*b*c:
                    return None
                return indices[(-1)**(len(poly)-1)*a*b*pow(c, -1, p) % p]

            coeff = [Counter({0: 1})]
            for n in range(1, 5):
                phases = Counter(monic_phase(t+(1,)) for t in product(range(p), repeat=n))
                phases.pop(None, None)
                coeff.append(phases)
                if n >= 3:
                    assert zero(phases)

            # For z = a + b sqrt(d), N(z) = a^2 - d b^2.
            first, second = Counter(), Counter()
            for a, b in product(range(p), repeat=2):
                def norm(t):
                    return ((a-t)**2 - nonsquare*b*b) % p
                if additive:
                    if not norm(0):
                        continue
                    t = pow(norm(0), -1, p)
                    e = 2*(a*t + (a*a+nonsquare*b*b)*t*t) % p
                    if not b:
                        first[(pow(a, -1, p)+pow(a, -2, p)) % p] += 1
                else:
                    if not norm(0)*norm(1)*norm(2):
                        continue
                    e = indices[norm(0)*norm(1)*pow(norm(2), -1, p) % p]
                    if not b:
                        first[indices[a*(a-1)*pow(a-2, -1, p) % p]] += 1
                second[e] += 1
            assert first == coeff[1]
            # T L'(T) / L(T) has coefficients S_1, S_2, ...
            second.update(convolve(first, first, order))
            second.subtract({e: 2*m for e, m in coeff[2].items()})
            assert zero(second)
            tests += 1
    print("Finite-field coefficient and quadratic extension identities", tests)


def main():
    if not __debug__:
        raise RuntimeError("Run without optimization to enable all assertions")
    check_prime_power_exponents()
    log_tests()
    matrix_test()
    check_fourth_power_phases()
    cube_lift_tests()
    check_sampling()
    check_cube_exponents()
    lift_tests()
    gauss_tests()
    frequency_tests()
    parabola_tests()
    projective_tests()
    dilation_tests()
    check_cube_intervals()
    check_nonresidue()
    check_mixed_parameters()
    check_digits()
    check_bins()
    check_fibers()
    check_smooth()
    check_fourier()
    check_mixed()
    check_mixed_intervals()
    check_complete_sums()
    check_v110_parameters()
    print("PASS (finite exact checks only)")



def check_v110_parameters():
    """Checks for the v1.1.0 tightened rational constants and conductor-saving margins."""
    # Improved numerator 3205 vs 6500 threshold (< 1/2)
    assert F(3205, 6500) < F(1, 2)
    assert F(3, 10**6) > 0 and F(1, 4) - F(3, 10**6) < F(1, 4)
    assert F(2, 10**15) > 0
    assert F(14, 57) < F(1, 4) - F(3, 10**6)
    # Mixed-moduli v1.1.0 relation eta = 2*rho
    checked = 0
    for d, eps in product((1, 2, 3, 4, 10, 99, 1000),
                          (F(1, 1000000), F(1, 100), F(1, 50), F(3, 4))):
        e = min(eps, F(1, 100))
        D = d * (d + 1) // 2
        beta = e / (D + 2)
        rho = beta / 40
        eta = 2 * rho
        J = ceil(2 / rho)
        loss = rho * eta / (2 * J)
        assert 0 < 2 * eta < beta and eta == 2 * rho
        ah = F(1, 2) + 2 * e - 2 * beta
        assert ah - F(1, 2) - D * beta - 3 * eta == e - 3 * eta > loss > 0
        checked += 1
    print("v1.1.0 tightened parameter margins", checked)


if __name__ == "__main__":
    main()
