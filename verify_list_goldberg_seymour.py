"""Exact finite checks for the two list-colouring arguments. Python 3.9+."""
from fractions import Fraction as F
from itertools import combinations, product, permutations


class Rejected(Exception):
    pass


def check(value, reason):
    if not value:
        raise Rejected(reason)


negatives = []


def reject(reason, test, *args):
    try:
        test(*args)
    except Rejected as error:
        if error.args != (reason,) or reason in negatives:
            raise RuntimeError(("misdirected rejection", reason, error.args))
        negatives.append(reason)
        return
    raise RuntimeError(("negative control survived", reason))


def inv(q):
    return F(1, q)


def add(*pairs):
    return tuple(sum(row) for row in zip(*pairs))


def scale(v, a):
    return tuple(x*a for x in v)


def goes_to_zero(v, label):
    check(v < (0, 0), label)


def test_orders(d, a, b):
    # Lexicographically ordered powers of D and log D in §§D-G.
    h, t, D, X = (-d, b), (-a, 0), (1, 0), (0, 1)
    tau = add(t, scale(h, -2))
    cap = add(scale(D, -1), scale(h, -3))
    goes_to_zero(h, "slack vanishes")
    goes_to_zero(add(scale(D, -1), scale(t, -1), scale(h, -2), scale(X, 6)),
                 "heavy lower tail")
    goes_to_zero(add(t, scale(h, -3), scale(X, 102)), "flag loss budget")
    goes_to_zero(add(scale(D, -1), scale(h, -2), scale(X, 3)), "initial reserve")
    goes_to_zero(add(cap, scale(h, -2), scale(X, 3)), "light load")
    goes_to_zero(add(scale(D, -1), scale(t, -1), scale(h, -1), scale(X, 3)),
                 "pair load")
    goes_to_zero(add(tau, scale(h, -1), scale(X, 3)), "partner tail")
    check(add(D, t, scale(h, 2)) == (0, 200), "heavy log power")
    check(add(t, scale(h, -3)) == (0, -300), "flag log power")
    check(add(cap, scale(h, -2)) == (0, -500), "atom log power")
    goes_to_zero(add(tau, scale(h, -1), scale(X, 200)), "uniform G6")
    goes_to_zero(add(cap, scale(h, -2), scale(X, 18+290)), "scaled G8 atom")
    goes_to_zero(add(t, scale(h, -3), scale(X, 290)), "scaled G8 main")
    goes_to_zero(add(scale(cap, F(1, 2)), scale(h, -1), scale(X, 41)),
                 "job error")
    goes_to_zero(add(scale(X, 2-40)), "singleton sum")
    check(F(19, 100) < d and a == 3*d and a+2*d == 1, "power budget")


def normalized_load(threshold):
    check(threshold*F(4, 3) <= 2, "slot normalization")


def trajectory(omit_buffer=False, wrong_multiplier=False, omit_jobs=False):
    # Run rational buffer, telescoping and scaled variance checks across
    # unequal slot survival curves, down to a small terminal density.
    h, X, theta = F(1, 2**12), 4, F(1, 32)
    u = 1-theta
    eps = h*F(1, X**40)
    t, cap = h**3*F(1, X**300), h**2*F(1, X**500)
    D = X**500*h**(-5)
    check(D*t*h*h == X**200 and cap*D*h**3 == 1, "exact order substitution")
    count = 0
    for rx, ry in product([20*h, 70*h, F(1, 4), F(1)], repeat=2):
        check((1-10*h*inv(rx))*inv(1-4*h) <= 1-6*h*inv(rx), "slot slack")
        bx = 1 if omit_buffer else 1-2*h*inv(rx)
        by = 1-2*h*inv(ry)
        p, ax, ay, prod = F(1), F(1), F(1), F(1)
        index = 0
        while p > h*F(1, X**10):
            check(ax*rx >= 2*h and ay*ry >= 2*h, "slot buffer")
            cx, cy = bx*p*inv(ax), by*p*inv(ay)
            qx, qy = 1-theta*cx, 1-theta*cy
            nx, ny = 1-bx+bx*p*u, 1-by+by*p*u
            check(u <= qx <= 1 and qx*ax == nx and qy*ay == ny, "survival curve")
            check(ax*inv(p) <= 4*X**10*inv(rx), "trajectory ratio")
            raw = 8*(1 if omit_jobs else p)*t+4*X**8*inv(D*h)
            pair_load = raw*inv(rx*ry*ax*ay)
            atom = 4*inv(D*h*rx*ry*ax*ay)
            check(atom <= cap, "job-slot atom")
            lam = max(atom, pair_load)
            check(lam <= h*F(1, X**200), "pair envelope")
            check(lam*ax*inv(p) <= 4*t*inv(h*rx)+4*X**18*cap*inv(rx),
                  "surviving jobs factor")
            check(lam*ax*inv(p) <= h*h*inv(X**290*rx), "variance envelope")
            check(index*eps < 4*h, "accumulated slot error")
            prod *= (u if wrong_multiplier else 1)*inv(qx*qy)
            check(prod*nx*ny == 1, "unequal telescoping")
            ax, ay, p = nx, ny, p*u
            index += 1
            count += 1
    return count


def polynomial(gamma, rlog):
    alpha = F(1, 3) + F(2, 3)*gamma
    m = F(1, 3)*(1-gamma)
    check(1-alpha == 2*m == (1-gamma-m), "effective power")
    check(alpha < F(1, 2), "strict square-root improvement")
    check(4*alpha-1 >= m and alpha-gamma == m, "switch supply")
    check(2*alpha-gamma > m and 3*alpha >= 1, "raw marks")
    check(rlog > 1000000+76, "reserve logs")
    check(1-gamma >= F(1, 100), "uniform local scale")


def exponents():
    test_orders(F(1, 5), F(3, 5), 100)
    reject("heavy lower tail", test_orders, F(1, 5), F(7, 11), 100)
    reject("flag loss budget", test_orders, F(1, 5), F(1, 2), 100)
    reject("heavy log power", test_orders, F(1, 5), F(3, 5), 80)
    normalized_load(F(3, 2))
    reject("slot normalization", normalized_load, F(2))
    reject("slot buffer", trajectory, True)
    reject("unequal telescoping", trajectory, False, True)
    reject("surviving jobs factor", trajectory, False, False, True)
    reject("strict square-root improvement", polynomial, F(1, 4), 2000000)
    reject("reserve logs", polynomial, F(1, 8), 900000)
    check(40*F(1, 8) > 3 and 40*F(3, 4) - 1 > 0, "array reduction")
    check(42+4+4 < 60 and 2*6 < 60, "support counts")
    check(4000000-F(4, 3)*4000000 == -F(4000000, 3), "reserve boundary")
    check(1000000+11-2000000 < 0 and 76-2000000 < 0, "option loads")
    check(F(4, 5)-F(1, 3) > F(2, 5) > F(1, 3), "bad count norm")
    check(1006-300000 < -50000 and 60000+11000+30 < 1000000,
          "early log margins")
    check(3000-20000 < -100 and 10000-20000 < -9000, "iteration log margins")
    check(11000 + 20 - 250000 < -30 and 20 - 500000 < -100,
          "late log margins")
    for j in range(500):
        polynomial(F(j, 2000), 2000000)
    levels = 0
    for t in list(range(1, 81))+[200, 1667]:
        s = 2*t+1
        ell = 3*t+3
        beta = F(s, ell-1)
        check(F(2, 3)-beta == F(1, 9*t+6), "path ratio")
        last = 0
        for h in range(1, s+1):
            f = 3*h//2 if h < s else ell-1
            check(f > last and h >= f*beta, "pin terminal power")
            if h > 1:
                check(h-1-F(f-1, 3) >= F(h-1, 4), "early pin saving")
                check(200*(h+1)-1000000*f < -500000, "late pin logs")
            for p in [0, F(1, 3)]:
                exponent = -h+p*f+(h-1)*(F(1, 3)-p)
                check(exponent <= -1+p, "stationary envelope")
                r = F(1, 3)-p
                lam = p-1
                check(3*r+lam <= 0 and 2*r+lam < 0, "filter moments")
                check(max(-p+(lam-r)*F(1, 2), -p+r+lam,
                          -p+lam*F(3, 4)) <= -F(2, 3), "degree error")
            for p in [F(1, 3), beta]:
                check(-h+p*(f-2) <= -2*beta, "late envelope")
            levels += 1
            last = f
    return levels


def bits(mask):
    return bin(mask).count("1")


def pair(i, j):
    return (1 << i) | (1 << j)


def inside(w, u):
    return sum((a for e, a in w.items() if e & u == e), F(0))


def incident(w, i):
    return sum((a for e, a in w.items() if e & (1 << i)), F(0))


def slack(w, u):
    return F(bits(u)-1, 2)-inside(w, u)


def feasible(n, w, eta=0):
    check(all(a >= 0 for a in w.values()), "nonnegative")
    for i in range(n):
        check(incident(w, i) <= 1-eta, "star")
    for u in range(1, 1 << n):
        if bits(u) % 2:
            check(slack(w, u) >= eta*F(bits(u)-1, 2), "odd-set")


def uncross(n, w, omit=False):
    whole = (1 << n)-1
    odds = [u for u in range(1, whole+1) if bits(u) % 2]
    s = {u: slack(w, u) for u in odds}
    deficit = [1-incident(w, i) for i in range(n)]
    count = [0, 0]
    for a, b in combinations(odds, 2):
        i = a & b
        c, j = a ^ i, b ^ i
        if not (i and c and j):
            continue
        parity = bits(i) % 2
        if parity:
            lhs = s[a]+s[b]-s[i]-s[a | b]
            rhs = sum(x for e, x in w.items() if e & c and e & j)
        else:
            lhs = s[a]+s[b]-s[c]-s[j]
            rhs = sum(x for e, x in w.items() if e & i and e & (whole ^ (a | b)))
            rhs += sum(deficit[k] for k in range(n) if (1 << k) & i)
        check(lhs == (0 if omit else rhs), "uncross residual")
        count[parity] += 1
    return count


def matchings(edges):
    result = [()]
    for e in edges:
        result += [m+(e,) for m in result if not any(e & f for f in m)]
    return result


def finite_polytope():
    # Enumerate every half-integral vector of degree at most one on five vertices.
    n = 5
    es = [pair(*e) for e in combinations(range(n), 2)]
    mm = matchings(es)
    sums = {tuple((e in a)+(e in b) for e in es) for a in mm for b in mm}
    count = 0
    for v in product(range(3), repeat=len(es)):
        if any(sum(x for e, x in zip(es, v) if e & (1 << i)) > 2 for i in range(n)):
            continue
        w = {e: F(x, 2) for e, x in zip(es, v) if x}
        ok = all(slack(w, u) >= 0 for u in range(1, 32) if bits(u) % 2)
        check(ok == (v in sums), "matching hull")
        count += 1
    tri = {pair(i, j): F(1, 3) for i, j in combinations(range(3), 2)}
    feasible(3, tri)
    reject("odd-set", feasible, 3, {e: F(1, 2) for e in tri})
    reject("star", feasible, 3, {3: F(3, 4), 5: F(1, 2)})
    reject("nonnegative", feasible, 2, {3: -1})
    path = {pair(i, i+1): F(1, 2) for i in range(4)}
    feasible(5, path)
    check(slack(path, 7) == slack(path, 28) == 0, "tight crossing path")
    dense = {e: F(1, 6) for e in es}
    reject("uncross residual", uncross, 5, dense, True)
    tests = sum(uncross(5, path))+sum(uncross(5, dense))
    # Petersen graph and its two five-cycles.
    pet = [pair(i, (i+1) % 5) for i in range(5)]
    pet += [pair(i+5, (i+2) % 5+5) for i in range(5)]
    pet += [pair(i, i+5) for i in range(5)]
    perfect = [m for m in matchings(pet) if len(m) == 5]
    check(len(perfect) == 6 and all(sum(e in m for m in perfect) == 2 for e in pet),
          "Petersen witnesses")
    feasible(10, {e: F(1, 3) for e in pet})
    # Nested tight odd prefixes, plus the double-cover reduction and all odd cuts.
    for n in [5, 7, 9]:
        path = {pair(i, i+1): F(1, 2) for i in range(n-1)}
        check(all(slack(path, (1 << k)-1) == 0 for k in range(3, n+1, 2)),
              "nested tight sets")
        if n <= 7:
            tests += sum(uncross(n, path))
        if n <= 5:
            for w in [path, dense]:
                z = dict(w)
                z.update({e << n: x for e, x in w.items()})
                z.update({pair(i, i+n): 1-incident(w, i) for i in range(n)})
                feasible(2*n, z)
                check(all(incident(z, i) == 1 for i in range(2*n)), "copy deficits")
    for m in [1, 101, 10**9]:
        for k in range(1, 12):
            degree, size = 2*k*m, 2*k+1
            edges = size*k*m
            check(F(2*edges, size-1) == degree+F(degree, 2*k) == degree+m,
                  "odd cutoff")
    return count, len(sums), tests


def partition(n, activities):
    # Coefficients in a common multiplier on all activities, for every deletion.
    table = [(F(1),)]
    for mask in range(1, 1 << n):
        low = mask & -mask
        values = list(table[mask ^ low])+[F(0)]*(bits(mask)//2+1)
        for e, a in activities.items():
            if low & e and e & mask == e:
                for k, x in enumerate(table[mask ^ e]):
                    values[k+1] += a*x
        table.append(tuple(values[:bits(mask)//2+1]))
    return table


def marginals(n, w):
    table = partition(n, w)
    total = (1 << n)-1
    q = inv(sum(table[-1]))
    free = lambda u: q*sum(table[total ^ u])
    x = {e: v*free(e) for e, v in w.items()}
    for i in range(n):
        check(incident(x, i)+free(1 << i) == 1, "monomer recursion")
    brute = [F(0)]*(n//2+1)
    for m in matchings(w):
        p = F(1)
        for e in m:
            p *= w[e]
        brute[len(m)] += p
    check(tuple(brute) == table[-1], "matching polynomial")
    return x, free, table[-1]


def hierarchy(n):
    w = {}
    for i in range(1, n+1):
        b = 100*(2**(n-i))
        w[pair(2*i-1, 2*i)] = b
        for v in (2*i-1, 2*i):
            w[pair(0, v)] = F(b, n)
            for j in range(max(1, i-2), i):
                for u in (2*j-1, 2*j):
                    w[pair(u, v)] = F(b, 1000)
    return w


def correlation_check(value, predicted):
    check(value == predicted, "joint vacancy")


def vacancy_products(n, free):
    p = {q: free(q) for q in range(1, 1 << n) if bits(q) <= 4}
    vertices = [1 << i for i in range(n)]
    count = 0
    for a, b, c in permutations(vertices, 3):
        check(p[a+c]*p[b] <= p[a+b]*p[c]+p[b+c]*p[a]+p[a+b+c],
              "three vacancy switch")
        count += 1
    for a, b, c, d in permutations(vertices, 4):
        check(p[a+b+c+d]*p[a] <= p[a+b]*(p[a+c]+p[a+d]), "four vacancy switch")
        count += 1
    return count


def separation(eta, const):
    g = const*eta**(-5)
    ratio = 2*inv(eta)*inv(g*F(1, 2))
    check(g*F(1, 2) >= 1+inv(eta), "outside distances")
    check((1+inv(eta))*ratio <= 1, "cross ratio")
    check(7*2*inv(eta)*ratio*eta**(-2) < eta, "defect contradiction")


def activities_test():
    counts = 0
    for j in range(2, 40):
        separation(F(1, j), 1000)
    reject("defect contradiction", separation, F(1, 5), 40)
    check(F(2, 100)*F(1000, 992)**2+F(16, 992) < F(1, 20), "path series")
    check(F(1000, 984) < 2 and F(1, 40000000) > F(1, 10**8), "root series")
    for b in [1, 79, 10**12]:
        w = {e: F(b) for e in [3, 5, 6]}
        x, free, z = marginals(3, w)
        check(z == (1, 3*b) and x[3] == F(b, 1+3*b), "triangle law")
        correlation_check(free(3), F(1, 1+3*b))
        if b == 79:
            reject("joint vacancy", correlation_check, free(3), free(1)*free(2))
    labels = [[1, 2, 7], [1, 5], [9, 13, 4], [2, 6, 8, 10]]
    edges = [3, 6, 12, 9]
    w = {e: sum(lst) for e, lst in zip(edges, labels)}
    x, free, z = marginals(4, w)
    expanded = [0, 0, 0]
    for m in matchings(edges):
        for choices in product(*(labels[edges.index(e)] for e in m)):
            p = 1
            for v in choices:
                p *= v
            expanded[len(m)] += p
    check(tuple(expanded) == z, "parallel collapse")
    for e, lst in zip(edges, labels):
        for value in lst:
            check(F(value, sum(lst))*x[e] == value*free(e), "label law")
    for n in range(2, 6):
        w = hierarchy(n)
        x, free, z = marginals(2*n+1, w)
        counts += vacancy_products(2*n+1, free)
        feasible(2*n+1, x, F(1, 10**10*n))
        check(free(1) >= F(1, 5), "root vacancy")
        for i in range(1, 2*n+1):
            check(free(1 << i) >= F(1, 10*n), "layer vacancy")
        check(x[6] == 100*2**(n-1)*free(6), "exponential inversion")
        if n == 3:
            check(min(slack(x, u) for u in range(1, 128)
                      if bits(u) >= 3 and bits(u) % 2) >= F(1, 10**8),
                  "hierarchy slack")
            uncross(7, x)
    return len(z), counts



def good_matching(m):
    union = 0
    for e in m:
        check(e & union == 0, "matching collision")
        union |= e
    return union


def shadow_flags(m, flags):
    check(good_matching(m) & flags == 0, "shadow support")


def bit_bound(groups):
    check(all(len(g) <= 2 for g in groups), "flag sharing")


def components(edges):
    rem = set(edges)
    while rem:
        found = {rem.pop()}
        union = next(iter(found))
        while True:
            ext = {e for e in rem if union & e}
            if not ext:
                break
            for e in ext:
                union |= e
            found.update(ext)
            rem.difference_update(ext)
        yield union, found


def mix_case(n, left, right, fl, fr, blocks):
    shadow_flags(left, fl)
    shadow_flags(right, fr)
    common = left & right
    alt = left ^ right
    full = (1 << n)-1
    probs = {}
    for cuts in product(*blocks):
        den = 1
        for block in blocks:
            den *= len(block)
        segs = list(components(alt-set(cuts)))
        used = fl ^ fr
        groups = []
        for vertices, part in segs:
            ids = [i for i in range(n) if vertices & used & (1 << i)]
            groups.append(ids)
            used &= full ^ vertices
        for i in range(n):
            if used & (1 << i):
                groups.append([i])
        bit_bound(groups)
        for flips in product(range(2), repeat=len(groups)):
            out = set(common)
            flags = fl & fr
            for j, side in enumerate(flips):
                if j < len(segs):
                    out.update(segs[j][1] & (left, right)[side])
                for i in groups[j]:
                    flags |= (fl, fr)[side] & (1 << i)
            shadow_flags(out, flags)
            key = (frozenset(out), flags)
            probs[key] = probs.get(key, 0)+F(1, den*(1 << len(groups)))
    check(sum(probs.values()) == 1, "mix probability")
    for e in left | right:
        expectation = F((e in left)+(e in right), 2)
        for block in blocks:
            if e in block:
                expectation *= 1-inv(len(block))
        check(sum(p for (m, f), p in probs.items() if e in m) == expectation,
              "cut marginal")
    h = [F(((fl >> i) & 1)+((fr >> i) & 1), 2) for i in range(n)]
    moments = []
    for i in range(n):
        ev = sum(p for (_, f), p in probs.items() if f & (1 << i))
        check(ev == h[i], "flag martingale")
        row = []
        for j in range(n):
            both = pair(i, j)
            joint = sum(p for (_, f), p in probs.items() if f & both == both)
            row.append(joint-h[i]*h[j])
        check(sum(abs(x) for j, x in enumerate(row) if i != j)
              <= min(h[i], 1-h[i])*F(1, 2), "D3 row bound")
        moments.append(row)
    return h, moments, len(probs)


def mixing():
    distributions = 0
    for n in range(3, 10):
        edges = [pair(i, i+1) for i in range(n-1)]
        for cycle in [False, True]:
            if cycle and n % 2:
                continue
            path = edges+([pair(0, n-1)] if cycle else [])
            m, q = set(path[::2]), set(path[1::2])
            full = (1 << n)-1
            for size in [2, 3, 20]:
                blocks = [path[i:i+size] for i in range(0, len(path), size)]
                if len(blocks[-1]) < size:
                    last = blocks.pop()
                    if blocks:
                        blocks[-1] += last
                for f in [0, full ^ good_matching(m)]:
                    for g in [0, full ^ good_matching(q)]:
                        _, _, k = mix_case(n, m, q, f, g, blocks)
                        distributions += k
    # Two independent operand pairs, with one common edge, a private bit and a cut.
    a, ca, _ = mix_case(6, {3, 48}, {6, 48}, 12, 9, [])
    b, cb, _ = mix_case(6, {6, 48}, {3}, 1, 60, [[3, 6]])
    for i in range(6):
        freq = (a[i]+b[i])*F(1, 2)
        cost = sum(max(0, -ca[i][j]-cb[i][j])*F(1, 4)
                   for j in range(6) if i != j)
        check(cost <= min(freq, 1-freq)*F(1, 4), "four-input D3")
    check(ca[0][2] == -F(1, 4), "negative endpoint covariance")
    reject("flag sharing", bit_bound, [[0, 1, 2]])
    reject("shadow support", shadow_flags, {3}, 1)
    reject("matching collision", good_matching, [3, 6])
    return distributions


def rounded_laws(rows):
    # Explicit recursive alternating walk on the fractional incidence graph.
    height, width = len(rows), len(rows[0])
    graph = {}
    for i, row in enumerate(rows):
        for j, x in enumerate(row):
            if 0 < x < 1:
                graph.setdefault(i, []).append(j+height)
                graph.setdefault(j+height, []).append(i)
    if not graph:
        return {rows: F(1)}
    start = next((v for v in graph if len(graph[v]) == 1), min(graph))
    path = [start]
    while True:
        more = [v for v in graph[path[-1]] if len(path) == 1 or v != path[-2]]
        if not more:
            break
        y = more[0]
        if y in path:
            path = path[path.index(y):]+[y]
            break
        path.append(y)
    cells = [(min(x, y), max(x, y)-height, (-1)**k)
             for k, (x, y) in enumerate(zip(path, path[1:]))]
    plus = min((1-rows[i][j] if s == 1 else rows[i][j]) for i, j, s in cells)
    minus = min((rows[i][j] if s == 1 else 1-rows[i][j]) for i, j, s in cells)
    laws = {}
    for step, prob in [(plus, minus*inv(plus+minus)), (-minus, plus*inv(plus+minus))]:
        new = [list(row) for row in rows]
        for i, j, s in cells:
            new[i][j] += s*step
        for leaf, weight in rounded_laws(tuple(map(tuple, new))).items():
            laws[leaf] = laws.get(leaf, 0)+prob*weight
    return laws


def check_laws(rows, laws):
    check(sum(laws.values()) == 1, "rounding mass")
    for mat in laws:
        check(all(sum(row) == 1 for row in mat), "row conservation")
        for col, old in zip(zip(*mat), zip(*rows)):
            q = sum(old)
            check(q//1 <= sum(col) <= -((-q)//1), "column rounding")
    for j in range(len(rows[0])):
        for mask in range(1, 1 << len(rows)):
            chosen = [i for i in range(len(rows)) if mask & (1 << i)]
            prob = sum(p for mat, p in laws.items() if all(mat[i][j] for i in chosen))
            target = F(1)
            for i in chosen:
                target *= rows[i][j]
            if len(chosen) == 1:
                check(prob == target, "entry marginals")
            check(prob <= target, "column cylinder")


def rounding():
    total = 0
    for raw in [((1, 1, 2, 2), (2, 0, 1, 3), (2, 1, 2, 1), (0, 2, 3, 1)),
                ((3, 0, 3), (3, 3, 0), (0, 3, 3)),
                ((1, 1, 4), (2, 2, 2), (2, 3, 1))]:
        rows = tuple(tuple(F(v, 6) for v in row) for row in raw)
        laws = rounded_laws(rows)
        check_laws(rows, laws)
        total += len(laws)
    half = F(1, 2)
    a, b = (0, 1), (1, 0)
    both = ((half, half),)*2
    reject("row conservation", check_laws, both, {((1, 1), a): 1})
    reject("column rounding", check_laws, both, {(a, a): half, (b, b): half})
    reject("entry marginals", check_laws, both, {(a, b): 1})
    reject("column cylinder", check_laws, both*2, {(a, a, b, b): half,
                                                  (b, b, a, a): half})
    for q, H in product(range(16), range(16)):
        light, heavy, h = F(q, 10), F(H, 10), F(1, 5)
        loss = max(0, 1+16*h-light-heavy)
        prob = min(light, 1) if light >= h else 0
        check(max(0, 1-prob-heavy) <= loss, "repair domination")
        if prob:
            check(prob >= h and prob*inv(light) <= 1, "light rescaling")
    return total


def folded(t):
    nxt = t
    triples = []
    for j in range(1, t):
        triples.append(pair(j-1, j) | (1 << nxt))
        nxt += 1
    for j in range(t):
        for _ in range(3-(j > 0)-(j+1 < t)):
            triples.append((1 << j) | pair(nxt, nxt+1))
            nxt += 2
    return nxt, triples


def close(q, triples):
    while True:
        old = q
        for e in triples:
            if bits(q & e) == 2:
                q |= e
        if old == q:
            return q


def level(q, triples):
    return bits(q)-1-sum((q & e) == e for e in triples)


def pin_cost(h, a, d, D, mu, branch):
    cost = F(branch, D**a)*F(mu, D)**(d-1)
    check(cost == F(mu, D)**h, "label cancellation")


def pin_tests():
    count = 0
    moves = 0
    for t in range(1, 4):
        n, edges = folded(t)
        s = 2*t+1
        check(n == 2*s+1 and len(edges) == s, "folded size")
        closures = [close(q, edges) for q in range(1 << n)]
        for q in range(1, 1 << n):
            if q != closures[q]:
                continue
            count += 1
            h = level(q, edges)
            a = sum((e & q) == e for e in edges)
            d = bits(q)-2*a
            leaves = bits(q >> t)
            f = (3*h)//2 if h < s else 3*t+2
            check(h == a+d-1 and bits(q) <= 2*h+1 and leaves-1 <= f, "pin bound")
            pin_cost(h, a, d, 500, 39, 39**a)
            for i in range(n):
                if not ((1 << i) & q):
                    child = closures[q | (1 << i)]
                    check(level(child, edges) == h+1, "cascade exponent")
                    moves += 1
        for i, j in combinations(range(n), 2):
            check(level(closures[pair(i, j)], edges) == 1, "initial pin pair")
    reject("label cancellation", pin_cost, 3, 2, 2, 500, 39, 39**3)
    return count, moves


def padding():
    count = 0
    for D in range(2, 14):
        size = 2*D+1
        for b in range(D+1):
            degrees = [0]*(3*size)
            pairs = set()
            for j in range(b):
                for i in range(size):
                    triple = [k*size+((i+k*j) % size) for k in range(3)]
                    for v in triple:
                        degrees[v] += 1
                    for p in combinations(triple, 2):
                        check(p not in pairs, "padding pair")
                        pairs.add(p)
                    count += 1
            check(set(degrees) == {b}, "padding regularity")
    return count



def times(values):
    value = F(1)
    for x in values:
        value *= x
    return value


def layer(coins=True):
    # Disjoint edges, a shared blocker, plus two singletons.
    edges, weights = [7, 56, 73, 2, 16], [F(1, 2), F(1, 2), F(1, 2), F(1, 2), F(1, 2)]
    theta = F(1, 32)
    m = len(edges)
    marks = [2*theta*x for x in weights]
    avoid = [times(1-marks[j] for j in range(m) if i != j and e & edges[j])
             for i, e in enumerate(edges)]
    coin = [inv(2*p) if coins else F(1, 2) for p in avoid]
    law = {}
    for mark in product(range(2), repeat=m):
        p = times(x if b else 1-x for x, b in zip(marks, mark))
        isolated = [i for i in range(m) if mark[i] and not any(
            mark[j] and i != j and edges[i] & edges[j] for j in range(m))]
        for flags in product(range(2), repeat=len(isolated)):
            out = tuple(i for i, b in zip(isolated, flags) if b)
            prob = times(coin[i] if b else 1-coin[i] for i, b in zip(isolated, flags))
            law[out] = law.get(out, 0)+p*prob
    check(sum(law.values()) == 1, "layer mass")
    for out in law:
        good_matching([edges[i] for i in out])
    for i in range(m):
        check(sum(p for out, p in law.items() if i in out) == theta*weights[i],
              "isolation compensation")
    for out in law:
        joint = sum(p for s, p in law.items() if set(out) <= set(s))
        target = times(theta*weights[i] for i in out)
        for j in range(m):
            hits = sum(bool(edges[i] & edges[j]) for i in out)
            if j not in out and hits:
                target *= (1-marks[j])**(1-hits)
        check(joint == target, "blocker ratio")
    return len(law)


def mat(n, f):
    return [tuple(f(i, j) for j in range(n)) for i in range(n)]


def eye(n):
    return mat(n, lambda i, j: F(int(i == j)))


def msum(*args):
    return [add(*rows) for rows in zip(*args)]


def mult(a, c):
    return [scale(row, c) for row in a]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def mv(a, v):
    return tuple(dot(row, v) for row in a)


def mm(a, b):
    return [tuple(dot(row, col) for col in zip(*b)) for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def test_kernel(sign):
    vals = [[(1, 2), (2, -1)], [(0, 1), (1, 1)], [(3, 1), (1, 4)]]
    states = list(product([-1, 1], repeat=2))
    def value(x, mask):
        a, b = x
        return msum(mult(vals[0], a), mult(vals[1], b), mult(vals[2], mask*a*b))
    for k in range(1, 5):
        lhs = rhs = F(0)
        for x in states:
            y, g = value(x, 1), value(x, sign*F(1, 2))
            power = eye(2)
            for _ in range(2*k-1):
                power = mm(power, y)
            lhs += tr(mm(power, y))
            for i in range(2):
                z = list(x)
                z[i] *= -1
                y2, g2 = value(z, 1), value(z, sign*F(1, 2))
                power2 = eye(2)
                for _ in range(2*k-1):
                    power2 = mm(power2, y2)
                rhs += tr(mm(msum(g2, mult(g, -1)),
                             msum(power2, mult(power, -1))))*F(1, 4)
        check(lhs == rhs, "trace kernel")


def filter_mats(p, ell, R, bad=False):
    # Chebyshev recurrence for h(P), and the divided polynomial (I-h(P))/P.
    n = len(p)
    I = eye(n)
    zero = mult(I, 0)
    factor = msum(I, mult(p, -F(2, ell)))
    prev, cur = I, factor
    gprev, gcur = zero, mult(I, F(2, ell))
    h, g = I, zero
    for _ in range(R):
        h = msum(h, mult(cur, 2))
        g = msum(g, mult(gcur, 2))
        prev, cur = cur, msum(mult(mm(factor, cur), 2), mult(prev, -1))
        gprev, gcur = gcur, msum(mult(I, F(4, ell)),
                                 mult(mm(factor, gcur), 2), mult(gprev, -1))
    h = mult(h, F(1, 2*R+1))
    g = mult(g, F(1, 2*R+(0 if bad else 1)))
    A = msum(p, mult(I, -1))
    T = mm(g, A)
    check(msum(mm(p, T), mm(h, A)) == A, "filter polynomial")
    check(mm(p, T) == mm(T, p), "commutation")
    return h, T


def incidence_walk():
    # Distances of leaves in the expanded, pre-folding tree of triples.
    total = 0
    for t in range(1, 8):
        n, es = folded(t)
        graph = {v: [] for v in range(n)}
        for j, edge in enumerate(es):
            graph[n+j] = []
            for v in range(n):
                if (1 << v) & edge:
                    graph[n+j].append(v)
                    graph[v].append(n+j)
        coeff = {}
        for root in range(t, n):
            dist = {root: 0}
            q = [root]
            for v in q:
                for u in graph[v]:
                    if u not in dist:
                        dist[u] = dist[v]+1
                        q.append(u)
            for j in range(t, n):
                if root != j:
                    k = dist[j]-1
                    check(k % 2 == 1, "expanded distance parity")
                    coeff[k] = coeff.get(k, 0)+1
        ell = n-t
        check(coeff[1] == 2*(t+2), "pendant distance")
        check(ell+sum(v*F(-1, 2)**k for k, v in coeff.items()) == 0, "walk root")
        for size in [3, 4, 6]:
            # All triples of a complete system give a normalized two-point walk.
            walk = mat(size, lambda i, j: F(int(i != j), size-1))
            p, cur = eye(size), eye(size)
            for k in range(1, max(coeff)+1):
                cur = mm(cur, walk)
                p = msum(p, mult(cur, F(coeff.get(k, 0), ell)))
            check(all(sum(row) == ell for row in p), "walk row mass")
            for R in [1, 3, 6]:
                filter_mats(p, ell, R)
                total += 1
    return total


def gram(n, edges, weights):
    return mat(n, lambda i, j: sum((w for e, w in zip(edges, weights)
                                    if i in e and j in e), F(0)))


def iteration(bias=0, old_sign=False, skip_center=False):
    # All eight survival outcomes, noncommuting Gram fluctuations, five updates.
    n = 3
    edges = [(0, 1), (1, 2), (0, 2), (0,), (1,), (2,)]
    old = [F(1, 2)]*3+[F(0)]*3
    real = [F(1, 2)-bias]*3+[2*bias]*3
    q = F(3, 4)
    I = eye(n)
    zero = (0,)*n
    one = (1,)*n
    p = gram(n, edges, old)
    A = msum(p, mult(I, -1))
    h, T = filter_mats(p, 2, 4)
    states = list(product(range(2), repeat=n))
    Pr = {s: q**sum(s)*(1-q)**(n-sum(s)) for s in states}
    avail = lambda s, e: all(s[i] for i in e)
    prospective = [q*w*inv(q**len(e)) for e, w in zip(edges, real)]
    weights = {s: [w*avail(s, e) for w, e in zip(prospective, edges)] for s in states}
    M = {s: gram(n, edges, weights[s]) for s in states}
    mean = msum(*(mult(M[s], Pr[s]) for s in states))
    D0 = msum(mean, mult(p, -q))
    check((D0 == mult(I, 0)) == (bias == 0), "Gram bias")
    B, L, r, d = {}, {}, {}, {}
    for s in states:
        B[s] = mat(n, lambda i, j: sum((w for w, e in zip(prospective, edges)
                        if i in e and j in e and all(s[v] for v in e if v != i)), F(0)))
        r[s] = add(tuple(row[i] for i, row in enumerate(B[s])), scale(one, -1))
        L[s] = mat(n, lambda i, j: B[s][i][j] if i != j else 0)
        d[s] = tuple(x*y for x, y in zip(r[s], s))
    Z = {s: zero for s in states}
    Fsum, dsum, hsum = dict(Z), dict(d), dict(Z)
    ksum = (0,)*len(edges)
    for it in range(5):
        z = {s: scale(mv(T, d[s]), inv(q)) for s in states}
        k = tuple(sum(Pr[s]*sum(z[s][j] for j in e) for s in states if avail(s, e))
                  *inv(q**len(e)) for e in edges)
        if skip_center:
            k = (0,)*len(edges)
        ksum = add(ksum, k)
        nxt = {}
        for s in states:
            Z[s] = add(Z[s], scale(z[s], (-1)**it if old_sign else 1))
            hsum[s] = add(hsum[s], mv(mm(h, A), d[s]))
            kstar = tuple(sum(a*w for e, w, a in zip(edges, prospective, k)
                              if j in e and all(s[v] for v in e if v != j))
                          for j in range(n))
            fj = add(mv(msum(B[s], mult(p, -1)), z[s]), scale(kstar, -1))
            Fsum[s] = add(Fsum[s], fj)
            val = mv(msum(M[s], mult(mean, -1)), z[s])
            nxt[s] = add(val, tuple(-s[i]*kstar[i] for i in range(n)))
            pz = mv(p, z[s])
            rhs = add(tuple(s[i]*fj[i]+(s[i]-q)*pz[i] for i in range(n)),
                      scale(mv(D0, z[s]), -1))
            check(rhs == nxt[s], "centered recurrence")
            dsum[s] = add(dsum[s], nxt[s])
            check(add(scale(mv(p, Z[s]), q), scale(mv(A, dsum[s]), -1),
                      mv(A, nxt[s]), hsum[s]) == zero, "positive telescoping")
        check(add(*(scale(nxt[s], Pr[s]) for s in states)) == zero, "mean centering")
        d = nxt
    for s in states:
        # Only rows with nonzero omitted-root degree need the last division.
        v = tuple((r[s][i]+Fsum[s][i])*inv(1+r[s][i]) if 1+r[s][i] else F(0)
                  for i in range(n))
        new = [w*(1+sum(Z[s][i]-v[i] for i in e)-a)
               for w, e, a in zip(weights[s], edges, ksum)]
        result = gram(n, edges, new)
        residual = add(mv(p, Z[s]), scale(mv(L[s], v), -1))
        for i in range(n):
            if s[i] and 1+r[s][i]:
                check(result[i][i]-1 == residual[i], "corrected degree")
    return len(states)*5


def switches():
    # Genuine donors, one padding witness, a continuing assignment and two holes.
    initial = {0: (0, 4), 1: (1, 5), 2: (2, 6), 3: (8, 9)}
    reserve = {0: (10, 11), 1: (12, 13), 2: (14, 15)}
    menus = {4: [(0, 1), (2, 3)], 5: [(2, 3), (0, 1)]}
    owners = {v: job for job, entries in initial.items() for v in entries}
    def apply(first, second, collide):
        chosen = {4: first, 5: second}
        actual = dict(initial)
        consumed = []
        for job, e in chosen.items():
            for v in e:
                if v in owners:
                    owner = owners[v]
                    consumed.append(owner)
                    actual[owner] = reserve[owner]
            actual[job] = e
        check(len(set(consumed)) == len(consumed), "witness reuse")
        if collide:
            actual[1] = (11, 13)
        check(len(set(v for e in actual.values() for v in e)) == 2*len(actual),
              "reserve collision")
    apply(menus[4][0], menus[5][0], False)
    apply(menus[4][1], menus[5][1], False)
    reject("witness reuse", apply, menus[4][0], menus[5][1], False)
    reject("reserve collision", apply, menus[4][0], menus[5][0], True)


def run():
    print("power and log margins, pin levels:", exponents())
    print("unequal survival transitions:", trajectory())
    print("half-grid candidates, hull points, uncrossings:", *finite_polytope())
    print("largest hierarchy coefficients, vacancy tests:", *activities_test())
    print("merge outcomes, integral transport outcomes:", mixing(), rounding())
    print("pin records, pin transitions:", *pin_tests())
    print("padding triples, layer outcomes:", padding(), layer())
    reject("isolation compensation", layer, False)
    test_kernel(1)
    reject("trace kernel", test_kernel, -1)
    reject("filter polynomial", filter_mats, mult(eye(3), F(3, 2)), 3, 4, True)
    print("walk filters, centered state updates:", incidence_walk(),
          iteration()+iteration(F(1, 8)))
    reject("positive telescoping", iteration, F(1, 8), True)
    reject("mean centering", iteration, F(1, 8), False, True)
    switches()
    check(len(negatives) == 30, "negative count")
    print("semantic negatives rejected:", len(negatives))
    print("PASS")


if __name__ == "__main__":
    run()

