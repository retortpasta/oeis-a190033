"""Exact width-by-width transfer certificate for OEIS A190033."""
from itertools import product
from functools import cache

@cache
def commute(block):
    a, b = block[:-1], block[1:]
    return all(sum(a[i][h]*b[h][j] - b[i][h]*a[h][j] for h in range(3)) == 0
               for i in range(3) for j in range(3))


def strips(height, width):
    """Read by columns, each of height 3 or 4."""
    if width == 3:
        for s in product(list(product((0,1), repeat=height)), repeat=3):
            if height == 3 or commute(tuple(zip(*s))):
                yield s
        return
    for left in strips(height, width-1):
        for col in product((0,1), repeat=height):
            end = left[-3:] + (col,)
            if all(commute(tuple(c[i:i+3] for c in end)) for i in range(height-2)):
                if height == 3 or commute(tuple(zip(*end[1:]))):
                    yield left+(col,)


def graph_for(k):
    ix = {s:i for i,s in enumerate(strips(3,k+2))}
    graph = [[] for _ in ix]
    for t in strips(4,k+2):
        u = tuple(c[:-1] for c in t)
        v = tuple(c[1:] for c in t)
        graph[ix[u]].append(ix[v])
    return graph

Q = (1, -2, 1, -1, 2, -1, -1, 1)


def remainder(a, b, p):
    a = [c % p for c in a]
    while a:
        if a[-1] == 0:
            a.pop()
        elif len(a) < len(b):
            break
        else:
            c = a[-1] * pow(b[-1], -1, p)
            h = len(a) - len(b)
            for i, bi in enumerate(b):
                a[i+h] = (a[i+h] - c*bi) % p
    return a


def gcd_degree(a, b, p):
    while b:
        a, b = b, remainder(a, b, p)
    return len(a)-1


def check(k, size, edges, last, discrepancy):
    g = graph_for(k)
    assert (len(g), sum(map(len, g))) == (size, edges)
    v = [1]*size
    a = [0]
    nonempty = [(i, row) for i, row in enumerate(g) if row]
    for n in range(1, last+size+1):
        a.append(sum(v))
        w = [0]*size
        for i, row in nonempty:
            w[i] = sum(v[j] for j in row)
        v = w
    residuals = [sum(c*a[i-j] for j, c in enumerate(Q) if j <= i)
                 for i in range(len(a))]
    assert residuals[last] == discrepancy
    assert residuals[last+1:] == [0]*size
    assert gcd_degree(residuals[:last+1], Q, 101) == 0
    print(f'A190033 OK k={k}, states={size}, edges={edges}, numerator={residuals[1:last+1]}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run without -O')
    table = [(512, 112, 11, 19), (112, 45, 10, 25), (228, 79, 11, 25),
             (415, 155, 12, 81), (616, 235, 13, 169), (880, 295, 14, 225),
             (1205, 355, 15, 289), (1508, 423, 16, 361)]
    for k, args in enumerate(table, 1):
        check(k, *args)


# Independent all-width certificate, using diagonals instead of horizontal strips.
from collections import Counter, defaultdict

def legal_blocks():
    good = set()
    for block in strips(4, 4):
        a = tuple(zip(*block))
        assert a[1][1] == a[2][2]
        good.add(a)
    assert len(good) == 45
    for shift in range(-3, 4):
        assert tuple(tuple(int(i-j == shift) for j in range(4)) for i in range(4)) in good
    return good


def pattern(a, sides):
    values = {}
    for i in range(4):
        for j in range(4):
            if ('T' in sides and i == 0) or ('L' in sides and j == 0):
                letter = 'F'
            elif 'R' in sides and j == 3:
                letter = 'B'
            else:
                letter = 'C'
            key = (letter, i-j)
            if key in values and values[key] != a[i][j]:
                return None
            values[key] = a[i][j]
    return values


def state(x, c, f, b):
    # -1 marks the nonexistent interior of the second diagonal.
    return (tuple(x.get(('C', j), -1) for j in range(c, c+6))
            + tuple(x['F', j] for j in range(f, f+3))
            + tuple(x['B', j] for j in range(b, b+3)))


def transfer(good, signature):
    parts = [[p for a in good if (p := pattern(a, side)) is not None]
             for side in signature.split()]
    mat = defaultdict(list)
    for choices in product(*parts):
        x = {k: v for p in choices for k, v in p.items()}
        if any(x[k] != v for p in choices for k, v in p.items()):
            continue
        before = None if signature == 'TR' else state(x, -3, 0 if signature == 'L I R' else -3, -3)
        after = state(x, -2, 1 if 'L' in signature else -2, -2)
        mat[before].append(after)  # retain distinct assignments with identical end states
    return dict(mat)


def advance(u, mat):
    out = Counter()
    for i, x in u.items():
        for j in mat.get(i, ()):
            out[j] += x
    return out


def pair(u, v):
    return sum(x*v.get(s[5::-1] + s[11:5:-1], 0) for s, x in u.items())


def residual(values, t, coeffs=Q):
    return sum(c*values[t-j] for j,c in enumerate(coeffs))


def parity(u):
    return {i for i,x in u.items() if x % 2}


def diagonal_check():
    good = legal_blocks()
    A,B,C,E,M = [transfer(good, typ) for typ in ('TR','T R','T I R','TL I R','L I R')]
    assert [sum(map(len,z.values())) for z in (A,B,C,E,M)] == [37,93,174,298,122]
    vertices = set(M).union(*(set(row) for row in M.values()))
    assert len(vertices) == 86
    u = [advance(advance({None: 1}, A), B)]
    for _ in range(8):
        u.append(advance(u[-1], C))
    for s in set().union(*u):
        assert sum(c*w[s] for c,w in zip((0,1,-1,-1,2,-1,1,-2,1),u)) == 0
    assert parity(u[1]) == parity(u[2])
    v = [advance(w,E) for w in u[:8]]
    initial = []
    for i, left in enumerate(v):
        series = [[] for _ in v]
        for _ in range(8 + len(vertices)):
            for row, right in zip(series, v):
                row.append(pair(left, right))
            left = advance(left, M)
        for row in series:
            assert all(residual(row,t) == 0 for t in range(8,8+len(vertices)))
        a = series[i]
        initial.append(a[0])
        if i < 2:
            assert residual(a,7) % 2 == 1
            assert residual(a,7,(1,-1,0,-1,1,0,-1)) % 2 == 1
        if i <= 4:
            g = graph_for(i+4)
            w = [1]*len(g)
            for n in range(1, i+4+18):
                if n > i+4:
                    assert sum(w) == a[n-(i+4)-1]
                w = [sum(w[j] for j in row) for row in g]
    # A degree-six polynomial over F2 is irreducible if no monic
    # polynomial of degree one, two or three divides it.
    for d in range(1,4):
        for low in product((0,1),repeat=d):
            assert remainder([1,-1,0,-1,1,0,-1], list(low)+[1], 2)
    print('A190033 all-width diagonal certificate passed. T(k+1,k) for k=4..11:', initial)


if __name__ == '__main__':
    diagonal_check()
