"""Exact compilation to a product of 3-CNF counts. Standard library only.

Histograms are dictionaries period -> multiplicity. We work in time
polynomial in the number of STATES, not the length of these dictionaries.
The producer uses only public information A,B, never a supplied quotient.
"""
from collections import defaultdict
from functools import lru_cache
from math import gcd, lcm, prod


@lru_cache(None)
def pp(n):
    """List of pairs (prime, full power)."""
    out = []
    p = 2
    while p*p <= n:
        q = 1
        while n % p == 0:
            n //= p
            q *= p
        if q > 1:
            out.append((p, q))
        p += 1
    if n > 1:
        out.append((n, n))
    return tuple(out)


@lru_cache(None)
def divisors(n):
    ds = [1]
    for p, q in pp(n):
        old = ds[:]
        while q > 1:
            ds.extend(q*d for d in old)
            q //= p
    return tuple(sorted(ds))


def clean(x):
    return {i: m for i, m in x.items() if m}


def product(a, x):
    y = defaultdict(int)
    for d, m in a.items():
        for t, j in x.items():
            y[lcm(d, t)] += gcd(d, t)*m*j
    return clean(y)


def mass(a):
    return sum(i*m for i, m in a.items())


def misses(s, a):
    return all(a % q for p, q in pp(s))


def inside(s, U):
    return prod(q for p, q in pp(s) if p in U)


def split_basis(A, b):
    # Deletion tests remove whole prime powers, not single factors.
    free = {s for s in range(1, b+1) if not any(misses(s, a) for a in A)}
    U = {p for s in free if all(s//q not in free for _, q in pp(s))
         for p, _ in pp(s)}
    for t in range(1, b+1):
        assert (inside(t, U) in free) == (t in free)
    return U, free


class Reject(Exception):
    pass


def projected(A, B, a):
    """Recover C_a X, using fixed-point counts on the target support."""
    C = {}
    for v in sorted(w for w in B if w % a == 0):
        mA = sum(i*m for i, m in A.items() if v % i == 0)
        mB = sum(i*m for i, m in B.items() if v % i == 0)
        earlier = sum(i*m for i, m in C.items() if v % i == 0)
        q, rem = divmod(a*mB - mA*earlier, v*mA)
        if rem or q < 0:
            raise Reject
        if q:
            C[v] = q
    return C


def origin(A, B, b, free):
    """A signed preimage. Any rejection here is fatal for actual solutions."""
    projections = {a: projected(A, B, a) for a in A}
    x0 = {}
    for s in range(b, 0, -1):
        z = 0
        if s not in free:
            a = next(a for a in A if misses(s, a))
            v = lcm(a, s)
            numerator = sum(i*m for i, m in projections[a].items() if i % v == 0)
            z, rem = divmod(numerator, a*s)
            if rem:
                raise Reject
        x0[s] = z - sum((j//s)*x0[j] for j in range(2*s, b+1, s))
    if product(A, clean(x0)) != B:
        raise Reject
    return clean(x0)


class CNF:
    """Signed wires, little endian, clauses have at most three literals."""
    def __init__(self):
        self.n, self.clauses, self.fields = 1, [(1,)], {}
        self.gates = []
        self.one, self.zero = 1, -1

    def wire(self):
        self.n += 1
        return self.n

    def field(self, t, cap):
        assert cap >= 1
        xs = tuple(self.wire() for _ in range(cap.bit_length()))
        self.fields[t] = xs
        return xs

    def gate(self, a, b, xor=False):
        if abs(a) == 1 or abs(b) == 1:
            if abs(b) == 1:
                a, b = b, a
            if xor:
                return -b if a == 1 else b
            return b if a == 1 else -1
        if a == b or a == -b:
            if xor:
                return -1 if a == b else 1
            return a if a == b else -1
        c = self.wire()
        if xor:
            self.clauses.extend(((a, b, -c), (-a, -b, -c),
                                 (a, -b, c), (-a, b, c)))
        else:
            self.clauses.extend(((a, -c), (b, -c), (-a, -b, c)))
        self.gates.append((c, a, b, xor))
        return c

    def add(self, a, b, carry=-1):
        """Add modulo 2^w. The caller supplies enough bits."""
        out = []
        for x, y in zip(a, b, strict=True):
            t = self.gate(x, y, True)
            out.append(self.gate(t, carry, True))
            carry = -self.gate(-self.gate(x, y), -self.gate(t, carry))
        return tuple(out)

    def negate(self, a):
        return tuple(-x for x in a)

    def sub(self, a, b):
        return self.add(a, self.negate(b), 1)

    def const(self, i, w):
        return tuple(1 if (i >> j) & 1 else -1 for j in range(w))

    def times(self, v, c, w):
        x = self.const(0, w)
        for i in range(c.bit_length()):
            if (c >> i) & 1:
                x = self.add(x, ((-1,)*i + v + (-1,)*w)[:w])
        return x

    def require(self, x, c):
        for a, b in zip(x, self.const(c, len(x)), strict=True):
            assert abs(a) != 1 or a == b or a == -b
            if a == b:
                continue
            if a == -b:
                raise Reject
            self.clauses.append((a*b,))

    def models(self, assignment, check=True):
        """Complete the uniquely determined gates and check all clauses."""
        val = [False]*(self.n+1)
        val[1] = True
        def lit(a):
            return val[abs(a)] == (a > 0)
        for t, wires in self.fields.items():
            v = assignment.get(t, 0)
            if not 0 <= v < 1 << len(wires):
                return False
            for j, a in enumerate(wires):
                val[a] = bool((v >> j) & 1)
        for c, a, b, xor in self.gates:
            val[c] = lit(a) ^ lit(b) if xor else lit(a) and lit(b)
        if check:
            return all(any(lit(a) for a in clause) for clause in self.clauses)
        return val

    def dimacs(self):
        return ('p cnf %d %d\n' % (self.n, len(self.clauses)) +
                ''.join(' '.join(map(str, c))+' 0\n' for c in self.clauses))


def sieve(data, cnf, inverse=False):
    for p in sorted({p for e in data for p, _ in pp(e)}):
        for t in sorted(data, reverse=not inverse):
            if t % p == 0:
                e = t//p
                if inverse:
                    data[e] = cnf.sub(data[e], data[t])
                else:
                    data[e] = cnf.add(data[e], data[t])


def block(r, ds, x, free, a, mode):
    """Returns CNF and decoder. x represents a signed origin within the block."""
    c = {d: sum((t//d)*v for t, v in x.items() if t % d == 0)
         for d in ds if d not in free}
    if any(v < 0 for v in c.values()):
        raise Reject
    m = c[1]
    Y = product({a: 1}, x)
    if any(v < 0 for v in Y.values()):
        raise Reject
    assert mass(Y) == a*m
    C = {e for e in ds if (h := gcd(a, e)) <= Y.get(a*e//h, 0)}
    D = {d for e in C for d in divisors(e)}
    if any(d not in D and v for d, v in c.items()):
        raise Reject
    if not m:
        return None
    if any(d*v > m for d, v in c.items()) or not C:
        raise Reject
    assert sum(C) <= len(divisors(a))*m
    f = CNF()
    f.candidates, f.closure, f.r = C, D, r
    # Valid even on out-of-range bit patterns. In either direction each
    # intermediate row has at most m terms, each of magnitude at most 2m.
    width = (4*m*m+2).bit_length()+1
    if mode == 'ordinary':
        h = {e: f.const(0, width) for e in D}
        for e in sorted(C):
            g = gcd(a, e)
            bound = Y[a*e//g]//g
            h[e] = f.times(f.field(r*e, bound), e, width)
        sieve(h, f)
        for d in D:
            if d in c:
                f.require(h[d], d*c[d])
        f.decode = lambda fields: clean(fields)
    elif mode == 'free':
        h = {}
        for d in sorted(D):
            if d in c:
                h[d] = f.const(d*c[d], width)
            else:
                h[d] = f.times(f.field(r*d, m//d), d, width)
        sieve(h, f, inverse=True)
        for e in D:
            if e in C:
                f.clauses.append((-h[e][-1],))
            else:
                f.require(h[e], 0)
        def decode(fields):
            vals = f.models(fields, check=False)
            out = {}
            for e in D:
                word = sum(1 << j for j, z in enumerate(h[e]) if vals[abs(z)] == (z > 0))
                assert word % e == 0
                out[r*e] = word//e
            return clean(out)
        f.decode = decode
    else:
        raise ValueError(mode)
    return f


def compile_product(A, B, mode='ordinary', anchor=None):
    """None means rejection. Otherwise multiply counts of the returned list."""
    if not A or not B or min(A) < 1 or min(B) < 1 or min(A.values()) < 1 or min(B.values()) < 1:
        raise ValueError("use positive nonempty cycle histograms")
    b, rem = divmod(mass(B), mass(A))
    if rem:
        return None
    try:
        U, free = split_basis(A, b)
        x0 = origin(A, B, b, free)
        by_r = defaultdict(list)
        for t in range(1, b+1):
            e = inside(t, U)
            by_r[t//e].append(e)
        if anchor is None:
            anchor = min(A, key=lambda a: (len(divisors(inside(a, U))), a))
        assert anchor in A
        a = inside(anchor, U)
        out = []
        for r, ds in by_r.items():
            x = {e: x0[r*e] for e in ds if r*e in x0}
            f = block(r, ds, x, free, a, mode)
            if f:
                out.append(f)
        return out
    except Reject:
        return None
