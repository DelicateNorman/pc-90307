"""Independent checks for PC-90307. Python, NumPy, SciPy. Use assertions."""
from itertools import product, combinations
from math import prod, factorial, sqrt, comb, log, pi
import numpy as np
from scipy.special import gammaln
from scipy.optimize import brentq, minimize_scalar

if not __debug__:
    raise RuntimeError("Assertions required")


def close(x, y, tol=2e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def fun(f, a):
    w, u = np.linalg.eigh(a)
    return (u*f(w)) @ u.conj().T


def proj(x):
    return np.outer(x, x.conj())


def power(x, n):
    y = np.ones((1, 1))
    for _ in range(n):
        y = np.kron(y, x)
    return y


eye = np.eye(2)
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
v = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])/sqrt(3)
tet = np.einsum("ij,jkl->ikl", v, pauli)


def dims(lam):
    n, d = sum(lam), len(lam)
    l = [lam[j]+d-1-j for j in range(d)]
    vand = prod(a-b for a, b in combinations(l, 2))
    den = prod(factorial(i) for i in l)
    assert factorial(n)*vand % den == 0
    hden = prod(factorial(i) for i in range(d))
    assert vand % hden == 0
    return factorial(n)*vand//den, vand//hden


def shapes():
    # Independent Young-lattice branching counts for multiplicities.
    num = 0
    for d in range(2, 6):
        m = {(0,)*d: 1}
        for n in range(20):
            total, nxt = 0, {}
            for x, z in m.items():
                f, h = dims(x)
                assert z == f
                total += z*h
                num += 1
                for j in range(d):
                    if j == 0 or x[j-1] > x[j]:
                        y = x[:j]+(x[j]+1,)+x[j+1:]
                        nxt[y] = nxt.get(y, 0)+z
            assert total == d**n
            m = nxt
    print("Branching vs multiplicities, total dimensions:", num, "shapes")


def sym(n):
    # Isometric Dicke basis in the full tensor product, including n=0.
    a = np.zeros((2**n, n+1))
    for j in range(2**n):
        k = j.bit_count()
        a[j, k] = 1/sqrt(comb(n, k))
    close(a.T @ a, np.eye(n+1))
    return a


def tetra():
    close(v @ v.T, (4*np.eye(4)-1)/3)
    minus = (eye-tet)/2
    for n in range(1, 4):
        s = sym(n)
        orbit = sum(power(p, n) for p in minus)
        if n <= 2:
            close(orbit, 4*(s @ s.T)/(n+1))
        else:
            assert np.linalg.norm(orbit - s @ s.T) > 0.1
    # Complementary slackness on the symmetric and singlet spaces.
    for r, sign in [(0.42, 1), (0.6, 0), (0.9, -1)]:
        states = (eye+r*tet)/2
        g = sqrt(1-r*r)/2
        q = (1-r/3)/2
        close(np.sign(round(g-q, 12)), sign)
        b = (1-r)/2
        for n in [1, 2]:
            u = sym(n)
            p = u @ u.T
            left = np.eye(2**n)-p
            y = (b**n*p + g**n*left)/4
            ms = [(n+1)*power(x, n)/4+left/4 for x in minus]
            close(sum(ms), np.eye(2**n))
            for a, m in zip(states, ms):
                z = power(a, n)/4-y
                assert np.linalg.eigvalsh(z).min() > -1e-11
                assert np.linalg.eigvalsh(m).min() > -1e-11
                close(m @ z, 0)

        def objective(x):
            return x*log(x)+(1-x)*log(1-x)-(2*x-1)*log(q/g)-log(g)
        c = min(objective(0.5), minimize_scalar(
            objective, bounds=(0.5, 0.999999), method='bounded',
            options={'xatol': 1e-12}).fun)
        close(c, -log(2*g if g >= q else q + g*g/q))
        pair = -log(np.trace(fun(np.sqrt, states[0]) @
                             fun(np.sqrt, states[1])).real)
        close(pair, -log((1+4*g)/3))
        if r == 0.9:
            close(c, log(35/17))
        print("r=%.2f  C=%.9f  K=%.9f  pair=%.9f" % (r, -log(2*g), c, pair))


def prefactors():
    # Fixed shapes, compare against direct evaluation of factorial ratio.
    # For d=2 f is also a difference of two binomial coefficients.
    for d in range(2, 6):
        p = d*(d-1)//2
        alpha = (d*d-1)/2
        b = d**(p+d/2)*(2*pi)**((1-d)/2)
        for j in range(d):
            nu = [j]+[0]*(d-1)
            if d == 2:
                k = 200
                f, _ = dims((k+j, k))
                assert f == comb(2*k+j, k)-comb(2*k+j, k-1)
            for t in [10000, 100000]:
                n = d*t+j
                l = np.array(nu)+t+np.arange(d-1, -1, -1)
                x = gammaln(n+1)-sum(gammaln(l+1))+alpha*log(n)-n*log(d)
                assert abs(x-log(b)) < 200/t
    print("Balanced diagram constants: d=2..5, all 14 residues, two scales")


def merge(a, b):
    c = fun(np.sqrt, a)
    h = np.linalg.inv(c)
    z = c @ fun(np.sqrt, h @ b @ h) @ c
    close(z @ np.linalg.solve(a, z), b)
    return z


def merge_checks():
    rng = np.random.default_rng(314)
    r = 0.6
    states = (eye+r*tet)/2
    unmerged = sum(fun(np.log, a) for a in states)/4
    close(unmerged, log(0.4)*eye)
    for a, b in combinations(states, 2):
        z = merge(a, b)
        w = 2*fun(np.log, z)-fun(np.log, a)-fun(np.log, b)
        close(np.trace(w), 0)
        assert np.trace(fun(np.exp, unmerged+w/4)).real > 0.80001
        assert np.linalg.norm(2*fun(np.log, (a+b)/2) -
                              fun(np.log, a)-fun(np.log, b)) > 0.01
    a, b = np.diag([0.8, 0.2]), np.diag([0.2, 0.8])
    close(merge(a, b), 0.4*eye)  # commuting balanced positive control
    for k in [1, 2, 3]:
        for _ in range(12):
            s = rng.dirichlet(np.ones(4))
            t = min(s[0], s[1])
            weights = [s[0]-t, s[1]-t, s[2], s[3], 2*t]
            merged = list(states)+[merge(*states[:2])]
            z = rng.normal(size=(2**k+4, 2**k))+1j*rng.normal(size=(2**k+4, 2**k))
            u = np.linalg.qr(z)[0]
            p = np.array([np.diag(u @ power(x, k) @ u.conj().T).real for x in merged])
            old = np.sum(np.exp(s @ np.log(p[:4])))
            new = np.sum(np.exp(weights @ np.log(p)))
            lower = np.trace(fun(np.exp, sum(w*fun(np.log, a)
                       for w, a in zip(weights, merged)))).real**k
            assert old+1e-11 >= new >= lower-1e-11
        close(merge(*[power(x, k) for x in states[:2]]), power(merged[-1], k))
    print("All 6 tetrahedral merges strict, commuting equality, 36 measured coefficients")


def simplex():
    from scipy.linalg import helmert
    rng = np.random.default_rng(951)
    for d in [3, 4]:
        basis = [np.diag(x) for x in helmert(d)]
        for i, j in combinations(range(d), 2):
            e = np.outer(np.eye(d)[i], np.eye(d)[j])/sqrt(2)
            basis.extend([e+e.T, 1j*(e-e.T)])
        m = d*d
        h = np.einsum('ij,jkl->ikl', helmert(m).T*sqrt(m/(m-1)), basis)
        close(np.einsum('ikl,jlk->ij', h, h), (m*np.eye(m)-1)/(m-1))
        limit = 1/(sqrt(2)*d*(m-1))
        z = d+limit**2/8
        ts = [brentq(lambda t: sum(np.exp(t*np.linalg.eigvalsh(a)))-z, 0, limit)
              for a in h]
        states = [fun(np.exp, a*t)/z for a, t in zip(h, ts)]
        close([np.linalg.det(a) for a in states], np.full(m, z**(-d)))
        for _ in range(64):
            u = np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
            w = rng.dirichlet(np.ones(d-1))
            minors = [[np.linalg.slogdet(z*u[:, :j].conj().T @ a @ u[:, :j])[1]
                       for j in range(1, d)] for a in states]
            assert min(minors @ w) <= -min(ts)*d*limit/2
    print("Simplex examples d=3,4: equal determinants, 128 flag checks")


if __name__ == '__main__':
    shapes()
    tetra()
    prefactors()
    merge_checks()
    simplex()
