"""Checks for the paper "Which quantum cosmological billiards have exactly one evolution?".
Exact arithmetic (fractions) where marked "exact"; otherwise random samples in floating point: they test the formulas, they prove nothing.
Lines "control" test statements that are false: the program demands that they fail. Needs Python 3.9 and numpy."""
from fractions import Fraction as F
import itertools, math, random
import numpy as np
bad = 0
def say(name, good, text=''):
    global bad
    bad += not good
    print(('ok    ' if good else 'WRONG ') + name + (': ' + text if text else ''))
rng = np.random.default_rng(7); random.seed(7)

# 1. Table 2 (exact): <w,w'> = (sum w)(sum w')/(d-1) - sum w_a w'_a
def ip(v, w): return F(sum(v)) * F(sum(w)) / (len(v) - 1) - sum(F(a) * F(b) for a, b in zip(v, w))
good = True
for d in range(3, 11):
    e = [[F(i == j) for j in range(d)] for i in range(d)]; sig = [F(1)] * d
    lin = lambda *t: [sum(c * v[i] for c, v in t) for i in range(d)]
    good &= ip(sig, sig) == F(d, d - 1) and ip(lin((1, e[1]), (-1, e[0])), lin((1, e[1]), (-1, e[0]))) == -2
    g = lin((1, sig), (1, e[0]), (-1, e[1]), (-1, e[2])); nul = lin((1, sig), (-1, e[0]))
    good &= ip(g, g) == -2 and ip(nul, nul) == 0
    for a in range(2, d - 1):
        cur = [1 - F(i < a, a) for i in range(d)]; cu2 = [1 - F(i >= a, d - a) for i in range(d)]
        good &= ip(cur, cur) == 1 - F(1, a) and ip(cur, cu2) == 1 and ip(cur, sig) == 1
    for p in range(1, d - 1):
        fl = [F(i < p) for i in range(d)]; good &= ip(fl, fl) == -F(p * (d - 1 - p), d - 1) and ip(fl, sig) == F(p, d - 1)
say('Table 2, d = 3..10 (exact)', good)

# 2. Table 1: products of spheres (dimensions sp), hyperbolic spaces (hy) and a flat torus of dimension r, Gram matrix of the walls
def parts(n, lo=2):
    yield []
    for a in range(lo, n + 1):
        for q in parts(n - a, a): yield [a] + q
def margin(sp, hy, r, lam, positive_lambda=False):
    """largest value of min_j(|l_j|+l_j(T)) - 2 max_i w_i(T) for T = al n + be l; on T all w_i agree, and all l_j up to the norm"""
    s, h, d = sum(sp), sum(hy), sum(sp) + sum(hy) + r; best = -9.
    n2, l2 = 1 - 1 / h, 1 - 1 / s
    for be in np.linspace(-.9, 1.5, 481):
        disc = be * be - n2 * (be * be * l2 - 1)
        if disc < 0: continue
        al = (-be + math.sqrt(disc)) / n2; w, l = al * n2 + be, al + be * l2; sg = al + be
        if w < 0 or l <= 0: continue
        W = max(w, sg if positive_lambda else 0); v = math.sqrt(1 - 1 / min(sp)) + l - 2 * W
        if lam: v = min(v, math.sqrt(d / (d - 1)) + sg - 2 * W)
        best = max(best, v)
    return best
cases = [(s, h, r, L) for d in range(4, 11) for a in range(2, d - 1) for s in parts(a) for h in parts(d - a) if sum(s) == a and h for r in [d - a - sum(h)] for L in (0, 1)]
ms = [margin(s, h, r, L) for s, h, r, L in cases]
say('Table 1, spheres with hyperbolic factors, D <= 11, Lambda <= 0', min(ms) > 0, '%d cases, smallest margin %.3f' % (len(ms), min(ms)))
say('control: with Lambda > 0 condition (1.2) must fail in all of them', max(margin(s, h, r, 0, True) for s, h, r, L in cases if not L) < 0)
say('one sphere factor, any dimension: 1/m < 1/s + 4/h', all(margin([m], [h], 0, 0) > 0 for m in range(2, 30, 3) for h in range(2, 60, 7)))
say('control: S^2 x S^30 x H^40 violates it', margin([2, 30], [40], 0, 0) < 0)

# 3. Eleven dimensions (exact where possible)
def cov(S, d=10): return [F(i in S) for i in range(d)]
for a in (4, 7):
    cur = [1 - F(i < a, a) for i in range(10)]; fl = cov(range(a, 10))
    say('S^%d x T^%d with flux: walls orthogonal, norms %s and %s (exact)' % (a, 10 - a, ip(cur, cur), ip(fl, fl)), ip(cur, fl) == 0 and ip(cur, cur) == 1 - F(1, a) and ip(fl, fl) == -2, 'margin of (1.2) %.3f' % (2 * math.sqrt(1 - 1 / a)))
def norm(tr, r): return sum(x * y * ip(cov(a), cov(b)) for a, x in zip(tr, r) for b, y in zip(tr, r))
four = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (0, 3, 9)]
say('four fluxes on T^10: norm of (2,2,2,1) is %s (exact)' % norm(four, (2, 2, 2, 1)), norm(four, (2, 2, 2, 1)) == 2 and all(len(set(a) & set(b)) < 2 for a, b in itertools.combinations(four, 2)))
say('control: three disjoint triples have no timelike combination (exact samples)', all(norm(four[:3], [random.randint(0, 9) for _ in range(3)]) <= 0 for _ in range(500)))
br = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (1, 4, 5), (2, 3, 5)]; v = [F(x, 8) for x in (-5, -3, -2, -1, 0, 3)]; wt = [F(3, 16), F(1, 4), F(3, 16), F(3, 16), F(3, 16)]
D = [[F(i == c) - F(i == a) - F(i == b) for i in range(6)] for a, b, c in br]
say('nilmanifold of dimension 6: |delta|^2 = 3/4, point in the hull (exact)', sum(x * x for x in v) == F(3, 4) and [sum(l * x[i] for l, x in zip(wt, D)) for i in range(6)] == v and sum(wt) == 1 and all(sum(x * y for x, y in zip(z, v)) == F(3, 4) for z in D))

# 4. Theorem 1: the three estimates and the multiplier, random walls and random points with H = 0
def walls(ok):
    while True:
        n = rng.integers(1, 4); l = [np.r_[rng.uniform(1, 4), rng.normal(size=n)] for _ in range(rng.integers(1, 4))]; k = rng.uniform(.2, 3)
        nn = [x[0] ** 2 - x[1:] @ x[1:] for x in l]
        if min(nn) < .05: continue
        m = min(math.sqrt(a) + x[0] for a, x in zip(nn, l)) - 2 * k
        if (m > .1) if ok else (m < -.3 and k < min(x[0] for x in l)): return n, np.array(l), k, m
def point(n, l, k):
    y = rng.normal(size=n) * 2; a = rng.uniform(0, 5); tj = np.exp(l @ np.r_[a, y] - rng.uniform(0, 1, len(l))); tau = tj.sum(); dt = tj @ l
    M = math.sqrt(tau) / math.sqrt(rng.uniform(1e-4, 1)); p = rng.choice([-1, 1]) * math.sqrt(max(M * M - tau, 0)); x = rng.uniform(0, 1); u = rng.normal(size=n); q = x * M * u / np.linalg.norm(u)
    return tau, dt[0], dt[1:], M, p, q, (1 - x * x) * M * M          # V; V_a = K V is the worst case
def xidot(tau, ta, ty, M, p, q, V, K): return (tau * K * V - ta * M * M + p * (q @ ty)) / M ** 3
worst = [-9.] * 3; de = 1e-3; mult = 9.
for _ in range(1500):
    n, l, K, m = walls(True); c0 = min(min(x[0] - np.linalg.norm(x[1:]) * r - K * (1 - r * r) for r in np.linspace(0, 1, 101)) for x in l)
    for _ in range(20):
        tau, ta, ty, M, p, q, V = point(n, l, K); worst[0] = max(worst[0], xidot(tau, ta, ty, M, p, q, V, K) * M / tau + c0)
        if p > .1 * M:
            fd = (K * V - ta - (1 - de) * (p * p * ta - p * (q @ ty)) / tau) / p; worst[1] = max(worst[1], fd * p / M ** 2 + .5 * c0 if de * 40 < c0 else -9)
            fp, fy, fa = 1 / p, -(1 - de) / 2 * ty / tau, -(1 - de) / 2 * ta / tau; a0 = -2 * p * fa + fp * ta; cs = max(K * fp, np.linalg.norm(fy) / M)
            if de * 40 < c0: mult = min(mult, (a0 - cs * M * M - fy @ fy / cs) * p / M ** 2)
        if p < 0:
            K1 = 400; g = np.linalg.norm(ty) / ta
            if tau < 1e-3 * M * M and g < .9: worst[2] = max(worst[2], (p * K * V + (K1 - 1) * p * ta - K1 * (q @ ty)) / (ta * M))
say('Theorem 1: turn, rise, fall', worst[0] < 1e-9 and worst[1] < 0 and worst[2] < 0, 'largest values %.1e %.1e %.1e (all must be <= 0)' % tuple(worst))
say('Theorem 1: the multiplier exists', mult > 0, 'smallest margin %.1e' % mult)
cnt = 0
for _ in range(300):
    n, l, K, m = walls(False); hit = False
    for x in l:
        for r in np.linspace(0, 1, 41): hit |= K * (1 - r * r) - x[0] + np.linalg.norm(x[1:]) * r > 0
    cnt += hit
say('control: if (1.2) is violated the estimate of the turn must fail', cnt == 300, '%d of 300' % cnt)

# 5. Theorem 6: the exact transformation, the linear flow, the escape function
def pt(mu, nu):                               # random rational point; X+- = e^{t+-y}
    Xp, Xm, Pp, Pm = [F(random.randint(1, 40), random.randint(1, 9)) for _ in range(2)] + [F(random.randint(-40, 40), random.randint(1, 9)) for _ in range(2)]
    T, Y, PT, PY = (Xp + Xm) / 2, (Xp - Xm) / 2, Pp + Pm, Pp - Pm; E = Xp * Xm; p, q = Xp * Pp + Xm * Pm, Xp * Pp - Xm * Pm
    return T, Y, PT, PY, E, p, q, E * (mu ** 2 * T * T - nu ** 2 * Y * Y)
good = True
for _ in range(300):
    mu, nu = F(random.randint(1, 9), 4), F(random.randint(1, 9), 4); T, Y, PT, PY, E, p, q, U = pt(mu, nu)
    good &= p * p - q * q - U == E * (PT ** 2 - mu ** 2 * T * T - PY ** 2 + nu ** 2 * Y * Y)
    dT, dPT, dY, dPY = 2 * PT, 2 * mu ** 2 * T, -2 * PY, -2 * nu ** 2 * Y; ta, tm, s, u = PT + mu * T, PT - mu * T, PY + nu * Y, PY - nu * Y
    good &= dPT + mu * dT == 2 * mu * ta and dPT - mu * dT == -2 * mu * tm and dPY + nu * dY == -2 * nu * s and dPY - nu * dY == 2 * nu * u
    good &= PT ** 2 - mu ** 2 * T * T - PY ** 2 + nu ** 2 * Y * Y == ta * tm - u * s
say('Theorem 6: Theta = E L_0 and the linear flow (exact)', good)
def ss(z): z = min(1., max(0., z)); return z * z * (3 - 2 * z)
class Esc:
    def __init__(s, mu, nu): s.mu, s.nu = mu, nu; s.y1 = math.atanh(mu / nu) + .1; s.e1, s.de, s.K1, s.K2, s.K3 = .1, 2e-4, 40., 4., 400.
    def loglam(s, y): z = abs(y) - s.y1; return 0. if z < 0 else (2 * (z ** 3 - z ** 4 / 2) if z < 1 else 2 * z - 1)
    def U(s, t, y): return math.exp(4 * t) * (s.mu ** 2 * math.cosh(y) ** 2 - s.nu ** 2 * math.sinh(y) ** 2)
    def parts(s, x):
        t, y, p, q = x; tl = s.mu ** 2 * math.exp(s.loglam(y) + 4 * t); M = math.sqrt(p * p + tl); xi = p / M; Xi = xi + s.e1 * q * math.tanh(y) / M
        ell = math.log(xi) if xi > .125 else math.log(.125) + math.tanh(8 * xi - 1)
        fp = math.log(M) + ell - (1 - s.de) / 2 * math.log(tl) + Xi; fm = s.de / 2 * math.log(p * p + s.K1 * tl) + s.K2 * Xi
        return M, tl, Xi, xi, fm + ss(2 * Xi + .5) * (fp + s.K3 - fm)
    def rate(s, x):                            # derivatives of Xi and f along the motion, by central differences
        t, y, p, q = x; e4 = math.exp(4 * t); v = np.array([2 * p, -2 * q, 4 * s.U(t, y), -(s.nu ** 2 - s.mu ** 2) * e4 * math.sinh(2 * y)]); M = s.parts(x)[0]; h = 1e-5 / M
        a, b = s.parts(np.array(x) + h * v), s.parts(np.array(x) - h * v); return (a[2] - b[2]) / (2 * h) / M, (a[4] - b[4]) / (2 * h) / M
    def sample(s):
        t = rng.uniform(2, 3); y = rng.choice([rng.normal() * .3, rng.normal() * 2]); u = s.U(t, y); r = math.exp(2 * t) * math.exp(rng.normal() * 2 - 1) * rng.choice([-1, 1])
        if rng.random() < .5 and r * r + u >= 0: return t, y, rng.choice([-1, 1]) * math.sqrt(r * r + u), r
        return (t, y, r, rng.choice([-1, 1]) * math.sqrt(r * r - u)) if r * r - u >= 0 else s.sample()
E3 = Esc(1., 1.6); wx, wf, wfall, inside, nout = -9., -9., -9., -9., 0
for _ in range(60000):
    x = E3.sample(); M, tl, Xi, xi, f = E3.parts(x); a, b = E3.rate(x); wx = max(wx, a / (tl / M ** 2) + 2e-3 * (x[3] ** 2 / M ** 2 + math.tanh(x[1]) ** 2)); near = x[2] > 0 and abs(x[1]) < .3 and abs(x[3]) < .3 * M
    if near: inside = max(inside, b - 4 * E3.de * abs(x[2]) / M)
    elif Xi > -.5: wf = max(wf, b); nout += 1
    if Xi < -.25: wfall = max(wfall, b / (tl / M ** 2))
say('Theorem 6: Xi decreases on H = 0', wx < 1e-6, 'largest value %.1e' % wx)
say('Theorem 6: f decreases away from the orbit', wf < 0 and wfall < 0 and inside < 1e-5, 'outside %.1e (%d points), falling %.1e, near the orbit %.1e' % (wf, nout, wfall, inside))
x = (2.5, 0., E3.mu * math.exp(5.), 0.); say('control: on the orbit y = q = 0 the function f must increase', E3.rate(x)[1] > 1e-4, '%.1e' % E3.rate(x)[1])
tube = lambda mu, nu, R: R ** (1 - nu / mu)
say('Theorem 6: the tube of the orbit shrinks', tube(1, 1.6, 1e6) < 1e-3); say('control: for nu <= mu it must not shrink', tube(1, 1., 1e6) >= 1 and tube(1, .7, 1e6) >= 1)
print('RESULT ' + ('ALL CHECKS PASSED' if not bad else '%d CHECKS WRONG' % bad)); raise SystemExit(bool(bad))
