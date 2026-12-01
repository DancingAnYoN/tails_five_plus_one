"""Derive the spherically symmetric Einstein--Klein--Gordon equations directly from
the metric ansatz (PDF eq. 26/71)

    ds^2 = -alpha^2 dt^2 + a^2 (dr + beta dt)^2 + J^2 dOmega^2_{D-2},

with explicit angular coordinates on S^{D-2}, and check every equation of the notes
against the field equations  R_{mu nu} = kappa d_mu phi d_nu phi  (massless scalar,
trace-reversed form of G = kappa T) and  box phi = 0.

Nothing from the notes is used as input except the definitions
    A = K^r_r, B = K^theta_theta with K_ij = -(1/2) L_n gamma_ij,
    Phi = d_r phi, Pi = (a/alpha)(d_t phi - beta d_r phi).

Run:  python3 scripts/derive_from_metric.py [D ...]      (default D = 4 5 6)
Every printed residual should be 0.
"""
import sys
import sympy as sp

t, r, k = sp.symbols('t r kappa', real=True)


def ricci(g, X):
    """Ricci tensor R_{mu nu} of metric g in coordinates X (MTW conventions)."""
    N = len(X)
    gi = sp.simplify(g.inv())
    dg = [[[sp.diff(g[m, n], X[l]) for l in range(N)] for n in range(N)] for m in range(N)]
    Gam = [[[sp.simplify(sum(gi[s, l] * (dg[l][m][n] + dg[l][n][m] - dg[m][n][l])
                             for l in range(N)) / 2)
             for n in range(N)] for m in range(N)] for s in range(N)]
    R = sp.zeros(N, N)
    for m in range(N):
        for n in range(m, N):
            e = 0
            for s in range(N):
                e += sp.diff(Gam[s][m][n], X[s]) - sp.diff(Gam[s][m][s], X[n])
                for l in range(N):
                    e += Gam[s][s][l] * Gam[l][m][n] - Gam[s][n][l] * Gam[l][m][s]
            R[m, n] = R[n, m] = e
    return R, gi


def setup(D, mmief):
    n = D - 2
    th = sp.symbols('th1:%d' % (D - 1), real=True)  # n angles
    X = (t, r) + th
    a = sp.Function('a')(t, r)
    beta = sp.Function('beta')(t, r)
    phi = sp.Function('phi')(t, r)
    if mmief:
        f = sp.Function('f')(t)
        J = r + f
        alpha = a * (1 - beta)
    else:
        f = None
        J = sp.Function('J')(t, r)
        alpha = sp.Function('alpha')(t, r)
    N = D
    g = sp.zeros(N, N)
    g[0, 0] = -alpha**2 + a**2 * beta**2
    g[0, 1] = g[1, 0] = a**2 * beta
    g[1, 1] = a**2
    w = J**2
    for i in range(n):
        g[2 + i, 2 + i] = w
        w = w * sp.sin(th[i])**2
    return dict(n=n, X=X, a=a, beta=beta, phi=phi, J=J, alpha=alpha, f=f, g=g, th=th)


def z(e):
    return sp.simplify(sp.together(sp.expand(e)))


def check(D, mmief):
    S = setup(D, mmief)
    n, X, a, beta, phi, J, alpha, g = (S[x] for x in 'n X a beta phi J alpha g'.split())
    d = sp.diff
    R, gi = ricci(g, X)
    angles0 = {th: sp.pi / 3 for th in S['th']}  # generic angle; angular dependence cancels
    # field equations E_{mu nu} = R_{mu nu} - kappa d_mu phi d_nu phi
    dphi = [d(phi, x) for x in X]
    E = lambda m, nn: (R[m, nn] - k * dphi[m] * dphi[nn]).subs(angles0)
    # scalar wave equation  box phi
    sqrtg = alpha * a * J**n
    box = sum(d(sqrtg * sum(gi[m, nn] * dphi[nn] for nn in range(2)), X[m]) for m in range(2)) / sqrtg

    # definitions (K_ij = -1/2 L_n gamma_ij)
    A = (d(a * beta, r) - d(a, t)) / (alpha * a)
    B = (beta * d(J, r) - d(J, t)) / (alpha * J)
    Phi = d(phi, r)
    Pi = a * (d(phi, t) - beta * d(phi, r)) / alpha
    # constraint combinations from G_{mu nu} n^mu n^nu and G_{mu nu} n^mu e_r^nu
    nu = [1 / alpha, -beta / alpha]
    Rs = sum(gi[m, nn] * R[m, nn] for m in range(D) for nn in range(D)).subs(angles0)
    T = lambda m, nn: dphi[m] * dphi[nn] - sp.Rational(1, 2) * g[m, nn] * sum(
        gi[p, q] * dphi[p] * dphi[q] for p in range(2) for q in range(2))
    Gnn = sum(nu[m] * nu[nn] * (R[m, nn] - g[m, nn] * Rs / 2 - k * T(m, nn)) for m in range(2) for nn in range(2)).subs(angles0)
    Gnr = sum(nu[m] * (R[m, 1] - g[m, 1] * Rs / 2 - k * T(m, 1)) for m in range(2)).subs(angles0)

    out = {}
    if not mmief:
        Jr = d(J, r)
        H = (n / J**2 * ((n - 1) * (1 - Jr**2 / a**2 + J**2 * B**2) - 2 * J / a * d(Jr / a, r) + 2 * J**2 * A * B)
             - k / a**2 * (Pi**2 + Phi**2))                                         # (29)
        M = d(B, r) + Jr / J * (B - A) - k / (n * a) * Pi * Phi                       # (30)
        out['(29) H - 2(G_nn - k T_nn)'] = z(H - 2 * Gnn)
        out['(30) M - (G_nr - k T_nr)/n'] = z(M - Gnr / n)
        out['(31) dt a'] = z(d(a, t) - (-alpha * a * A + d(a * beta, r)))
        out['(31) dt J'] = z(d(J, t) - (-alpha * J * B + beta * Jr))
        # second time derivatives from the spatial field equations
        sol = sp.solve([E(1, 1), E(2, 2)], [d(a, t, 2), d(J, t, 2)], dict=True)[0]
        dtA = beta * d(A, r) - (d(alpha, r, 2) - d(a, r) / a * d(alpha, r)) / a**2 + alpha * (
            -n / (a**2 * J) * (d(J, r, 2) - d(a, r) / a * Jr) + A * (A + n * B) - k / a**2 * Phi**2)   # (32)
        dtB = beta * d(B, r) - Jr * d(alpha, r) / (a**2 * J) + alpha * (
            (n - 1) / J**2 * (1 - Jr**2 / a**2) - (d(J, r, 2) - d(a, r) / a * Jr) / (a**2 * J) + B * (A + n * B))  # (33)
        out['(32) dt A'] = z((d(A, t) - dtA).subs(sol))
        out['(33) dt B'] = z((d(B, t) - dtB).subs(sol))
        solp = sp.solve(box, d(phi, t, 2), dict=True)[0]
        out['(34) dt phi'] = z(d(phi, t) - (beta * Phi + alpha / a * Pi))
        out['(34) dt Phi'] = z(d(Phi, t) - d(beta * Phi + alpha / a * Pi, r))
        out['(34) dt(J^n Pi)'] = z((d(J**n * Pi, t) - d(J**n * (beta * Pi + alpha / a * Phi), r)).subs(solp))
    else:
        f = S['f']
        fd = d(f, t)
        Q = a * J * B
        out['(78) dt f = beta-(1-beta)Q'] = z(fd - (beta - (1 - beta) * Q))
        out['(80) beta'] = z(beta - (fd + Q) / (1 + Q))
        out['(81) alpha'] = z(alpha - a * (1 - fd) / (1 + Q))
        dra = (-(n - 1) / (2 * J) * (a**3 - a) - a**3 * J / 2 * B * (2 * A + (n - 1) * B)
               + k * a * J / (2 * n) * (Pi**2 + Phi**2))                               # (82)
        drB = (A - B) / J + k / (n * a) * Pi * Phi                                     # (83)
        # constraints: (82),(83) must be proportional to G_nn, G_nr combinations
        out['(82) dr a  [vs G_nn]'] = z((d(a, r) - dra) - a**3 * J / n * Gnn)
        out['(83) dr B  [vs G_nr]'] = z((d(B, r) - drB) - Gnr / n)
        out['(85) dt a'] = z(d(a, t) - (-a**2 * (1 - beta) * A + d(a * beta, r)))
        # evolution: solve spatial field eqs for d_t^2 a and d_t beta
        sol = sp.solve([E(1, 1), E(2, 2)], [d(a, t, 2), d(beta, t)], dict=True)[0]
        dtA = (beta * d(A, r) + a * (1 - beta) * A * (A + n * B)
               + (beta - 1) / a * (d(a, r, 2) / a - (d(a, r) / a)**2 - n * d(a, r) / (a * J) + k * Phi**2)
               + d(beta, r) * d(a, r) / a**2 + d(beta, r, 2) / a)                       # (86)
        dtB = (beta * d(B, r) + a * (1 - beta) * B * (A + n * B)
               + (n - 1) * (1 - beta) / J**2 * (a - 1 / a) + d(beta, r) / (a * J))      # (87)
        out['(86) dt A'] = z((d(A, t) - dtA).subs(sol))
        out['(87) dt B'] = z((d(B, t) - dtB).subs(sol))
        solp = sp.solve(box, d(phi, t, 2), dict=True)[0]
        F = beta * Pi + (1 - beta) * Phi
        out['(88) dt phi'] = z(d(phi, t) - (beta * Phi + (1 - beta) * Pi))
        out['(89) dt Phi'] = z(d(Phi, t) - d(beta * Phi + (1 - beta) * Pi, r))
        out['(90) dt(J^n Pi)'] = z((d(J**n * Pi, t) - d(J**n * F, r)).subs(solp))
        out['(91) dt Pi'] = z((d(Pi, t) - (d(F, r) + n * (1 - beta) * (a * B * Pi + Phi / J))).subs(solp))
    return out


if __name__ == '__main__':
    Ds = [int(x) for x in sys.argv[1:]] or [4, 5, 6]
    for D in Ds:
        for mm in (False, True):
            print('=== D = %d, %s' % (D, 'MMIEF gauge' if mm else 'general gauge'), flush=True)
            for key, val in check(D, mm).items():
                print('  %-34s %s' % (key, val), flush=True)
