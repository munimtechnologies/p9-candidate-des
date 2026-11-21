"""Small dense least-squares tools (pure Python standard library).

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.
"""


def solve_linear(A, b):
    """Solve A x = b by Gaussian elimination with partial pivoting."""
    n = len(A)
    M = [list(map(float, A[i])) + [float(b[i])] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        if abs(M[p][c]) < 1e-300:
            raise ValueError("singular matrix")
        if p != c:
            M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / piv
            if f != 0.0:
                row_r = M[r]
                row_c = M[c]
                for k in range(c, n + 1):
                    row_r[k] -= f * row_c[k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n]
        for k in range(r + 1, n):
            s -= M[r][k] * x[k]
        x[r] = s / M[r][r]
    return x


def invert(A):
    n = len(A)
    cols = []
    for j in range(n):
        e = [0.0] * n
        e[j] = 1.0
        cols.append(solve_linear(A, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def _cost(r):
    return sum(x * x for x in r)


def levenberg_marquardt(fun, p0, steps, max_iter=40, lam0=1e-3, rtol=1e-9):
    """Minimise sum(fun(p)**2). Forward-difference Jacobian with the given steps.

    Returns (p, residuals, cost, JTJ) with JTJ evaluated at the last Jacobian.
    """
    p = [float(x) for x in p0]
    r = fun(p)
    cost = _cost(r)
    lam = lam0
    n = len(p)
    JTJ = [[0.0] * n for _ in range(n)]
    for _ in range(max_iter):
        J = []
        for j in range(n):
            q = list(p)
            q[j] += steps[j]
            rj = fun(q)
            J.append([(rj[i] - r[i]) / steps[j] for i in range(len(r))])
        JTJ = [[sum(J[a][i] * J[b][i] for i in range(len(r))) for b in range(n)] for a in range(n)]
        JTr = [sum(J[a][i] * r[i] for i in range(len(r))) for a in range(n)]
        improved = False
        rel = 0.0
        for _ in range(12):
            A = [[JTJ[a][b] for b in range(n)] for a in range(n)]
            for a in range(n):
                A[a][a] = JTJ[a][a] * (1.0 + lam) + 1e-12
            try:
                delta = solve_linear(A, [-x for x in JTr])
            except ValueError:
                lam *= 10.0
                continue
            q = [p[k] + delta[k] for k in range(n)]
            rq = fun(q)
            cq = _cost(rq)
            if cq < cost:
                rel = (cost - cq) / max(cost, 1e-300)
                p, r, cost = q, rq, cq
                lam = max(lam / 10.0, 1e-12)
                improved = True
                break
            lam *= 10.0
        if not improved or rel < rtol:
            break
    return p, r, cost, JTJ
