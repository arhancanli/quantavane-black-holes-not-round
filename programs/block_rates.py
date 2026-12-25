"""Floating point test, no proof.  Limit r_h -> r_c: dS_2 times a deformed sphere S^n with the symmetry O(p) x O(n+1-p), n = D-2.
1. The deformed solution  w^2 dS_2 + dy^2 + a^2 dS^(p-1) + b^2 dS^(n-p)  with electric field c/w^2 is computed from the non-linear equations by shooting.
2. The second variation of the action is computed on it for the fields  w^2 e^(-(n-2)om), (metric of the sphere) e^(2 om), two-form fixed, with om = S_V:
     Q[om] = int { (n^2 - 4 Lambda w^2 + 4 (n-1)^2 c^2/w^2) om^2 - n(n-2)/2 w^2 |d om|^2 }.
   V: trace-free inside the block of size p (A), inside the other block (B), along the family (r), between the blocks (m).
3. Q / (n(n-1)(n-2)^2 e g int om^2 / F0), g = limit of g_D, extrapolated to e = 0 from four values of e, is compared with -(D-1), D-1, -(D-1-2p), 0.
   The cubic form tr M^3 and its symmetry are not used.  In the limit the rate of a block is this number times g e d(rate)/dq.
Control: the term with the electric field in Q is changed by 2 per cent; then the numbers must be wrong in every case."""
import sys, numpy as np

def rhs(y, P, m, L2, c, n):
    w, w1, a, a1, b, b1 = y; N = n-1; E2 = (c/w**2)**2; K1 = (L2+2*E2)/n; K2 = (L2-2*N*E2)/n; W, A, B = w1/w, a1/a, b1/b
    b2 = b*((m-1)/b**2-B*((m-1)*B+2*W+P*A)-K1) if m else 0.
    return np.array([w1, w*(1/w**2-W*(W+P*A+m*B)-K2), a1, a*((P-1)/a**2-A*((P-1)*A+2*W+m*B)-K1), b1, b2])

def shoot(w0, b0, P, m, L2, c, n, length, steps):
    """from the pole a = 0 (power series up to 1 per cent of the length), then Runge-Kutta; returns positions and values"""
    N = n-1; E2 = (c/w0**2)**2; K1 = (L2+2*E2)/n; K2 = (L2-2*N*E2)/n; s = .01*length
    w2 = w0*(1/w0**2-K2)/(P+1); b2 = b0*((m-1)/b0**2-K1)/(P+1) if m else 0.; a3 = -(K1+2*w2/w0+m*b2/b0)/P
    y = np.array([w0+w2*s*s/2, w2*s, s+a3*s**3/6, 1+a3*s*s/2, b0+b2*s*s/2, b2*s]); h = (length-s)/steps; X = [s]; Y = [y]
    for _ in range(steps):
        k1 = rhs(y, P, m, L2, c, n); k2 = rhs(y+h/2*k1, P, m, L2, c, n); k3 = rhs(y+h/2*k2, P, m, L2, c, n); k4 = rhs(y+h*k3, P, m, L2, c, n)
        y = y+h/6*(k1+2*k2+2*k3+k4); X.append(X[-1]+h); Y.append(y)
    return np.array(X), np.array(Y)

def newton(res, x):
    x = np.array(x, float)
    for _ in range(12):
        f = res(x); J = np.array([(res(x+1e-6*d)-res(x-1e-6*d))/2e-6 for d in np.eye(len(x))]).T; dx = np.linalg.lstsq(J, -f, rcond=None)[0]; x = x+dx
        if abs(dx).max() < 1e-12: break
    return x, abs(res(x)).max()

def background(n, p, L2, F0, c0, e, steps):
    """difference dw of w at the two ends is prescribed, so the round solution is excluded. Returns the pieces (position, w, a, b), the length, c, e, residual"""
    k = (n-2)/2*F0**-.5; P, m = p-1, n-p
    if p == 1:                                                   # pole x_1 = 1 to the equator x_1 = 0
        dw = -k*(n+1)*e
        def res(x): Y = shoot(x[0], 1., n-1, 0, L2, x[2], n, x[1], steps)[1][-1]; return np.array([Y[1], Y[3], x[0]-Y[0]-dw])
        x, r = newton(res, [F0**-.5*(1-(n-2)/2*n*e), np.pi/2, c0]); X, Y = shoot(x[0], 1., n-1, 0, L2, x[2], n, x[1], steps)
        return [(X, Y[:, 0], 1+0*X, Y[:, 2], 1)], x[1], x[2], r
    dw = k*(n+1)*e; L1 = np.pi/4                                 # two-sided: pole of the first block, pole of the second block
    def both(x): return shoot(x[1], x[0], P, m, L2, x[4], n, L1, steps), shoot(x[1]-dw, x[2], m, P, L2, x[4], n, x[3], steps)
    def res(x): l, r = both(x); l, r = l[1][-1], r[1][-1]; return np.array([l[0]-r[0], l[1]+r[1], l[2]-r[4], l[3]+r[5], l[4]-r[2], l[5]+r[3]])
    x, r = newton(res, [1-e*p, F0**-.5*(1+(n-2)/2*e*p), 1+e*(n+1-p), np.pi/4, c0]); (X, Y), (Z, U) = both(x); tot = L1+x[3]
    return [(X, Y[:, 0], Y[:, 2], Y[:, 4], 0), (tot-Z, U[:, 0], U[:, 4], U[:, 2], 1)], tot, x[4], r

def quadratic(n, p, L2, pieces, tot, c, wrong):
    """Q[om]/int om^2 for the four kinds; th = 0 at the pole of the first block, pi/2 at the pole of the second one"""
    P, m = p-1, n-p; t1 = np.pi/2/tot; I = {}
    for X, w, a, b, side in pieces:
        th = np.pi/2-t1*X if p == 1 else t1*X; s, C = np.sin(th), np.cos(th); h = abs(X[1]-X[0]); x0 = X[0] if p == 1 else min(X[0], tot-X[0])
        S = np.ones(len(X)); S[1:-1:2] = 4; S[2:-1:2] = 2; S *= h/3; me = a**P*b**m; dim = m if side else P
        V = n*n-2*L2*w*w+4*(n-1)**2*(1+wrong)*c*c/w**2
        integ = lambda g, power: float((g*S).sum()+g[0]*x0/(power+1))                      # Simpson and the small piece next to the pole
        kinds = {'B': (C*C, 2*s*C*t1, 2*(m+1)/b**2, 4*side), 'r': ((n+1-p)*s*s-p*C*C, 2*(n+1)*s*C*t1, 0*b, 0), 'm': (s*C, (C*C-s*s)*t1, P/a**2+m/b**2, 2)}
        if p > 1: kinds['A'] = (s*s, 2*s*C*t1, 2*(P+1)/a**2, 4*(1-side))
        for k, (o, o1, ev, pw) in kinds.items():
            u = I.setdefault(k, [0., 0.]); u[0] += integ(me*(V*o*o-n*(n-2)/2*w*w*(o1*o1+ev*o*o)), dim+max(pw-2, 0)); u[1] += integ(me*o*o, dim+pw)
    return {k: v[0]/v[1] for k, v in I.items()}

def case(D, p, steps):
    n = D-2; N = n-1; q = 2/(N*(n-2)); F0 = N*(1-n*q); L2 = n*N*(1-q); c0 = np.sqrt(n*N*q/2)/F0; g = -2*(n*n+7*n-2)/((n-1)*(n-2)*(n+5)); k2 = 2*(n+1)
    es = [1e-3, -1e-3, 5e-4, -5e-4]; val, ctl, worst = {}, {}, 0.
    for e in es:
        pieces, tot, c, r = background(n, p, L2, F0, c0, e, steps); worst = max(worst, r); nf = n*N*(n-2)**2/F0*e*g
        for store, wrong in ((val, 0), (ctl, .02)):
            for k, v in quadratic(n, p, L2, pieces, tot, c, wrong).items(): store.setdefault(k, []).append(v/nf)
    at0 = lambda v: sum(v[i]*np.prod([es[j]/(es[j]-es[i]) for j in range(4) if j != i]) for i in range(4))
    want = {'A': -(D-1), 'B': D-1, 'r': -(D-1-2*p), 'm': 0}; names = [k for k in 'ABrm' if k in val]
    ok = worst < 1e-6 and all(abs(at0(val[k])-want[k]) < .002 for k in names)
    fails = all(max(abs(np.array(ctl[k])-want[k])) > .5*(D-1) for k in names)
    print(f'D={D} p={p}: ' + '  '.join(f'({k}) {at0(val[k])+0:+.4f} [{want[k]:+d}]' for k in names) + f'   equations solved to {worst:.0e}', 'ok' if ok else 'FAIL')
    print('          control, field term 2 per cent off, at e = 0.001: ' + '  '.join(f'({k}) {ctl[k][0]:+.1f}' for k in names), 'wrong, as it must be' if fails else 'CONTROL DID NOT FAIL')
    return (not ok)+(not fails), N*(n-2)*k2/((k2-F0)*F0)

if __name__ == '__main__':
    bad = 0; rate = {}
    print('numbers of the four kinds at e = 0, predicted value in brackets')
    for D, p in ((7, 1), (7, 2), (7, 3), (8, 1), (8, 2), (8, 3), (10, 1), (10, 4)): b, rate[D] = case(D, p, 400); bad += b
    print('d(rate of l = 2 on the round solution)/dq in units of the surface gravity, from the formula of the paper:', ', '.join(f'D={D}: {v:.3f}' for D, v in rate.items()))
    print('RESULT block_rates', 'PASSED' if not bad else f'{bad} FAILED'); sys.exit(bad > 0)
