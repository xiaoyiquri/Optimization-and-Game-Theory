"""Paired restarts, feedback sweep and directional diagnostics."""
import numpy as np

def sweep(c, rho, seed, T=5000):
    rng = np.random.default_rng(seed)
    h = rng.uniform(.05, .95, (1, 100))
    x, y = 1+h, 1-h
    rho = np.asarray(rho)[:, None]
    mx = my = u = v = 0.
    U = np.zeros((len(rho), 100))
    S, D, count, first, ties, flips = [U.copy() for i in range(6)]
    previous = 0
    n = U.copy()
    for k in range(1, T+1):
        a, b = c*np.sign(x+y), np.sign(x-y)
        mx, my = .25*mx+.75*(a+b), .25*my+.75*(a-b)
        eta = 1/np.sqrt(k)
        p, q = eta*mx+rho*u, eta*my+rho*v
        z = (abs(p)+abs(q))/2
        dx, dy = z*np.sign(p), z*np.sign(q)
        u, v = p-dx, q-dy
        x, y = x-dx, y-dy
        first = np.where((first==0) & (abs(x+y-2)>1e-7), k, first)
        ties += (p*q == 0)
        n += (p*q > 0)
        if k == 100:
            early, n100 = abs(x+y), n.copy()
        if k > T-500:
            S += c*abs(x+y)/500
            D += abs(x-y)/500
            count += (p*q > 0)
            flips += (b*previous < 0)
        previous = b
    return S+D, S, D, count, first, ties, flips, early, n100, n

if __name__ == '__main__':
    grid = np.arange(21)/20
    fine = np.arange(550, 601)/1000
    rows = []
    for seed in [2026, 2027]:
        for c in ([.10, .20, .25, .30] if seed==2026 else [.25]):
            rs = np.union1d(grid, fine) if c==.25 else grid
            data = sweep(c, rs, seed)
            for j, r in enumerate(rs):
                for i in range(100):
                    rows.append([seed,c,r,i]+[v[j,i] for v in data])
    names = 'seed,c,rho,i,J,S,D,n_sum,first,ties,flips,s100,n100,total'
    np.savetxt('runs.csv', rows, delimiter=',', header=names,
               comments='', fmt='%.16g')
