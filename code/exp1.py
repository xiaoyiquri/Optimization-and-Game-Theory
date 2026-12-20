"""Appendix E of arXiv:2605.08980. Run with Python 3.12."""
from decimal import Decimal as D, localcontext
import csv

def sign(z):
    return int(z > 0) - int(z < 0)

def simulate(ef, T=5000):
    beta, c = D('0.9'), D(1)/38
    h = D(2).ln()
    x, y = 1+h, 1-h
    mx = my = ex = ey = sx = sy = H = D(0)
    for t in range(T+1):
        s, d = x+y, x-y
        sx, sy = sx+x, sy+y
        gap = c*abs(s)+abs(d)
        avg = (c*abs(sx+sy)+abs(sx-sy))/(t+1)
        if not ef:
            assert abs(s-2) < D('1e-60')
            assert abs(d-2*(h-H)) < D('1e-60')
            assert sign(d) == (-1)**t and gap >= 2*c
        yield t, x, y, s, d, gap, avg
        if t == T:
            break
        a, b = c*sign(s), sign(d)
        mx = beta*mx+(1-beta)*(a+b)
        my = beta*my+(1-beta)*(a-b)
        if not ef:
            eta = D(1)/(t+1)
            dx, dy = eta*sign(mx), eta*sign(my)
            H += (-1)**t*eta
        else:
            eta = D(1)/D(t+1).sqrt()
            p, q = eta*mx+ex, eta*my+ey
            z = (abs(p)+abs(q))/2
            dx, dy = z*sign(p), z*sign(q)
            ex, ey = p-dx, q-dy
        x, y = x-dx, y-dy

if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 80
        for ef, name in [(False,'Muon'), (True,'EF-Muon')]:
            with open(name+'.csv','w',newline='') as f:
                w = csv.writer(f)
                w.writerow('t x y sum diff gap avg'.split())
                for row in simulate(ef):
                    w.writerow([row[0], *map(float,row[1:])])
            print(name, 'final gap', float(row[5]))
