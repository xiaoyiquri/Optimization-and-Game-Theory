"""All quantities in the tables and figures. Run after exp1.py and exp2.py."""
import csv
import numpy as np
from pathlib import Path

def read(file):
    return np.genfromtxt(file, names=True, delimiter=',', encoding='utf8')

def generate():
    runs=read('runs.csv')
    assert len(runs)==20300 and not runs['ties'].any()
    rows=[]
    for seed,c,rho in sorted(set(zip(runs['seed'],runs['c'],runs['rho']))):
        group=runs[(runs['seed']==seed)&(runs['c']==c)&(runs['rho']==rho)]
        assert len(group)==100
        med=lambda key:np.median(group[key])
        low=lambda bound:np.mean(group['J']<bound)
        rows.append([int(seed),c,rho,*np.quantile(group['J'], [.25,.50,.75]),
                     np.mean(group['first']>0),low(.02),low(.05),low(.1),
                     *[med(k) for k in ['S','D','n_sum','flips','s100','n100','total']]])
    with open('stats.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('seed c rho q25 J q75 left low02 low05 low10 S D n_sum flips s100 n100 total'.split())
        w.writerows(rows)
    for method in ['Muon','EF-Muon']:
        a=read(method+'.csv')
        print(method, a[-1], 'tail mean:', a['gap'][-500:].mean())
    s=read('stats.csv')
    for seed in [2026,2027]:
        for rho in [.55,.570,.572,.575,.578,.58,.583,.584,.60,1.]:
            print(s[(s['seed']==seed)&(s['rho']==rho)&(s['c']==.25)][0])

if __name__=='__main__':
    generate()
