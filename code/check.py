from summaries import read,np
import csv
r=read('runs.csv')
data={(a['c'],a['rho'],a['i']):a for a in r if a['seed']==2026}
raw=read('reference/original_exp2.csv')
assert len(raw)==8400 and len(r)==20300
errors=[]
for a in raw:
    value=data[a['c'],a['rho'],a['run']]
    assert value['first']==a['first_leave_or_zero']
    errors.append(abs(value['J']-a['tail_gap']))
print('Experiment 2, max absolute J difference:',max(errors))
assert max(errors)<1e-10
with open('reference/original_exp1.csv') as f:
    for row in csv.DictReader(f):
        v=read(row['method']+'.csv')
        assert len(v)==5001
        observed=[v['x'][-1],v['y'][-1],v['gap'][-1],v['avg'][-1],v['gap'][-500:].mean()]
        expected=[float(row[k]) for k in ['x','y','gap','gap_at_average','tail_mean_500']]
        assert np.allclose(observed,expected,atol=1e-12,rtol=0)
print('All checks passed.')
