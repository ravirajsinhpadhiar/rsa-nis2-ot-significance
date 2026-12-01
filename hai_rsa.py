#!/usr/bin/env python3
"""Per-episode RSA scoring of the 50 labelled attacks in HAI 21.03 (Sec. VII-B).
Usage:  git clone --depth 1 https://github.com/icsdataset/hai.git
        python3 hai_rsa.py hai/hai-21.03        (needs numpy, pandas)
Parameters: A=4 (boiler/turbine), A=3 (water treatment), max over affected processes;
P = number of simultaneously flagged processes; S=4 for the 9 attacks on P2_AutoSD (safety trip), else 3;
D=1 (constant); C=0; F=min(4,round(O*min(dur_min,10)/10)); O = log10 quartile bucket (1..4) of the
maximum |z| of all sensors of the affected processes (zero-variance sensors skipped) against the
300 s pre-attack baseline."""
import sys, math, numpy as np, pandas as pd
D_DIR = sys.argv[1] if len(sys.argv) > 1 else 'hai-21.03'
W = dict(O=.25, F=.20, D=.15, S=.15, A=.10, P=.10, C=.05)
IDS = [f'A1{i:02d}' for i in range(1,6)]+[f'A2{i:02d}' for i in range(1,21)]+[f'A3{i:02d}' for i in range(1,9)]+[f'A4{i:02d}' for i in range(1,6)]+[f'A5{i:02d}' for i in range(1,13)]
TRIP = {'A105','A211','A212','A304','A306','A308','A405','A505','A507'}   # target P2_AutoSD
rows = []
for i in range(1, 6):
    t = pd.read_csv(f'{D_DIR}/test{i}.csv.gz'); a = t['attack'].values
    st = np.where((a==1)&(np.r_[0,a[:-1]]==0))[0]; en = np.where((a==1)&(np.r_[a[1:],0]==0))[0]
    for s, e in zip(st, en):
        pr = [p for p in (1,2,3) if t[f'attack_P{p}'].iloc[s:e+1].max() > 0]
        cols = [c for c in t.columns if c[0]=='P' and c[1] in '123' and c[2]=='_']
        cols = [c for c in cols if int(c[1]) in pr] or cols
        b = t[cols].iloc[max(0,s-300):s]; mu, sd = b.mean(), b.std()
        z = (t[cols].iloc[s:e+1]-mu).abs()/sd.where(sd>1e-9)
        rows.append(dict(mz=float(np.nanmax(z.values)), dur=(e-s+1)/60, procs=pr))
assert len(rows) == 50
q = np.quantile(np.log10([r['mz'] for r in rows]), [.25,.5,.75])
res = []
for k, r in enumerate(rows):
    O = 1+int(sum(math.log10(r['mz']) > x for x in q))
    F = min(4, int(round(O*min(r['dur'],10)/10)))
    A = max(3 if p==3 else 4 for p in r['procs'])
    v = dict(O=O, F=F, D=1, S=4 if IDS[k] in TRIP else 3, A=A, P=len(r['procs']), C=0)
    rsa = 25*sum(W[x]*v[x] for x in W)
    res.append((rsa, max(O,F,v['D'])>=3, any(x>=2 for x in v.values()), O+F+v['D']>=6, O>=3))
ref = sum(x[1] for x in res)
print('median max|z| %.1f  max %.0f' % (np.median([r['mz'] for r in rows]), max(r['mz'] for r in rows)))
print('reference-significant', ref, '| Any-2', sum(x[2] for x in res), '| Sum-6', sum(x[3] for x in res), '| O-alone', sum(x[4] for x in res))
for T in (35,40,45,50,55):
    n = sum(1 for x in res if x[0]>=T or x[1])
    print(f'T={T}: flagged {n}/50, precision {ref/n:.2f}')
