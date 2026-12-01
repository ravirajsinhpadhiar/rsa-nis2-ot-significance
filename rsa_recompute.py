#!/usr/bin/env python3
"""Recompute every scenario-level number in the RSA paper. Run: python3 rsa_recompute.py"""
import itertools, math, json
import numpy as np
W = dict(O=.25, F=.20, D=.15, S=.15, A=.10, P=.10, C=.05)
VARS = ["A","O","F","S","P","D","C"]
# scenario table (A O F S P D C)
SC = {
 "S1":(1,0,0,0,0,0,0),"S2":(2,1,0,1,0,0,0),"S3":(3,1,1,0,1,1,0),"S4":(2,2,1,1,0,1,0),
 "S5":(2,1,1,0,0,3,0),"S6":(3,2,2,1,2,2,1),"S7":(4,3,3,1,2,2,0),"S8":(4,4,3,2,3,1,0),
 "S9":(4,3,2,4,1,1,0),"S10":(4,3,3,1,3,2,3)}
def rsa(v, w=W):
    d = dict(zip(VARS, v)); return 25*sum(w[k]*d[k] for k in w)
def ref(v):  d=dict(zip(VARS,v)); return max(d["O"],d["F"],d["D"])>=3
def hyb(v,T=45,w=W): d=dict(zip(VARS,v)); return rsa(v,w)>=T or max(d["O"],d["F"],d["D"])>=3
def any2(v): return max(v)>=2
def sum6(v): d=dict(zip(VARS,v)); return d["O"]+d["F"]+d["D"]>=6
def oalone(v): d=dict(zip(VARS,v)); return d["O"]>=3
def wil(k,n,z=1.96):
    p=k/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den; return c-h,c+h
out={}
print("ID  RSA   ref hyb")
for k,v in SC.items(): print(f"{k:4}{rsa(v):6.2f}  {int(ref(v))}   {int(hyb(v))}")
R=[ref(v) for v in SC.values()]
for name,f in [("hybrid",hyb),("any2",any2),("sum6",sum6),("O-alone",oalone)]:
    P=[f(v) for v in SC.values()]; agree=sum(a==b for a,b in zip(P,R))
    fl=sum(P); tp=sum(a and b for a,b in zip(P,R)); fn=sum((not a) and b for a,b in zip(P,R)); fp=sum(a and not b for a,b in zip(P,R))
    print(f"{name:8} agree {agree}/10 flagged {fl} TP {tp} FP {fp} FN {fn} precision {tp/fl if fl else float('nan'):.3f}")
print("reference-significant:",sum(R))
lo,hi=wil(5,6); print(f"Wilson 95% for 5/6: {lo:.3f}-{hi:.3f}")
print("\nThreshold sensitivity (scenarios)")
for T in (35,40,45,50,55):
    P=[hyb(v,T) for v in SC.values()]; tp=sum(a and b for a,b in zip(P,R)); print(T,f"{sum(P)}/10 flagged, precision {tp/sum(P):.2f}")
# weight sensitivity
alts = {
 "uniform (1/7 each)": {k:1/7 for k in W},
 "O,F,D halved, rest scaled up": {"O":.125,"F":.10,"D":.075,"S":.25,"A":.175,"P":.175,"C":.10},
 "safety-heavy (S=.30)": {"O":.20,"F":.15,"D":.10,"S":.30,"A":.10,"P":.10,"C":.05},
 "asset/propagation-heavy": {"O":.15,"F":.10,"D":.10,"S":.10,"A":.25,"P":.25,"C":.05},
 "O-dominant (O=.50)": {"O":.50,"F":.10,"D":.10,"S":.10,"A":.10,"P":.05,"C":.05},
}
base=[hyb(v) for v in SC.values()]
print("\nWeight sensitivity (hybrid rule, T=45)")
for n,w in alts.items():
    assert abs(sum(w.values())-1)<1e-9, n
    P=[hyb(v,45,w) for v in SC.values()]; flips=[k for k,(a,b) in zip(SC,zip(P,base)) if a!=b]
    tp=sum(a and b for a,b in zip(P,R)); print(f"{n:32} flips {len(flips)} {flips} flagged {sum(P)} precision {tp/sum(P):.2f}")
rng=np.random.default_rng(2026); flips_n=[]; prec=[]; flagged=[]
for _ in range(10000):
    x=rng.dirichlet(np.ones(7)); w=dict(zip(W.keys(),x))
    P=[hyb(v,45,w) for v in SC.values()]; flips_n.append(sum(a!=b for a,b in zip(P,base)))
    tp=sum(a and b for a,b in zip(P,R)); prec.append(tp/sum(P)); flagged.append(sum(P))
flips_n=np.array(flips_n); prec=np.array(prec)
print(f"\n10000 Dirichlet(1) weight draws: scenarios changed vs baseline: mean {flips_n.mean():.2f}, max {flips_n.max()}, share with >=1 change {np.mean(flips_n>0):.3f}")
print(f"precision min {prec.min():.2f} median {np.median(prec):.2f} max {prec.max():.2f}; false negatives always 0: {all(sum((not a) and b for a,b in zip([hyb(v,45,dict(zip(W.keys(),rng.dirichlet(np.ones(7))))) for v in SC.values()],R))==0 for _ in range(200))}")
# Poland CHP retrospective
def pol(A,O,F,S,P,D,C): return rsa((A,O,F,S,P,D,C))
print("\nPoland CHP: potential O=3, C=0:", pol(4,3,1,1,2,0,0), " C=4 variant:", pol(4,3,1,1,2,0,4), " realised-only O=0 (C=0):", pol(4,0,1,1,2,0,0))
# worked example S6 manufacturing case study (A3 O3 F2 S1 P2 D2 C0)
print("Case study:", pol(3,3,2,1,2,2,0))
