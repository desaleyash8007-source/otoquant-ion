import json,glob,math
A=['full','full_lru','gate_leak_only','leak_as_depol','pauli_only']; c={}
for f in glob.glob('results-hp/*.jsonl'):
    r=[json.loads(l) for l in open(f) if l.strip()]; ch=[x['chunk'] for x in r]; assert len(ch)==len(set(ch)),f
    n=sum(x['shots'] for x in r); k=sum(x['errors'] for x in r); assert k>=200 or n>=5e7,(f,k,n)
    c[r[0]['d'],r[0]['basis'],r[0]['arm']]=(k,n)
assert len(c)==50
def w(k,n,z=1.96):
    p=k/n; d=1+z*z/n; m=(p+z*z/2/n)/d; h=z*math.sqrt(p*(1-p)/n+z*z/4/n/n)/d; return m-h,m+h
def ratio(a,b):
    (k,n),(l,m)=a,b
    if k<20 or l<20: return 'n/a (under 20 errors)'
    r=k/n/(l/m); s=math.exp(1.96*math.sqrt(1/k+1/l)); return f'{r:.3g} ({r/s:.3g} to {r*s:.3g})'
print('Leakage study main run, judged by PREREG.md. Ratio intervals: 95% log-normal.\n\nd basis arm errors shots p_L Wilson95')
for (d,b,a),(k,n) in sorted(c.items()): lo,hi=w(k,n); print(d,b,a,k,n,f'{k/n:.3g}' if k>=20 else 'upper bound only',f'{lo:.3g} to {hi:.3g}' if k>=20 else f'< {hi:.3g}')
for o in A[4],A[3],A[2],A[1]:
    print('\nfull /',o)
    for b in 'zx': print(' ',b,*[f'd{d}: {ratio(c[d,b,"full"],c[d,b,o])};' for d in (3,5,7,9,11)])
print('\nsuppression p_L(d)/p_L(d+2)')
for a in A:
    for b in 'zx': print(' ',a,b,*[f'{d}->{d+2}: {ratio(c[d,b,a],c[d+2,b,a])};' for d in (3,5,7,9)])
