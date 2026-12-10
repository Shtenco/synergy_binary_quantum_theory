#!/usr/bin/env python3
"""All-spin preimage support for the archived V58 anchor witness, without truncation.
Two scopes: V55/V56 factorized endpoint support; conservative unreduced holonomy word support.
Neither claims nonzero amplitudes. New DAG length audit and exact one-row norm bound.
"""
import json,itertools as it,math,functools as ft,collections,sys
from pathlib import Path
from fractions import Fraction as Q
H=Path(__file__).resolve().parent;BASE=Path(sys.argv[1]) if len(sys.argv)>1 else H.parent/'bqg_work59'
cert=json.loads((BASE/'bqg_v58/anchor_exact_certificate.json').read_text());t=tuple(cert['output']);s0=tuple(cert['source']);V=range(16);E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1)));idx={e:i for i,e in enumerate(E)};edge=lambda a,b:idx[tuple(sorted((a,b)))];rootlegs=(1,2,4,8);ne={v:tuple(edge(v,v^(1<<a)) for a in range(4)) for v in V}
assert len(E)==32
sq={q:tuple(int(i in {edge(0,a),edge(a,a^b),edge(a^b,b),edge(b,0)}) for i in range(32)) for q in it.combinations(rootlegs,2) for a,b in [q]}
def add(*cs):return tuple(map(sum,zip(*cs)))
spur={a:tuple(2*int(i==edge(0,a)) for i in range(32)) for a in rootlegs}
@ft.lru_cache(None)
def gd(ss):
 a,b,c,d=ss;lo=max(abs(a-b),abs(c-d));hi=min(a+b,c+d);return max(0,(hi-lo)//2+1) if (a+b-c-d)%2==0 else 0

def gauss(s):return all(gd(tuple(s[i] for i in ne[v])) for v in V)
def pre(counts):
 out=set()
 for c in counts:
  opts=[range(max((x-n)%2,x-n),x+n+1,2) for x,n in zip(t,c)]
  for s in it.product(*opts):
   if gauss(s):out.add(s)
 return out
cs=list(sq.values());fE=set(cs);fB={add(a,b) for a,b in it.combinations_with_replacement(cs,2)}
pE=pre(fE);pB=pre(fB)
old=json.loads((BASE/'bqg_v59/direct_anchor_results.json').read_text());assert sum(max(s)<=2 for s in pE)==old['bounded_rooted']['E'];assert sum(max(s)<=2 for s in pB)==old['bounded_rooted']['B'];assert not pE&pB
# Raw word support, deliberately conservative: E loop + two spur hits; CK adds a pair of outer hits;
# B two CKs and a CV pair, all 24 oriented choices of a,b,c. Adjoint has same hit counts.
ewords={add(c,spur[a]) for q,c in sq.items() for a in rootlegs if a not in q}
bwords={add(x,y,spur[a],spur[b],spur[c]) for x,y in it.product(ewords,repeat=2) for a,b,c in it.permutations(rootlegs,3)}
# Also account for terms with absent conjugations (even pairs omitted): larger hit counts cover them.
rawE=pre(ewords);rawB=pre(bwords);assert pE<=rawE and pB<=rawB
summ=lambda s:{'assignments':len(s),'max_spin2':max(map(max,s)),'max_spin2_histogram':dict(sorted(collections.Counter(map(max,s)).items())),'gauss_dim':sum(math.prod(gd(tuple(x[i] for i in ne[v])) for v in V) for x in s)}
# The longest directed dependency chain is different from shortest reachability.
f=json.loads((BASE/'bqg_v59/next_frontier_results.json').read_text());parents=f['parents'];w=json.loads((BASE/'bqg_v59/peel_direct_results.json').read_text())['witnesses'];depth={};paths={}
for a in w:
 k=a['orbit'];pp=parents[k];assert all(p in depth for p in pp);depth[k]=max([0]+[1+depth[p] for p in pp]);paths[k]=1+sum(paths[p] for p in pp)
# Norm bound for the FULL row using unitary fundamental holonomies. On output t, each
# word has <=18 holonomy hits and <=5 volume factors. Bound each intermediate j by
# (max(t)+18)/2, and V <= sqrt(6 j^3). A safe integer bound V <= ceil_sqrt(6 j^3).
# For E there are 12 orientations with 1/2 * [Y,CV]_+; ||Y||<=2, ||CV||<=2V,
# ||Tr_aux||<=2: E <= 96 V. K <=192 V^2, CK<=384 V^2, CV<=2V,
# L<=24*2*(384 V^2)^2*2V. H <= (2/3)E+(32/9)L.
# The bound is on finite words applied from t, not a globally bounded H.
J=Q(max(t)+18,2);n=6*J**3;vol=math.isqrt(n.numerator//n.denominator);vol+=int(vol*vol<n);assert vol**2>=n
M=Q(2,3)*96*vol+Q(32,9)*24*2*(384*vol**2)**2*2*vol
ell=Q(cert['verified_lower_bound_l2_exact']);ratio=ell/M
res={'scope':'Declared square-spur/V15 symmetric volume candidate. Exact finite preimage support upper bounds, no nonzero B amplitude inference. Raw words do not require spur cancellation.','factorized':{'E_patterns':len(fE),'B_patterns':len(fB),'E':summ(pE),'B':summ(pB),'union':summ(pE|pB)},'raw_words':{'E_patterns':len(ewords),'B_patterns':len(bwords),'E':summ(rawE),'B':summ(rawB),'union':summ(rawE|rawB)},'DAG':{'longest_internal_path_to_anchor':depth['anchor'],'paths_including_length_zero_to_anchor':paths['anchor'],'longest_depth_histogram':dict(sorted(collections.Counter(depth.values()).items()))},'row_bound':{'max_intermediate_spin_upper':str(J),'volume_norm_upper':vol,'row_operator_norm_upper_exact':str(M),'row_operator_norm_upper':float(M),'tail_norm_over_allhalf_lower_exact':str(ratio),'tail_norm_over_allhalf_lower':float(ratio),'tail_weight_lower_for_unit_state_with_allhalf_only_and_other':float(ratio**2/(1+ratio**2))}}
(H/'analytic_frontier_results.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
