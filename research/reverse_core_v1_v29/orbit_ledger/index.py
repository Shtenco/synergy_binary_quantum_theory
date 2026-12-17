from check import *
rev={u:i for i,t in enumerate(reps) for u in images(t)}
assert len(rev)==len(front)==1955
indices=[]
for op in ops:
    outside=tuple(k for k in range(32) if k not in dict(op))
    idx=co.defaultdict(list)
    for t in front:idx[bytes(t[k] for k in outside)].append(t)
    indices.append((op,outside,idx))
def hits(s):
    for v in V:
        x=translate(s,v)
        for op,outside,idx in indices:
            for t in idx.get(bytes(x[k] for k in outside),()):
                if all(t[k]-x[k] in ds for k,ds in op):
                    yield rev[t],v,t
order={st['row']:k for k,st in enumerate(plan['stages'],1)}
assert set(order)==set(rows) and not set(order)&set(plan['protected'])
owners={}
edges=co.Counter()
for st in plan['stages']:
    i=st['row']
    for word,q in st['sources']:
        s=f.parse(word)
        orbit={u for v in V for u in images(translate(s,v))}
        c=min(orbit)
        assert owners.setdefault(c,i)==i
        h=set(hits(s))
        assert {(j,v,t) for j,v,t in h if j in plan['protected'] or order.get(j,999)<=order[i]}=={(i,0,reps[i])}
for c,i in owners.items():
    for j,v,t in set(hits(c)):
        if j in order and i!=j:edges[i,j]+=character(c,False)['orbit']
assert len(owners)==219 and len(edges)==682 and sum(edges.values())==395040
assert sum(character(c,False)['orbit'] for c in owners)==77088
print('# Q4 · 118 орбит\n')
print('ID с нуля. Этапы с единицы по protected82. d — размерность выходного знакового сектора со стабилизатором корня. Для проверенных этапов λ — нижняя граница локального взвешенного Грама, округлённая вниз. Прочерки означают отсутствие в этом пересчёте. Статус совместного покрытия взят из VIII, closure82 и cluster21_protected.\n')
print('|ID|Представитель|d|Этап|E|λ|Покрытие|\n|---:|---|---:|---:|---:|---:|---|')
pending={6,7,18,21,37,41,46,47,48,49,57,69,80,81,96,97,98}
tot=closed=verified=0
for i,t in enumerate(reps):
    d=character(t,True)['dim']
    tot+=d
    if i not in pending:closed+=d
    status='232' if i==21 else 'открыто' if i in pending else 'полное'
    k=order.get(i)
    lower='—'
    if k:
        verified+=d
        n,b,e=gram(plan['stages'][k-1])
        lower=str(int(b*10**18))+'e-18'
    print('|%d|%s|%d|%s|%s|%s|%s|'%(i,f.key(t),d,k or '—',len(rows[i][3]) if k else '—',lower,status))
print('\nИтого',tot,'совместно по отчётам',closed+232,'из них в плане 94',verified)
assert (tot,closed,verified)==(497800,398984,394404)
print('\nПотенциальные связи с №84 в плане. Число инцидентностей после переносов.\n')
for (i,j),v in sorted(edges.items()):
    if 84 in (i,j):print('-',i,'→',j,'·',v)
depth={}
for i in order:
    depth[i]=max([depth[j]+1 for j,k in edges if k==i]+[0])
assert max(depth.values())==22
assert sum(f.dim(c)*character(c,False)['orbit'] for c in owners)==384270336
assert sum(character(c,False)['dim'] for c in owners)==1003232
assert sum(f.dim(reps[i])*character(reps[i],True)['orbit'] for i in order)==150790144
assert all(c!=(1,)*32 for c in owners)
# Blockwise scalar comparison. Every off-diagonal compression has norm <= M.
M=60*10**9*19**8
cost={}
for st in plan['stages']:
    i=st['row']
    b=gram(st)[1]
    beta=math.isqrt(b.denominator//b.numerator)+1
    cost[i]=beta*(1+M*sum(cost[j] for j,k in edges if k==i))
print('\nПри M =',M,'оценка нормы правого обратного на этих 94 орбитах меньше 10^'+str(len(str(sum(cost.values()))))+'.')
