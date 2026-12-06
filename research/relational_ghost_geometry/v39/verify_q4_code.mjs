// V39 independent exact verifier. Run node verify_q4_code.mjs
function verify(){
 const perm=a=>a.length===0?[[]]:a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[v,...p]));
 const ps=perm([0,1,2,3]),pairs=["01|23","02|13","03|12"],G=[];let sum=0;const hist={};
 const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
 const norm=a=>a.map(p=>p.sort((x,y)=>x-y).join("")).sort().join("|");
 const cy=p=>{const s=new Set(),ls=[];for(let i=0;i<p.length;i++){if(s.has(i))continue;let k=i,l=0;while(!s.has(k)){s.add(k);l++;k=p[k]}ls.push(l)}return ls};
 for(const p of ps){
  const r=pairs.map(a=>pairs.indexOf(norm(a.split("|").map(z=>[...z].map(x=>p[+x])))));
  const odd=p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>y<x).length,0)%2;
  for(let t=0;t<16;t++){
   const q=Array.from({length:16},(_,v)=>p.reduce((s,a,b)=>s|(((v>>b)&1)<<a),0)^t);
   G.push({q,odd});let h=1;for(const l of cy(q)){let f=0;for(let i=0;i<3;i++){let j=i;for(let k=0;k<l;k++)j=r[j];if(j===i)f++}h*=f-1}sum+=h;hist[h]=(hist[h]||0)+1;
  }
 }
 const act=(x,g)=>g.q.reduce((s,j,i)=>s|(((x>>i)&1)<<j),0)^(g.odd?65535:0);
 const orbit=x=>[...new Set(G.map(g=>act(x,g)))].sort((a,b)=>a-b);
 const all=new Set(Array.from({length:65536},(_,i)=>i).filter(x=>pc(x)===8));let norbit=0;while(all.size){const o=orbit(all.values().next().value);for(const x of o)all.delete(x);norbit++}
 const reps=[1782,6030,1020],os=reps.map(orbit);
 const check=(x,m)=>{if(!x)throw Error(m)};
 check(sum===93312&&norbit===72,"rank or orbit count");check(os.every(o=>o.length===96),"orbit sizes");
 const d=os.map((o,i)=>os.map((p,j)=>Math.min(...o.flatMap(x=>p.map(y=>pc(x^y))))));
 check(d.every((r,i)=>r.every((x,j)=>x===(i===j?0:4))),"support distance");
 function rd(o,S){const mask=S.reduce((s,x)=>s|(1<<x),0),m=1<<S.length,R=new Array(m*m).fill(0),b=new Map();for(const x of o){let t=x&~mask,a=S.reduce((s,y,i)=>s|(((x>>y)&1)<<i),0);if(!b.has(t))b.set(t,[]);b.get(t).push(a)}for(const a of b.values())for(const i of a)for(const j of a)R[i*m+j]++;return R}
 let checks=0;for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)for(let k=j+1;k<16;k++){const rs=os.map(o=>rd(o,[i,j,k]));for(let a=0;a<3;a++)for(let b=a+1;b<3;b++){check(rs[a].every((x,l)=>x===rs[b][l]),"marginal");checks++}}
 const obs=os.map(o=>o.reduce((s,x)=>s+(-1)**pc(x&15),0));
 check(JSON.stringify(obs)==="[0,-64,64]","weight-4 witness");
 return {scope:"Kinematics only. Exact character of four-spin singlet [2,2], graph automorphism projection and qutrit erasure code.",automorphisms:G.length,character_sum:sum,rank:sum/G.length,trace_histogram:hist,balanced_orbits:norbit,representatives:reps,orbit_sizes:os.map(o=>o.length),distance:d,triple_marginal_checks:checks,weight4_Y_square_diagonal_numerators:obs,denominator:96,code_distance:4,physical_kernel:"OPEN",spectral_particles:"OPEN"};
}
console.log(JSON.stringify(verify(),null,2));
