// V45 exact integer/Eisenstein verifier. Run node verify_reconnections.mjs
function verify(){
 const assert=(v,m)=>{if(!v)throw Error(m)};
 const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];
 const comb=(a,k)=>k===0?[[]]:a.length<k?[]:comb(a.slice(1),k-1).map(s=>[a[0],...s]).concat(comb(a.slice(1),k));
 const vs=Array.from({length:16},(_,i)=>i),G=[];
 const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
 for(const p of perm([0,1,2,3]))for(let t=0;t<16;t++){
  const q=vs.map(v=>t^p.reduce((s,x,i)=>s|(((v>>i)&1)<<x),0));
  const odd=p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2;
  G.push({q,odd});
 }
 const orbit=s=>[...new Set(G.map(({q,odd})=>q.reduce((n,x,i)=>n|(((s>>i)&1)<<x),0)^(odd?65535:0)))].sort((a,b)=>a-b);
 const O=[1782,6030,1020].map(orbit);assert(O.every(o=>o.length===96),"orbit sizes");
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]], mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1]], nz=a=>a[0]!==0||a[1]!==0;
 const det=(a,b,c)=>add(sub(mul(a[0],sub(mul(b[1],c[2]),mul(b[2],c[1]))),mul(a[1],sub(mul(b[0],c[2]),mul(b[2],c[0])))),mul(a[2],sub(mul(b[0],c[1]),mul(b[1],c[0]))));
 const witness=[],levels=[];
 for(let k=0;k<=4;k++){let count=0;
  for(const S of comb(vs,k))for(let mask=0;mask<(1<<k);mask++){
   const v=O.map(o=>{const n=[0,0,0];for(const s of o){let e=0;for(let j=0;j<k;j++)e-= (mask>>j&1?-1:1)*(s>>S[j]&1?-1:1);n[(e%3+3)%3]++}return [n[0]-n[2],n[1]-n[2]]});count++;
   if(k<=3)assert(!nz(sub(v[0],v[1]))&&!nz(sub(v[0],v[2])),"small reconnection equality");
   let ok=witness.length===0?v.some(nz):witness.length===1?comb([0,1,2],2).some(([i,j])=>nz(sub(mul(witness[0].v[i],v[j]),mul(witness[0].v[j],v[i])))):witness.length===2?nz(det(witness[0].v,witness[1].v,v)):false;
   if(ok)witness.push({S,mask,v});
  }levels.push({k,count,rank:witness.length});
 }
 assert(JSON.stringify(levels.map(x=>x.rank))==="[1,1,1,1,3]","ranks");
 const edges=vs.flatMap(v=>[0,1,2,3].filter(a=>!(v>>a&1)).map(a=>[v,v^(1<<a)]));
 const states=Array.from({length:65536},(_,s)=>s).filter(s=>pc(s)===8),idx=new Map(states.map((s,i)=>[s,i]));
 const adj=states.map(s=>edges.filter(([a,b])=>((s>>a)^(s>>b))&1).map(([a,b])=>idx.get(s^(1<<a)^(1<<b))));
 const I=O.map(o=>o.map(s=>idx.get(s)));
 let Y=I.map(ids=>{let a=new Float64Array(states.length);for(const i of ids)a[i]=1;return a});
 const moments=[];
 for(let k=0;k<=6;k++){let N=I.map(ids=>Y.map(y=>ids.reduce((s,i)=>s+y[i],0)));assert(N.flat().every(Number.isSafeInteger),"integer precision");moments.push(N);
  Y=Y.map(y=>Float64Array.from(adj,a=>a.reduce((s,i)=>s+y[i],0)));
 }
 assert(JSON.stringify(moments[2])==="[[1536,768,768],[768,2304,0],[768,0,2304]]","second moment");
 assert(moments[1].flat().every(x=>x===0),"first moment");
 return {scope:"Kinematic all-half Q4, not physical H or particles",levels,witness,determinant:det(...witness.map(x=>x.v)),moments_B_numerators:moments,moments_denominator:96,shape_centered_second_eigenvalues:[18,54,72]};
}
console.log(JSON.stringify(verify(),null,2));
