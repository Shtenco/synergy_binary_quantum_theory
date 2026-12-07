// V41 exact necessary vacuum support and S4 character audit. No KKV amplitude computed here.
function verify(){
 const vs=Array.from({length:16},(_,i)=>i), A=[0,1,2,3], perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]], ps=perms(A);
 const pairs=a=>a.flatMap((x,i)=>a.slice(i+1).map(y=>[x,y]));
 const edges=vs.flatMap(v=>A.filter(a=>!(v>>a&1)).map(a=>[v,v^(1<<a)])).sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
 const ix=(a,b)=>edges.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)), sq=pairs(A), se=sq.map(([i,j])=>{const a=1<<i,b=1<<j;return [[0,a],[a,a^b],[a^b,b],[b,0]].map(([x,y])=>ix(x,y))}), sp=A.map(i=>ix(0,1<<i));
 const loc=(s,v)=>A.map(a=>s[ix(v,v^(1<<a))]), dim=q=>{let n=0;for(let k=Math.abs(q[0]-q[1]);k<=q[0]+q[1];k+=2)if(k>=Math.abs(q[2]-q[3])&&k<=q[2]+q[3]&&(k-q[2]-q[3])%2===0)n++;return n}, gd=s=>vs.reduce((d,v)=>d*dim(loc(s,v)),1);
 function possible(qs){const h=edges.map((_,i)=>qs.reduce((n,q)=>n+se[q].includes(i),0)),s=Array(32).fill(0), out=new Set();function rec(i){if(i===32){if(gd(s))out.add(s.join(""));return}for(let k=h[i]%2;k<=h[i]+(sp.includes(i)?10:0);k+=2){s[i]=k;rec(i+1)}}rec(0);return out}
 const one=new Set(), groups={same:new Set(),edge:new Set(),vertex:new Set()};
 for(let i=0;i<6;i++){for(const s of possible([i]))one.add(s);for(let j=i;j<6;j++)for(const s of possible([i,j]))groups[i===j?"same":sq[i].some(x=>sq[j].includes(x))?"edge":"vertex"].add(s)}
 // Final Gauss conditions imply every surviving doubled spin is <=2. Use strings as keys only after this check.
 const all=new Set(Object.values(groups).flatMap(x=>[...x]));
 const pV=(v,p)=>p.reduce((r,a,i)=>r|(((v>>i)&1)<<a),0), sg=p=>p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>x>y).length,0)%2?-1:1;
 const cycles=p=>{let seen=new Set(),out=[];for(let v of vs){if(seen.has(v))continue;let c=[],w=v;while(!seen.has(w)){seen.add(w);c.push(w);w=pV(w,p)}out.push(c)}return out};
 const pow=(p,n)=>{let q=A.slice();while(n--)q=q.map(i=>p[i]);return q};
 const match=["01|23","02|13","03|12"], mp=(p,z)=>z.split("|").map(a=>[...a].map(i=>p[+i]).sort().join("")).sort().join("|");
 function lt(q,p){if(!q.every((x,i)=>x===q[p[i]]))throw Error("local spins not preserved");let a=A.filter(i=>q[i]);if(a.length===0)return 1;if(a.length===2)return p[a[0]]===a[1]?(-1)**q[a[0]]:1;if(a.length===3){if(a.map(i=>q[i]).sort().join("")!=="112")throw Error("unexpected trivalent");return 1}if(q.join("")!=="1111")throw Error("unexpected four-valent");return match.filter(z=>mp(p,z)===z).length-1}
 function tr(st,p){let sum=0;for(const k of st){if(k.length!==32)throw Error("unexpected spin >9");const s=[...k].map(Number);if(!edges.every(([v,w],i)=>s[i]===s[ix(pV(v,p),pV(w,p))]))continue;sum+=cycles(p).reduce((r,c)=>r*lt(loc(s,c[0]),pow(p,c.length)),1)}return sum}
 function summary(st){let t=ps.map(p=>tr(st,p));return {blocks:st.size,dimension:[...st].reduce((n,s)=>n+gd([...s].map(Number)),0),sign_multiplicity:t.reduce((n,x,i)=>n+x*sg(ps[i]),0)/24,trivial_multiplicity:t.reduce((a,b)=>a+b,0)/24}}
 const result={one:summary(one),two:summary(all),by_type:Object.fromEntries(Object.entries(groups).map(([k,v])=>[k,summary(v)]))};
 if(result.one.blocks!==6||result.one.sign_multiplicity!==0||result.two.blocks!==34||result.two.dimension!==37||result.two.sign_multiplicity!==1)throw Error(JSON.stringify(result));return result
}
console.log(JSON.stringify(verify(),null,2));
