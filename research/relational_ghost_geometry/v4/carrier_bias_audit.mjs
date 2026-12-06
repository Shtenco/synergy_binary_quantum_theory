// Node.js 18+, no dependencies.
import {readFileSync} from 'node:fs';
function audit(doc){
 const p=doc.walsh_j2_coefficients.map(([a,b])=>a*a+b*b), assert=(x,m)=>{if(!x)throw Error(m)};
 const choose=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r};
 const rows=Array.from({length:6},(_,k)=>({active_nodes:k,dimension:choose(5,k)*4**k,probability:choose(5,k)*p[0]**(5-k)*(1-p[0])**k}));
 const total=rows.reduce((a,b)=>a+b.probability,0);
 assert(Math.abs(total-1)<1e-12,"normalization");
 assert(rows.reduce((a,b)=>a+b.dimension,0)===3125,"dimension");
 // Independently enumerate all 3125 tensor-product coefficients.
 const hist=Array(6).fill(0);let w5=0;for(let i=0;i<3125;i++){let n=i,w=1,k=0;const digits=[];for(let v=0;v<5;v++){let d=n%5;n=Math.floor(n/5);digits.push(d);w*=p[d];if(d)k++}hist[k]+=w;if(digits.slice(1).every(d=>d===0))w5+=w}
 const maxerr=Math.max(...hist.map((x,k)=>Math.abs(x-rows[k].probability)));
 assert(maxerr<1e-12&&Math.abs(w5-p[0]**4)<1e-12,"enumeration");
 const j=2,c=j*(j+1);
 return {scope:"Fixed-spin K5 all-node product probe; no dynamical selection or inter-node entanglement claimed; no inference of physical kernel",single_node_probabilities:p,w5_squared_projection:w5,w21_squared_projection:rows[0].probability+rows[1].probability,excluded_by_w5:1-w5,shells:rows,explicit_enumeration_max_error:maxerr,spectator_K0_mean_flux_gram:[[c,-c,0],[-c,c,0],[0,0,c]],spectator_gram_eigenvalues:[0,c,2*c],spectator_T_squared_expectation:c*c/3,dimensions:{K5_j2:5**5,Q4_jhalf:2**16,Q4_j2:5**16}};
}
const doc=JSON.parse(readFileSync(new URL('../v3/w5_dynamic_selection_results.json',import.meta.url),'utf8'));
console.log(JSON.stringify(audit(doc),null,2));
