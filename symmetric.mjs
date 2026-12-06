// Rotations/reflections of cubies and their signed move action.
import {Cube} from './cube.mjs';
import {perm} from './corners.mjs';
import {nextTurns} from './twophase.mjs';

const faces=[[0,1,0],[1,0,0],[0,0,1],[0,-1,0],[-1,0,0],[0,0,-1]];
const colorsC=['URF','UFL','ULB','UBR','DFR','DLF','DBL','DRB'];
const colorsE=['UR','UF','UL','UB','DR','DF','DL','DB','FR','FL','BL','BR'];
const orders=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const names='URFDLB';
const symC=[],symE=[],symMoves=[],invMoves=[];
for(let j=0;j<6;j++) for(let mask=0;mask<8;mask++){
  const order=orders[j], signs=order.map((_,i)=>mask>>i&1?-1:1);
  const reflected=(j===1||j===2||j===5)!==(signs[0]*signs[1]*signs[2]===-1);
  const rot=faces.map(a=>order.map((k,i)=>a[k]*signs[i])).map(a=>faces.findIndex(b=>a.every((x,i)=>x===b[i])));
  const sub=s=>[...s].map(ch=>names[rot[names.indexOf(ch)]]).join('');
  symC.push(colorsC.map(sub).map(s=>colorsC.findIndex(t=>[...s].every(ch=>t.includes(ch)))));
  symE.push(colorsE.map(sub).map(s=>{
    let i=colorsE.indexOf(s);
    return i>=0?i*2:colorsE.indexOf(s[1]+s[0])*2+1;
  }));
  const ms=Int8Array.from({length:18},(_,m)=>rot[m/3|0]*3+(reflected?2-m%3:m%3));
  symMoves.push(ms);invMoves.push(Int8Array.from(ms.map((_,m)=>ms.indexOf(m))));
}
export {symMoves,invMoves,symE,symC};
export const pieceOrder = [0,1,8,6,7,10,2,3,4,5,9,11];
export const inverseTurn=m=>m+2-2*(m%3);
const mix=h=>{
  h=Math.imul(h^(h>>>16),0x7feb352d);
  h=Math.imul(h^(h>>>15),0x846ca68b);
  return (h^(h>>>16))>>>0;
};
const pieceValue=Array.from({length:12*32},(_,i)=>mix(0x8b13a1d7+i));

export function buildSymmetry(){
  const reps = new Uint16Array(40320), begin=new Uint32Array(40321);
  const p = new Uint8Array(8), q = new Uint8Array(8);
  const fac = [1,1,2,6,24,120,720,5040];
  const transform = [];
  for(let i=0;i<40320;i++){
    begin[i]=transform.length;
    let r=i, a=255;
    for(let j=0;j<8;j++){
      let n=(r/fac[7-j])|0; r%=fac[7-j];
      let b=a; while(n--) b&=b-1;
      const x=b&-b; p[j]=31-Math.clz32(x); a^=x;
    }
    let best=40320;
    for(let s=0;s<48;s++){
      const t=symC[s];
      for(let j=0;j<8;j++) q[t[j]]=t[p[j]];
      const k=perm(q);
      if(k<best){transform.length=begin[i];best=k;}
      if(k===best) transform.push(s);
    }
    reps[i]=best;
  }
  begin[40320]=transform.length;
  const sym=Uint8Array.from(transform);
  const edgeHash=new Uint32Array(48*4*32768), t=new Uint32Array(3*32);
  for(let s=0;s<48;s++){
    const e=symE[s];
    for(let g=0;g<4;g++){
      for(let k=0;k<3;k++) for(let x=0;x<24;x++){
        const p=(e[pieceOrder[g*3+k]]>>1), o=e[pieceOrder[g*3+k]]&1;
        t[k*32+x]=pieceValue[p*32+(e[x>>1]^(x&1)^o)];
      }
      const base=(s*4+g)*32768;
      for(let i=0;i<32768;i++)edgeHash[base+i]=t[i&31]^t[32+(i>>5&31)]^t[64+(i>>10)];
    }
  }
  function canonical(p,a,b,c,d){
    const end=begin[p+1];
    let min=0xffffffff, which=0;
    for(let i=begin[p];i<end;i++){
      const s=sym[i], x=s*131072;
      const h=(edgeHash[x+a]^edgeHash[x+32768+b]^edgeHash[x+65536+c]^edgeHash[x+98304+d])>>>0;
      if(h<min){min=h;which=s;}
    }
    return mix(min ^ Math.imul(0x9e3779b9,reps[p]))*64+which;
  }
  return canonical;
}

export function edgeCoordinates(c){
  const a=new Uint16Array(4);
  for(let p=0;p<12;p++){
    const k=pieceOrder.indexOf(c.ep[p]);
    a[k/3|0] |= ((p*2+c.eo[p])<<((k%3)*5));
  }
  return a;
}
export function buildEdgeMoves(){
  const moves=new Uint16Array(32768*18);
  const remap=new Uint8Array(32);
  for(let m=0;m<18;m++){
    const c=new Cube().turn(m);
    for(let to=0;to<12;to++){
      const fr=c.ep[to], toCoord=to*2+c.eo[to];
      remap[fr*2]=toCoord;
      remap[fr*2+1]=toCoord^1;
    }
    for(let i=0;i<32768;i++) moves[i*18+m]=remap[i&31]+(remap[i>>5&31]<<5)+(remap[i>>10]<<10);
  }
  return moves;
}
export function enumeration(start = [...Array(48).keys()], first = nextTurns[6]){
  const cache=new Map();
  // A trivial prefix stabilizer leaves only the normal face restrictions.
  for(let l=0;l<6;l++)cache.set(l+':0',[]);
  for(let l=0;l<6;l++)for(const m of nextTurns[l])cache.get(l+':0').push(m,cache.get((m/3|0)+':0'));
  // Cache before traversing; some non-trivial stabilizers can persist
  // across opposite-face turns and lead back to the same pair.
  function graph(last,ss){
    const k=last+':'+ss.join(',');
    if(cache.has(k))return cache.get(k);
    const r=[]; cache.set(k,r);
    const candidates=last===6?first:nextTurns[last];
    for(const m of candidates){
      if(ss.some(s=>symMoves[s][m]<m && candidates.includes(symMoves[s][m])))continue;
      r.push(m,graph(m/3|0,ss.filter(s=>symMoves[s][m]===m)));
    }
    return r;
  }
  return graph(6,start);
}
