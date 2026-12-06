// Corner distances under all turns, quotiented by the 16 symmetries
// preserving the U/D axis (square dihedral group and U/D exchange).
import { Cube } from './cube.mjs';
const coords = [[1,1,1],[-1,1,1],[-1,1,-1],[1,1,-1],[1,-1,1],[-1,-1,1],[-1,-1,-1],[1,-1,-1]];
const sym = [], mirror = [];
for(let swap=0;swap<2;swap++) for(let x=1;x>=-1;x-=2) for(let z=1;z>=-1;z-=2) for(let y=1;y>=-1;y-=2){
  sym.push(coords.map(([a,b,c]) => coords.findIndex(([p,q,r]) => p===x*(swap?c:a) && q===y*b && r===z*(swap?a:c))));
  mirror.push(x*y*z*(swap?-1:1)<0);
}
const fact = [1,1,2,6,24,120,720,5040];
export function perm(cp){
  let v=0, mask=0;
  for(let i=0;i<7;i++){
    const x=cp[i];
    let occupied=mask & ((1<<x)-1);
    occupied=occupied-((occupied>>1)&85);
    occupied=(occupied&51)+((occupied>>2)&51);
    occupied=(occupied+(occupied>>4))&15;
    v += (x-occupied)*fact[7-i];
    mask |= 1<<x;
  }
  return v;
}
const decode = (v,p) => {
  let a=255;
  for(let i=0;i<8;i++){
    const n=(v/fact[7-i])|0; v%=fact[7-i];
    let b=a;
    for(let j=0;j<n;j++) b &= b-1;
    const bit=b&-b;
    p[i]=31-Math.clz32(bit);
    a^=bit;
  }
};
export function cornerPDB(twistMoves){
  const turns=Array.from({length:18},(_,m)=>new Cube().turn(m).cp);
  const transition = new Uint16Array(40320*18);
  const reduced = new Uint16Array(40320), transform = new Uint8Array(40320);
  const p=new Uint8Array(8), q=new Uint8Array(8);
  let classes=0;
  for(let i=0;i<40320;i++){
    decode(i,p);
    for(let m=0;m<18;m++){
      for(let j=0;j<8;j++) q[j]=p[turns[m][j]];
      transition[i*18+m]=perm(q);
    }
    let best=i, k=0;
    for(let s=0;s<16;s++){
      const t=sym[s];
      for(let j=0;j<8;j++) q[t[j]]=t[p[j]];
      const cand=perm(q);
      if(cand<best){best=cand;k=s;}
    }
    reduced[i]=best===i?classes++:reduced[best];
    transform[i]=k;
  }
  const twistSym=new Uint16Array(2187*16);
  for(let i=0;i<2187;i++){
    let idx=i, tot=0;
    for(let j=6;j>=0;j--){tot+=p[j]=idx%3;idx=(idx/3)|0;}
    p[7]=(3-tot%3)%3;
    for(let s=0;s<16;s++){
      for(let j=0;j<8;j++) q[sym[s][j]]=mirror[s]?(3-p[j])%3:p[j];
      let t=0;
      for(let j=0;j<7;j++) t=t*3+q[j];
      twistSym[i*16+s]=t;
    }
  }
  const reps=new Uint16Array(classes);
  for(let i=40319;i>=0;i--) reps[reduced[i]]=i;
  const map = new Uint32Array(classes*18), syms = new Uint8Array(classes*18);
  for(let p=0;p<classes;p++) for(let m=0;m<18;m++){
    const a=transition[reps[p]*18+m], i=p*18+m;
    map[i]=reduced[a]*2187;
    syms[i]=transform[a];
  }
  const dist=new Uint8Array(classes*2187).fill(255);
  const queue=new Uint32Array(dist.length);
  let end=1;
  dist[0]=0;
  for(let at=0;at<end;at++){
    const i=queue[at], pi=(i/2187|0)*18, ti=(i%2187)*18;
    const d=dist[i]+1;
    for(let m=0;m<18;m++){
      const j=map[pi+m]+twistSym[16*twistMoves[ti+m]+syms[pi+m]];
      if(dist[j]===255){dist[j]=d;queue[end++]=j;}
    }
  }
  // States with nontrivial stabilizers can have equivalent encodings.
  // BFS from the solved position in this encoding has a path to each
  // reachable class, and every unvisited equivalent entry gets the
  // minimum over its stabilizer orbit below.
  const stabilizers=Array.from({length:classes},()=>[]);
  for(let c=0;c<classes;c++){
    decode(reps[c],p);
    for(let s=1;s<16;s++){
      const t=sym[s];
      for(let j=0;j<8;j++) q[t[j]]=t[p[j]];
      if(perm(q)===reps[c]) stabilizers[c].push(s);
    }
    for(let t=0;t<2187;t++){
      let d=dist[c*2187+t];
      for(const s of stabilizers[c]) d=Math.min(d,dist[c*2187+twistSym[t*16+s]]);
      dist[c*2187+t]=d;
    }
  }
  const base = new Uint32Array(40320);
  for(let i=0;i<40320;i++) base[i]=reduced[i]*2187;
  return {transition, dist, base, transform, twistSym};
}

export { sym as axisCornerSymmetry };
