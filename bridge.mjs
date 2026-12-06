// Three-piece exact split A · C · D: both end pieces may use all 18
// turns, while the interior C stays in the two-phase subgroup H.
// x = cube · A can take such a suffix precisely when H·x^-1 = H·D.
// The coset dictionary counts exact coordinates, never approximate keys.
import {Cube} from './cube.mjs';
import {nextTurns,phaseTables as T,phaseSliceMasks,phase2CornerLower,solveCenter} from './twophase.mjs';
import {perm,axisCornerSymmetry} from './corners.mjs';
import {enumeration,symMoves,invMoves,symC} from './symmetric.mjs';

const SIDE=new Uint8Array([3,5,6,8,12,14,15,17]);
// A trailing H turn of A belongs in the middle H segment instead.
const endTurns=nextTurns.map(next=>next.filter(m=>SIDE.includes(m)));

const axes=axisCornerSymmetry.map(a=>symC.findIndex(b=>a.every((x,i)=>x===b[i])));
const compose=new Uint8Array(16*16);
for(let a=0;a<16;a++) for(let b=0;b<16;b++){
  const u=symMoves[axes[a]],v=symMoves[axes[b]];
  compose[a*16+b]=axes.findIndex(k=>symMoves[k].every((m,i)=>m===v[u[i]]));
}
function qkey(a,b,c,joint){
  const r=joint.reduce[(c<<11)+b], c0=r>>>4, s=r&15, ts=joint.twistSym;
  const t=ts[(a<<4)+s];
  let best=t, which=s, bits=joint.stabilizer[c0];
  while(bits){
    const bit=bits&-bits,z=31-Math.clz32(bit);
    const cand=ts[(t<<4)+z];
    if(cand<best){best=cand;which=compose[(s<<4)+z];}
    bits^=bit;
  }
  return (c0*2187+best+1)*16+which;
}
const starts = Array.from(SIDE);
const base15 = [1,15,225,3375,50625,759375,11390625,170859375,2562890625];
const bias = base15.map(n=>8*(n-1)/14+1);
const encBuf=new Uint8Array(8);
function encode(path,length,s){
  if(!length)return 0xffffffff;
  const mv=symMoves[axes[s]];
  for(let i=0;i<length;i++){
    const m=mv[path[i]], prev=encBuf[i-1];
    if(i && (i>1 || starts.includes(m)) && (prev/3|0)===(m/3|0)+3){encBuf[i-1]=m;encBuf[i]=prev;}
    else encBuf[i]=m;
  }
  let m=encBuf[0], code=starts.indexOf(m), last=m/3|0;
  for(let i=1;i<length;i++){
    m=encBuf[i];
    const f=m/3|0;
    code=code*15+m-(f>last?3:0);
    last=f;
  }
  return code+bias[length-1];
}
function decodeTail(code, s, out){
  if(code===0xffffffff)return 0;
  let n=7;
  while(code<bias[n])n--;
  code-=bias[n];
  for(let j=n;j>=1;j--){out[j]=code%15;code=(code/15)|0;}
  const inv=invMoves[axes[s]];
  let m=starts[code], last=m/3|0;
  out[0]=inv[m];
  for(let i=1;i<=n;i++){
    m=out[i];
    if((m/3|0)>=last)m+=3;
    last=m/3|0;out[i]=inv[m];
  }
  return n+1;
}
const pop=x=>{
  x=x-((x>>>1)&0x55555555);
  x=(x&0x33333333)+((x>>>2)&0x33333333);
  return (Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24);
};
const packCorners=(a,m)=>{
  let y=0;
  for(let p=0;p<8;p++) y|=((3-m.co[p])%3)<<(4*a[m.cp[p]]);
  return y;
};
const decode=(v,p)=>{
  const fact=[1,1,2,6,24,120,720,5040];let a=255;
  for(let i=0;i<8;i++){
    const n=(v/fact[7-i])|0;v%=fact[7-i];
    let b=a;for(let j=0;j<n;j++)b&=b-1;
    const z=b&-b;p[i]=31-Math.clz32(z);a^=z;
  }
};
const oriIndex=new Uint16Array(65536);
for(let k=0;k<oriIndex.length;k++){
  let c=0;
  for(let j=0;j<7;j++)c=3*c+(k>>(2*j)&3);
  oriIndex[k]=c;
}
function oriCompress(t){
  t&=0x33333333;
  t=(t|(t>>>2))&0x0f0f0f0f;
  t=(t|(t>>>4))&0x00ff00ff;
  return (t|(t>>>8))&65535;
}
const cornerChange=Int8Array.from({length:18},(_,m)=>SIDE.includes(m)?1:0);
const flipChange=Int8Array.from({length:18},(_,m)=>cornerChange[m]&&((m/3|0)%3===2)?1:0);
function cornerState(c){
  let z=0;
  for(let i=0;i<8;i++)z|=((3-c.co[i])%3)<<(c.cp[i]*4);
  return z;
}
const edgeCoords=c=>{
  const a=new Uint16Array(4);
  for(let i=0;i<12;i++){const p=c.ep[i];a[p/3|0]|=i<<((p%3)*4);}
  return a;
};
let occupied,rank,paths,alts,third,cp,delta,edge,slIndex,cpPacked,cpDistance;
function packedIndex(k){
  const word=k>>>5,bits=occupied[word], mask=1<<(k&31);
  if(!(bits&mask))return -1;
  return rank[word]+pop(bits&(mask-1));
}
export function initBridge(depth){
  const joint=T.joint, n=joint.dist.length*2;
  occupied=new Uint32Array((n+31)>>>5);
  rank=new Uint32Array(occupied.length);
  let count=0;
  for(let word=0;word<occupied.length;word++){
    rank[word]=count;
    let bit=0;
    const off=word<<4;
    for(let j=0;j<16;j++){
      const d=joint.dist[off+j];
      if(d===255||d===undefined)continue;
      if((d&15)<=depth)bit|=1<<(j*2);
      if((d>>>4)<=depth)bit|=2<<(j*2);
    }
    occupied[word]=bit;
    count+=pop(bit);
  }
  paths=new Uint32Array(count);
  alts=new Uint32Array(count);
  third=new Uint32Array(count);
  const tw=T.twist,fl=T.flip,sl=T.slice,tpath=new Uint8Array(8);
  function fill(a,b,c,left,at,next){
    if(!left){
      const packed=qkey(a,b,c,joint), i=packedIndex((packed>>>4)-1);
      if(i<0||third[i])return;
      const path=encode(tpath,at,packed&15);
      if(!paths[i])paths[i]=path;
      else if(paths[i]!==path){
        if(!alts[i])alts[i]=path;
        else if(alts[i]!==path)third[i]=path;
      }
      return;
    }
    const ta=a*18,fa=b*18,sa=c*18;
    for(let j=0;j<next.length;j+=2){
      const m=next[j];
      tpath[at]=m;
      fill(tw[ta+m],fl[fa+m],sl[sa+m],left-1,at+1,next[j+1]);
    }
  }
  const graph=enumeration(axes,SIDE);
  for(let d=0;d<=depth;d++)fill(0,0,0,d,0,graph);
  const basic=Array.from({length:18},(_,m)=>new Cube().turn(m));
  cp=new Uint16Array(40320*18);delta=new Int32Array(cp.length);
  const a=new Uint8Array(8),b=new Uint8Array(8);
  cpPacked=new Uint32Array(40320);cpDistance=new Uint8Array(1<<24);
  const sample=new Cube();

  for(let p=0;p<40320;p++){
    decode(p,a);
    let packed=0;
    for(let j=0;j<8;j++){packed|=a[j]<<(3*j);sample.cp[j]=a[j];}
    cpPacked[p]=packed;cpDistance[packed]=phase2CornerLower(sample);

    for(let m=0;m<18;m++){
      const o=basic[m];
      for(let j=0;j<8;j++)b[j]=a[o.cp[j]];
      const i=p*18+m;
      cp[i]=perm(b);delta[i]=packCorners(a,o);
    }
  }
  edge=new Uint32Array(4096*18);
  const eqMask=new Uint8Array(4096);
  for(let i=0;i<4096;i++)eqMask[i]=((i&8)>>3)|((i&128)>>6)|((i&2048)>>9);
  const remap=new Uint8Array(12), bit=new Uint8Array(12);
  for(let m=0;m<18;m++){
    const e=basic[m];
    for(let j=0;j<12;j++){remap[e.ep[j]]=j;bit[e.ep[j]]=e.eo[j];}
    for(let i=0;i<4096;i++){
      const p=i&15,q=(i>>4)&15,r=i>>8;
      const next=remap[p]+(remap[q]<<4)+(remap[r]<<8);
      edge[i*18+m]=next|(eqMask[next]<<12)|(bit[p]<<17)|(bit[q]<<16)|(bit[r]<<15);
    }
  }
  slIndex=new Uint16Array(4096);
  phaseSliceMasks().forEach((m,i)=>{slIndex[m]=i;});
}
const treeSizes=[new Uint32Array(7).fill(1)];
for(let l=1;l<=7;l++){
  const prev=treeSizes[l-1], cur=new Uint32Array(7);
  for(let f=0;f<7;f++){
    let n=1;
    for(const m of (l===1?endTurns[f]:nextTurns[f]))n+=prev[m/3|0];
    cur[f]=n;
  }
  treeSizes.push(cur);
}
export function bridge(cube,best,maxA,nodes,extend=false,skip=0){
  const joint=T.joint;
  const p0=perm(cube.cp);
  const [a0,b0,c0,d0]=edgeCoords(cube);
  const path=new Int8Array(8), tmp=new Uint8Array(9);
  const eq=(x)=>((x&8)>>3)|((x&128)>>6)|((x&2048)>>9);

  let eo0=0;
  for(let i=0;i<12;i++)eo0|=cube.eo[i]<<(11-cube.ep[i]);
  let found=null, spent=0, work=0, stop=false;
  const hcube=new Cube(), xp=new Uint8Array(12), dp=new Uint8Array(12);
  function searchTail(twist,flip,slice,p,depth,extra,a,b,c,d){
      const packed=qkey(twist,flip,slice,joint), i=packedIndex((packed>>>4)-1);
      if(i<0||!paths[i])return;
      let hasX=false;
      const head=cpPacked[p];
      for(let j=0;j<3;j++){
        const value=j===0?paths[i]:j===1?alts[i]:third[i];
        if(!value)break;
        let len=decodeTail(value,packed&15,tmp);
        if(extra>=0){
          if(len && (tmp[len-1]/3|0)===(extra/3|0))continue;
          if(len && (tmp[len-1]/3|0)===(extra/3|0)+3)continue;
          tmp[len++]=extra;
        }
        const budget=best-depth-len-1;
        if(budget<0)continue;
        let pp=0;
        for(let t=0;t<len;t++)pp=cp[pp*18+tmp[t]];
        const tail=cpPacked[pp];
        let perm=0;
        for(let b=0;b<24;b+=3)perm|=(tail>>((head>>b&7)*3)&7)<<b;
        if(cpDistance[perm]>budget)continue;
        if(!hasX){
          for(let j=0;j<3;j++){
            xp[j]=a>>(j*4)&15;xp[j+3]=b>>(j*4)&15;
            xp[j+6]=c>>(j*4)&15;xp[j+9]=d>>(j*4)&15;
          }
          hasX=true;
        }
        let da=0x210, db=0x543, dc=0x876, dd=0xba9;
        for(let j=0;j<len;j++){
          const m=tmp[j];da=edge[da*18+m]&4095;db=edge[db*18+m]&4095;
          dc=edge[dc*18+m]&4095;dd=edge[dd*18+m]&4095;
        }
        for(let j=0;j<3;j++){
          hcube.ep[xp[da>>(j*4)&15]]=j;hcube.ep[xp[db>>(j*4)&15]]=j+3;
          hcube.ep[xp[dc>>(j*4)&15]]=j+6;hcube.ep[xp[dd>>(j*4)&15]]=j+9;
        }
        for(let j=0;j<8;j++)hcube.cp[j]=perm>>(3*j)&7;
        // Debit both subtree visits and each center probe against the
        // same deterministic budget. The fixed per-probe charge covers
        // its cubie/permutation setup even if recursion prunes at root.
        if(work+6>=nodes){work=nodes;stop=true;return;}
        work+=6;
        const r=solveCenter(hcube,budget,Math.min(1200,nodes-work));
        work+=r.nodes;
        const center=r.moves;
        if(!center)continue;
        const ans=Array.from(path.subarray(0,depth)).concat(center,Array.from(tmp.subarray(0,len)));
        if(cube.clone().apply(ans).isSolved()){found=ans;best=ans.length;}
      }
  }
  function leaf(a,b,c,d,p,t,f,depth,mask){
    const flip=f>>>1, twist=oriIndex[oriCompress(t)], slice=slIndex[mask];
    if(!extend)searchTail(twist,flip,slice,p,depth,-1,a,b,c,d);
    else{
      const tw=twist*18,fl=flip*18,sl=slice*18;
      for(let m=0;m<18;m++){
        searchTail(T.twist[tw+m],T.flip[fl+m],T.slice[sl+m],p,depth,m+2-2*(m%3),a,b,c,d);
        if(best<=16||stop)break;
      }
    }
  }
  function visit(a,b,c,d,p,t,f,left,depth,last){
    if(skip){
      const size=treeSizes[left][last];
      if(skip>=size){skip-=size;return;}
      skip--;
    }else{
      if(work>=nodes){stop=true;return;}
      spent++;work++;
    }
    if(!left){
      leaf(a,b,c,d,p,t,f,depth,eq(a)|(eq(b)<<3)|(eq(c)<<6)|(eq(d)<<9));
      return;
    }
    const es0=a*18,es1=b*18,es2=c*18,es3=d*18,ps=p*18;
    const next=left===1?endTurns[last]:nextTurns[last];
    for(let i=0;i<next.length;i++){
      const m=next[i];
      path[depth]=m;
      const u=edge[es0+m],v=edge[es1+m],w=edge[es2+m],x=edge[es3+m];
      let n=t,g=f;
      if(cornerChange[m]){
        const z=t+delta[ps+m];
        n=z-((((z+0x55555555)&0x88888888)>>>3)*3);
        if(flipChange[m])g=f^((u>>>15<<9)|(v>>>15<<6)|(w>>>15<<3)|(x>>>15));
      }
      if(left===1){
        if(skip){skip--;continue;}
        if(work>=nodes){stop=true;return;}
        spent++;work++;
        const mask=(u>>>12&7)|(v>>>9&56)|(w>>>6&448)|(x>>>3&3584);
        leaf(u&4095,v&4095,w&4095,x&4095,cp[ps+m],n,g,depth+1,mask);
      }else{
        visit(u&4095,v&4095,w&4095,x&4095,cp[ps+m],n,g,left-1,depth+1,m/3|0);
      }
      if(stop)return;
    }
  }
  for(let a=extend?Math.min(4,maxA):0;a<=maxA&&!stop;a++)visit(a0,b0,c0,d0,p0,cornerState(cube),eo0,a,0,6);
  return {moves:found,nodes:spent,cost:work,exhausted:!stop};
}
