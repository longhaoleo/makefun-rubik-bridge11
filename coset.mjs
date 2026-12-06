// Truncated exact distance to the phase-2 subgroup. Jointly tracking
// flip, twist and slice is stronger than all three pair projections.
import { phaseTables as T,phaseSliceMasks } from './twophase.mjs';
import { axisCornerSymmetry } from './corners.mjs';
import { symC,symE } from './symmetric.mjs';

export function buildCoset(twistSym,maxDepth){
  const axes=axisCornerSymmetry.map(a=>symE[symC.findIndex(b=>a.every((x,i)=>x===b[i]))]);
  const masks=phaseSliceMasks(), inv=new Int16Array(4096);
  for(let i=0;i<masks.length;i++)inv[masks[i]]=i;
  const slices=new Uint16Array(495*16), adjust=new Uint16Array(495*16), flips=new Uint16Array(2048*16);
  for(let s=0;s<16;s++){
    const t=axes[s], piece=t[8]&1;
    for(let q=0;q<495;q++){
      const a=masks[q];let bm=0, g=0;
      for(let j=0;j<12;j++){
        const into=t[j]>>1;
        if(a>>j&1){bm|=1<<into;g^=piece<<into;}
        g^=(t[j]&1)<<into;
      }
      slices[q*16+s]=inv[bm];
      adjust[q*16+s]=g>>>1;
    }
    for(let f=0;f<2048;f++){
      let g=0, parity=0;
      for(let j=0;j<11;j++){
        const x=(f>>(10-j))&1; parity^=x;g|=x<<(11-(t[j]>>1));
      }
      g|=parity<<(11-(t[11]>>1));
      flips[f*16+s]=g>>>1;
    }
  }
  // Slice masks use position zero in their low bit; orientation uses it
  // as the most significant bit in the 12-edge orientation word.
  for(let i=0;i<adjust.length;i++){
    const s=i&15,q=i>>4,t=axes[s],a=masks[q];
    let g=0;
    for(let j=0;j<12;j++) g|=((t[j]&1)^((a>>j&1)&(t[8]&1)))<<(11-(t[j]>>1));
    adjust[i]=g>>>1;
  }
  const reduce=new Uint32Array(495*2048), reps=[];
  for(let slice=0;slice<495;slice++){
    let low=495;
    for(let s=0;s<16;s++) low=Math.min(low,slices[16*slice+s]);
    const options=[];
    for(let s=0;s<16;s++)if(slices[16*slice+s]===low)options.push(s);
    for(let f=0;f<2048;f++){
      let best=2048, sym=0;
      for(const s of options){
        const k=flips[16*f+s]^adjust[16*slice+s];
        if(k<best){best=k;sym=s;}
      }
      const raw=slice*2048+f, rep=low*2048+best;
      if(raw===rep){reduce[raw]=reps.length<<4;reps.push(raw);}
      else reduce[raw]=(reduce[rep]&~15)|sym;
    }
  }
  const next=new Uint32Array(reps.length*18), nt=new Uint8Array(reps.length*18);
  for(let i=0;i<reps.length;i++){
    const a=(reps[i]>>11)*18,b=(reps[i]&2047)*18;
    for(let m=0;m<18;m++){
      const r=reduce[T.slice[a+m]*2048+T.flip[b+m]], j=i*18+m;
      next[j]=(r>>>4)*2187; nt[j]=r&15;
    }
  }
  const size=reps.length*2187, dist=new Uint8Array((size+1)>>1).fill(255);
  const seen=new Uint8Array((size+7)>>3);
  const queue=[new Uint32Array(1<<20)];
  let end=1;
  const get=i=>queue[i>>20][i&1048575];
  const add=i=>{
    const q=end>>20;
    if(!queue[q])queue[q]=new Uint32Array(1<<20);
    queue[q][end++&1048575]=i;
  };
  dist[0]=240; seen[0]=1;
  for(let d=1,at=0;d<=maxDepth;d++){
    const limit=end;
    for(;at<limit;at++){
      const i=get(at), ai=(i/2187|0)*18, bi=(i%2187)*18;
      for(let m=0;m<18;m++){
        const j=next[ai+m]+twistSym[16*T.twist[bi+m]+nt[ai+m]], byte=j>>3, bit=1<<(j&7);
        if(seen[byte]&bit)continue;
        seen[byte]|=bit;
        const k=j>>1, sh=(j&1)<<2;
        dist[k]=(dist[k]&~(15<<sh))|(d<<sh);
        // The last layer need not be retained.
        if(d<maxDepth)add(j);
      }
    }
  }
  // Propagate the minimum to equivalent encodings due to stabilizers.
  const stabilizer=new Uint16Array(reps.length);
  for(let i=0;i<reps.length;i++){
    const x=reps[i]>>11,f=reps[i]&2047, st=[];
    for(let s=1;s<16;s++)
      if(slices[x*16+s]===x && ((flips[f*16+s]^adjust[x*16+s])===f))st.push(s);
    if(!st.length)continue;
    for(const s of st) stabilizer[i]|=1<<s;
    for(let t=0;t<2187;t++){
      const j=i*2187+t,k=j>>1,h=(j&1)<<2;
      let d=(dist[k]>>h)&15;
      for(const s of st){
        const z=i*2187+twistSym[t*16+s];
        d=Math.min(d, (dist[z>>1]>>((z&1)<<2))&15);
      }
      dist[k]=(dist[k]&~(15<<h))|(d<<h);
    }
  }
  return {dist,reduce,maxDepth,stabilizer};
}
