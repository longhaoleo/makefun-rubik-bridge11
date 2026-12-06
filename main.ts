import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { initTables, solve, phaseTables as T, nextTurns, phaseCoordinates } from './twophase.mjs';
import { initBridge,bridge } from './bridge.mjs';
import { views } from './views.mjs';
import { buildCoset } from './coset.mjs';
import { axisCornerSymmetry } from './corners.mjs';

const input = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const output = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
initTables();
const write = ({ id, best }) => {
  mkdirSync(join(output, id), { recursive: true });
  writeFileSync(join(output, id, 'solution.txt'), best.map(moveName).join(' ') + '\n');
};
const cubes = readdirSync(input).sort().map(id => {
  const cube = Cube.fromFacelets(readFileSync(join(input, id, 'cube.txt'), 'utf8').trim());
  if (!cube) throw new Error('Invalid input cube: '+id);
  const best = solve(cube, { maxLength: 22, first: true, nodes: 1500000 }).moves ??
    solve(cube, { maxLength: 30, first: true, nodes: 3000000 }).moves;
  if (!best || !cube.clone().apply(best).isSolved()) throw new Error('No incumbent: '+id);
  const item = { id, cube, best, views:views(cube) };
  write(item);
  return item;
});
const twistSym=new Uint16Array(2187*16), p=new Uint8Array(8),q=new Uint8Array(8);
const mirror=[];
for(let swap=0;swap<2;swap++)for(let x=1;x>=-1;x-=2)for(let z=1;z>=-1;z-=2)for(let y=1;y>=-1;y-=2)mirror.push(x*y*z*(swap?-1:1)<0);
for(let k=0;k<2187;k++){
  let r=k,sum=0;
  for(let j=6;j>=0;j--){p[j]=r%3;sum+=p[j];r=r/3|0;}
  p[7]=(3-sum%3)%3;
  for(let s=0;s<16;s++){
    const m=axisCornerSymmetry[s];
    for(let j=0;j<8;j++)q[m[j]]=mirror[s]?(3-p[j])%3:p[j];
    let v=0;for(let j=0;j<7;j++)v=v*3+q[j];
    twistSym[k*16+s]=v;
  }
}
T.joint={...buildCoset(twistSym,8),twistSym};

function append(a,b){
  a=a.slice();
  for(const m of b){
    const n=a[a.length-1];
    if(n!==undefined&&(n/3|0)===(m/3|0)){
      const r=(n%3+m%3+2)&3;
      a.pop();
      if(r)a.push(m-m%3+r-1);
    } else a.push(m);
  }
  return a;
}
function probe(job,view,pre,nodes,maxP1){
  const c=pre.length?new Cube().apply(pre).cornerMultiply(view.cube).edgeMultiply(view.cube):view.cube;
  const {moves}=solve(c,{maxLength:Math.min(job.best.length-1,20)-pre.length,nodes,maxP1});
  if(!moves)return;
  const answer=view.decode(append(moves,pre));
  if(answer.length<job.best.length && job.cube.clone().apply(answer).isSolved()){
    job.best=answer;write(job);
  }
}
const side=[3,5,6,8,12,14,15,17];
for(const j of cubes)for(const v of j.views) if(j.best.length>14)probe(j,v,[],500000,14);

initBridge(8);
let pool=154000000;
for(const item of cubes) {
  item.checkpoints = item.views.map(view=>({view,skip:0,exhausted:false}));
}
function scan(item, cursor, budget){
  if(!pool||cursor.exhausted)return;
  const r=bridge(cursor.view.cube,item.best.length,6,Math.min(pool,budget),false,cursor.skip);
  cursor.skip+=r.nodes;
  cursor.exhausted=r.exhausted;
  pool-=r.cost;
  if(r.moves){
    const best=cursor.view.decode(r.moves);
    if(item.cube.clone().apply(best).isSolved()){item.best=best;write(item);}
  }
}
for(const item of cubes) for(const cursor of item.checkpoints) if(item.best.length>16){
  scan(item,cursor,item.best.length>=19?2000000:1000000);
}
for(const bound of [19,18,17]){
  for(const item of cubes) for(const cursor of item.checkpoints){
    if(item.best.length>=bound)scan(item,cursor,1900000);
  }
}
