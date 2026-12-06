import { Cube, FACES } from './cube.mjs';

const norm = [[0,1,0],[1,0,0],[0,0,1],[0,-1,0],[-1,0,0],[0,0,-1]];
const right = [[1,0,0],[0,0,-1],[1,0,0],[1,0,0],[0,0,1],[-1,0,0]];
const down = [[0,0,1],[0,-1,0],[0,-1,0],[0,0,-1],[0,-1,0],[0,-1,0]];
const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const rotations = [
  [0,1,2],
  [1,2,0],
  [2,0,1],
].map(order => {
  const rot = a => order.map(i => a[i]);
  const face = norm.map(n => norm.findIndex(q => dot(rot(n),q) === 1));
  const map = Array.from({length:54},(_,i) => {
    const f = i / 9 | 0, row = ((i % 9) / 3 | 0)-1, col = i % 3-1;
    const p = rot(norm[f].map((n,j) => n + row*down[f][j] + col*right[f][j]));
    const g = face[f];
    return g*9 + (dot(p,down[g])+1)*3 + dot(p,right[g])+1;
  });
  return {face,map};
});
export const invMove = m => m - m%3 + 2 - m%3;
export function inverse(c) {
  const i = new Cube();
  for(let p=0;p<8;p++){
    i.cp[c.cp[p]]=p;
    i.co[c.cp[p]]=(3-c.co[p])%3;
  }
  for(let p=0;p<12;p++){
    i.ep[c.ep[p]]=p;
    i.eo[c.ep[p]]=c.eo[p];
  }
  return i;
}
export function views(c) {
  const s = c.toFacelets();
  return rotations.flatMap(({face,map}) => {
    const t = new Array(54);
    for(let i=0;i<54;i++) t[map[i]] = FACES[face[FACES.indexOf(s[i])]];
    const cube = Cube.fromFacelets(t.join(''));
    const unrotate = moves => moves.map(m => face.indexOf(m / 3 | 0)*3 + m%3);
    return [
      {cube, decode: unrotate},
      {cube:inverse(cube), decode: moves => unrotate(moves).reverse().map(invMove)},
    ];
  });
}
