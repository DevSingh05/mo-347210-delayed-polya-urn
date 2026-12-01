// Exact stop-loss checks on all 720 prefix schedules of six arrivals.
function law(prefixes) {
  const masses = Array(prefixes.length+1).fill(0n);
  function advance(i, reds, weight) {
    if (i === prefixes.length) { masses[reds[i]-1] += weight; return; }
    const k = prefixes[i], red = reds[k], green = 3+k-red;
    advance(i+1, [...reds, reds[i]], weight*BigInt(green));
    advance(i+1, [...reds, reds[i]+1], weight*BigInt(red));
  }
  advance(0,[1],1n);
  return masses;
}
function losses(masses) {
  const total = masses.reduce((x,y)=>x+y,0n);
  return masses.map((_,k)=>[masses.reduce((v,w,i)=>v+w*BigInt(Math.max(i-k,0)),0n),total]);
}
function leq([x,m],[y,n]) { return x*n <= y*m; }
const size=6;
const lo=losses(law(Array(size).fill(0)));
const hi=losses(law(Array.from({length:size},(_,i)=>i)));
let schedules=0;
function check(b) {
  if (b.length===size) {
    const mid=losses(law(b));
    for (let k=0;k<=size;k++)
      if (!leq(lo[k],mid[k]) || !leq(mid[k],hi[k])) throw Error("Order violation");
    schedules++;
    return;
  }
  for (let i=0;i<=b.length;i++) check([...b,i]);
}
check([]);
console.log("Checked "+schedules+" prefix schedules at all support breakpoints.");
