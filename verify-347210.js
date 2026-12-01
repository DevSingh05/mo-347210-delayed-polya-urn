// Node.js, no dependencies. Small cases only; all reported comparisons are exact.
function gcd(a, b) {
  while (b !== 0n) [a,b] = [b,a % b];
  return a < 0n ? -a : a;
}
function frac(n, d=1n) {
  const g = gcd(n, d);
  return [n/g,d/g];
}
function plus([a,b],[c,d]) { return frac(a*d+c*b,b*d); }
function minus([a,b],[c,d]) { return frac(a*d-c*b,b*d); }
function times([a,b],[c,d]) { return frac(a*c,b*d); }
const zero=frac(0n), one=frac(1n);

function propagated(r,s,b) {
  const p=frac(r,s), pq=times(p,minus(one,p));
  const weights=[[]], variances=[zero];
  for (let j=1; j<=b.length; j++) {
    const past=b[j-1], total=s+BigInt(j);
    const row=[];
    for (let i=0; i<j-1; i++) {
      row.push(times(plus(times(frac(total-1n),weights[j-1][i]),
        weights[past][i] || zero),frac(1n,total)));
    }
    row.push(frac(1n,total));
    const v=row.reduce((a,w,i)=>plus(a,times(times(w,w),minus(pq,variances[b[i]]))),zero);
    weights.push(row);
    variances.push(v);
  }
  return variances.at(-1);
}

function fromHistories(r,s,b) {
  let weightedSquare=0n, totalWeight=0n;
  function visit(j,counts,weight) {
    if (j===b.length) {
      const difference=s*counts[j]-r*(s+BigInt(j));
      weightedSquare+=weight*difference*difference;
      totalWeight+=weight;
      return;
    }
    const red=counts[b[j]], total=s+BigInt(b[j]);
    visit(j+1,[...counts,counts[j]+1n],weight*red);
    visit(j+1,[...counts,counts[j]],weight*(total-red));
  }
  visit(0,[r],1n);
  return frac(weightedSquare,totalWeight*(s*(s+BigInt(b.length)))**2n);
}
for (const schedule of [[0,1,2,3,4,5,6,7],[0,0,1,2,3,4,5,6],
                        [0,0,0,0,1,2,3,4],[0,1,0,3,1,2,5,0]]) {
  const a=propagated(1n,3n,schedule), b=fromHistories(1n,3n,schedule);
  if (a[0]!==b[0] || a[1]!==b[1]) throw Error("Variance mismatch");
  console.log(schedule.join(",")+" : "+a.join("/"));
}
