// Writes to standard output the first-order formula of the finite test of Section 8 (Theorem 4)
// for a rational payoff table and two caps (Wolfram Language by default, SMT-LIB with smt).
// Usage: node write_moment_test_formula.js --table moderate_two_anchor_payoffs.json --h 1 --caps 2:1,5:1
// Without --table it writes the two-player fixture. No solver is called; deciding the formula
// needs an external real-algebraic solver.
"use strict";

function build({h = 2, extra = undefined, freeze = true, format = "wl", table = null, caps = [[0,1],[1,2]]} = {}) {
  const n = table ? table[0].length : 2;
  extra ??= table ? 3*n*h+1 : 1;
  const T = h + extra, order = caps.map(x=>x[1]), anchor = caps.map(x=>x[0]), count = order.length, lam = "lb";
  if(h<1 || extra<1 || n>20 || count!==2 || anchor[0]===anchor[1] || caps.some(([i,m])=>!Number.isInteger(i)||i<0||i>=n||!Number.isInteger(m)||m<1)) throw Error('invalid H, n, bin count, or caps');
  const mk = (op, ...xs) => [op,...xs];
  const plus = (...xs) => !xs.length ? 0 : xs.length===1 ? xs[0] : mk("+",...xs);
  const times = (...xs) => !xs.length ? 1 : xs.length===1 ? xs[0] : mk("*",...xs);
  const minus = (x,y) => mk("-", x,y);
  const pwr = (x,k) => times(...Array(k).fill(x));  // pure polynomial, no SMT exponent extension
  const frac = (a,b) => mk("/",a,b);
  const eq = (a,b) => mk("=",a,b), le = (a,b) => mk("<=",a,b), lt = (a,b) => mk("<",a,b);
  const and = (...xs) => !xs.length ? true : xs.length===1 ? xs[0] : mk("and",...xs);
  const imp = (a,b) => mk("=>",a,b);
  const q = (k,v,f) => v.length ? [k,v,f] : f;
  const in01 = x => and(le(0,x),le(x,1));
  const arr = (m,f) => Array.from({length:m},(_,i)=>f(i));
  const dot = (v,w) => plus(...v.map((x,i)=>times(x,w[i])));
  const matvec = (P,v) => P.map(row=>dot(row,v));

  const haz = arr(n,i=>arr(T,t=>"hh"+i+"x"+t));
  const a=order.map((m,i)=>arr(m,j=>"aa"+i+"x"+j));
  const p=order.map((m,i)=>arr(m,j=>arr(m,k=>"pp"+i+"x"+j+"x"+k)));
  const r=order.map((m,i)=>arr(m,j=>"rr"+i+"x"+j));
  const v=order.map((m,i)=>arr(m,j=>"vv"+i+"x"+j));
  const w=order.map((m,i)=>arr(m,j=>"ww"+i+"x"+j));
  const anyStage = (y,t,mask) => times(...arr(n,i=>(mask>>i)&1 ? y[i][t] : minus(1,y[i][t])));
  const reach=(y,t)=>times(...arr(t,s=>anyStage(y,s,0)));
  const tableValue=s=>{const [a,b="1"]=String(s).split("/");return b==="1"?BigInt(a):frac(BigInt(a),BigInt(b));};
  let payoffBound=1n, values=null;
  if(table){
    values=arr(1<<n, mask=>{
      if(!Array.isArray(table[mask]) || table[mask].length!==n) throw Error("incomplete payoff table");
      return table[mask].map(x=>{
        const [a,b="1"]=String(x).split("/"), num=BigInt(a), den=BigInt(b);
        if(den<=0n) throw Error("positive denominator required");
        const ceil=((num<0n?-num:num)+den-1n)/den;
        if(ceil>payoffBound) payoffBound=ceil;
        return tableValue(x);
      });
    });
  }
  const pay = (i,y) => !values ? times(-1,reach(y,T)) : plus(
    times(values[0][i],reach(y,T)),
    ...arr(T,t=>times(reach(y,t),plus(...arr((1<<n)-1,k=>times(values[k+1][i],anyStage(y,t,k+1))))))
  );
  const slack=table?frac(1n+4n*payoffBound*BigInt(n+1),h):0;
  const deviation = (i,d) => haz.map((row,j)=>j===i ? arr(T,t=>t===d ? 1:0):row);
  const isolated=(i,t)=>times(haz[i][t], ...haz[i].slice(0,t).map(x=>minus(1,x)));
  const pre = haz.flat().map(in01);
  for (let i=0;i<count;i++) {
    pre.push(...a[i].map(in01),le(plus(...a[i]),1),
      ...r[i].map(in01),...p[i].flat().map(in01),...v[i].map(in01));
    for (let k=0;k<order[i];k++) pre.push(le(plus(...p[i][k],r[i][k]),1));
    const fixed = (x,k)=>eq(x[k],plus(r[i][k],dot(p[i][k],x)));
    pre.push(...v[i].map((_,k)=>fixed(v[i],k)));
    pre.push(q("forall",w[i],imp(and(...w[i].map(in01),...w[i].map((_,k)=>fixed(w[i],k))),
                and(...v[i].map((z,k)=>le(z,w[i][k]))))));
    pre.push(eq(plus(...arr(T,t=>isolated(anchor[i],t))),dot(a[i],v[i])));
    let cur = r[i];
    for(let t=0;t<h;t++){
      pre.push(eq(isolated(anchor[i],t),dot(a[i],cur)));
      cur = matvec(p[i],cur);
    }
    for (let t=h;t<T;t++) pre.push(le(isolated(anchor[i],t),frac(order[i]+2,h)));
    // Includes the finite deviation to Quit at each bin plus Never (d=T).
    // Exact fixture asks regret 0. For the theorem use (1+4 B (n+1))/H.
  }
  // A compact exact encoding. ca=accumulated cash from opponents before a date,
  // so=survival of all opponents through that date, qu=conditional sure-Q return.
  // The honest return is the mixture of pure dates under the isolated law.
  const extraVariables=[];
  if(values){
    for(let i=0;i<n;i++){
      const bit=1<<i, masks=Array.from({length:1<<n},(_,j)=>j).filter(j=>!(j&bit));
      const so=arr(T+1,t=>"so"+i+"x"+t), ca=arr(T+1,t=>"ca"+i+"x"+t), qu=arr(T,t=>"qu"+i+"x"+t);
      const dd=arr(T+1,t=>"dd"+i+"x"+t), honest="val"+i;
      extraVariables.push(...so,...ca,...qu,...dd,honest);
      pre.push(eq(so[0],1),eq(ca[0],0));
      for(let t=0;t<T;t++){
        const po=j=>times(...arr(n,k=>k===i?1:((j>>k)&1)?haz[k][t]:minus(1,haz[k][t])));
        pre.push(eq(so[t+1],times(so[t],po(0))));
        pre.push(eq(ca[t+1],plus(ca[t],times(so[t],plus(...masks.slice(1).map(j=>times(po(j),values[j][i])))))));
        pre.push(eq(qu[t],plus(...masks.map(j=>times(po(j),values[j|bit][i])))));
        pre.push(eq(dd[t],plus(ca[t],times(so[t],qu[t]))));
      }
      pre.push(eq(dd[T],plus(ca[T],times(so[T],values[0][i]))));
      const ownNever=times(...haz[i].map(x=>minus(1,x)));
      pre.push(eq(honest,plus(...arr(T,t=>times(isolated(i,t),dd[t])),times(ownNever,dd[T]))));
      for(const z of dd) pre.push(le(z,plus(honest,slack)));
    }
  }else{
    for(let i=0;i<n;i++)for(let d=0;d<=T;d++) pre.push(le(pay(i,deviation(i,d)),plus(pay(i,haz),slack)));
  }

  if (freeze) {
    if (h!==2 || extra<1) throw Error("frozen witness expects h=2, extra>=1");
    const hh=[[frac(1,2),frac(1,2),1],[0,frac(1,2),1]];
    for(let i=0;i<n;i++)for(let t=0;t<T;t++)pre.push(eq(haz[i][t],hh[i][t]??0));
    pre.push(eq(a[0][0],1),eq(p[0][0][0],frac(1,2)),eq(r[0][0],frac(1,2)),
      eq(a[1][0],1),eq(a[1][1],0),eq(p[1][0][0],0),eq(p[1][0][1],1),
      eq(p[1][1][0],0),eq(p[1][1][1],frac(1,2)),eq(r[1][0],0),eq(r[1][1],frac(1,2)));
  }

  const lo=arr(extra,b=>"los"+b), hi=arr(extra,b=>"his"+b);
  const z=arr(count,i=>arr(extra,b=>arr(h+1,k=>"zz"+i+"x"+b+"x"+k)));
  const u=arr(count,i=>arr(extra,b=>arr(h+1,k=>"uu"+i+"x"+b+"x"+k)));
  const y=order.map((m,i)=>arr(h,j=>arr(m,k=>"yy"+i+"x"+j+"x"+k)));
  const inner=[];
  for(let b=0;b<extra;b++){
    inner.push(le(0,lo[b]),le(lo[b],hi[b]),le(hi[b], b===0 ? pwr(lam,h) : lo[b-1]));
    for(let i=0;i<count;i++){
      inner.push(eq(plus(...u[i][b]),isolated(anchor[i],h+b)));
      for(let k=0;k<=h;k++) inner.push(le(0,u[i][b][k]),le(lo[b],z[i][b][k]),le(z[i][b][k],hi[b]));
    }
  }
  for(let i=0;i<count;i++) for(let j=1;j<=h;j++){
    // y solves y=x(r+P y) uniquely, exactly, for x=lambda^j in (0,1).
    const x = pwr(lam,j), vec = y[i][j-1];
    for(let k=0;k<order[i];k++) inner.push(eq(vec[k],times(x,plus(r[i][k],dot(p[i][k],vec)))));
    inner.push(eq(plus(
      ...arr(h,t=>times(isolated(anchor[i],t),pwr(lam,(t+1)*j))),
      ...arr(extra,b=>arr(h+1,k=>times(u[i][b][k],pwr(z[i][b][k],j)))).flat()
    ),dot(a[i],vec)));
  }
  pre.push(q("forall",[lam],imp(and(lt(0,lam),lt(lam,1)),
      q("exists",[lo,hi,z,u,y].flat(Infinity),and(...inner)))));
  const formula=q("exists",[haz,a,p,r,v,extraVariables].flat(Infinity),and(...pre));
  const render = (ast) => {
    if(!Array.isArray(ast)) {
      if (typeof ast==="boolean") return format==="wl" ? (ast?"True":"False") : String(ast);
      if ((typeof ast==="number"||typeof ast==="bigint") && ast<0 && format==="smt") return "(- "+(-ast)+")";
      return String(ast);
    }
    const [op,...args]=ast;
    if (op==="forall" || op==="exists"){
      const [vars,body]=args;
      if(format==="wl") return (op==="forall"?"ForAll":"Exists")+"[{"+vars.join(",")+"},"+render(body)+"]";
      return "("+op+" ("+vars.map(x=>"("+x+" Real)").join(" ")+") "+render(body)+")";
    }
    if(format==="smt") return "("+op+" "+args.map(render).join(" ")+")";
    if(op==="-") return "Subtract["+args.map(render).join(",")+"]";
    const name = {"+":"Plus","*":"Times","/":"Divide","=":"Equal","<=":"LessEqual","<":"Less",
                  "and":"And","=>":"Implies"}[op];
    if(!name) throw Error("bad operation "+op);
    return name+"["+args.map(render).join(",")+"]";
  };
  const out=render(formula);
  if(format==="smt")return "(set-logic NRA)\n(assert "+out+")\n(check-sat)\n";
  return "Print[Resolve["+out+", Reals]];\n";
}
if (typeof process !== "undefined" && require.main === module) {
  const format = process.argv.includes("smt") ? "smt" : "wl";
  const option=(s,d)=>{const k=process.argv.indexOf("--"+s);return k<0?d:process.argv[k+1];};
  const file=option("table",null), h=Number(option("h",2));
  if(file){
    const table=JSON.parse(require("fs").readFileSync(file,"utf8"));
    const caps=option("caps","0:1,1:1").split(",").map(s=>s.split(":").map(Number));
    console.log(build({format,h,table,caps,freeze:false}));
  }else console.log(build({format,h,freeze:!process.argv.includes("free")}));

}

