// Writes to standard output a first-order formula over the reals (Wolfram Language by default,
// SMT-LIB with the argument smt) for a small two-player example with fixed hazards that is
// feasible by an explicit witness. It does not satisfy the assumptions of the floor theorem and
// is not a rejection. Usage: node write_feasible_fixture_formula.js [smt] [free]
"use strict";

function build({h = 2, extra = 1, freeze = true, format = "wl"} = {}) {
  const n = 2, T = h + extra, order = [1,2], lam = "lb";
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
  const pay = (i,y) => plus( // chosen payoff table: every finite absorption gets 0, Never gets -1
    times(-1,reach(y,T))
  );
  const deviation = (i,d) => haz.map((row,j)=>j===i ? arr(T,t=>t===d ? 1:0):row);
  const isolated=(i,t)=>times(haz[i][t], ...haz[i].slice(0,t).map(x=>minus(1,x)));
  const pre = haz.flat().map(in01);
  for (let i=0;i<n;i++) {
    pre.push(...a[i].map(in01),le(plus(...a[i]),1),
      ...r[i].map(in01),...p[i].flat().map(in01),...v[i].map(in01));
    for (let k=0;k<order[i];k++) pre.push(le(plus(...p[i][k],r[i][k]),1));
    const fixed = (x,k)=>eq(x[k],plus(r[i][k],dot(p[i][k],x)));
    pre.push(...v[i].map((_,k)=>fixed(v[i],k)));
    pre.push(q("forall",w[i],imp(and(...w[i].map(in01),...w[i].map((_,k)=>fixed(w[i],k))),
                and(...v[i].map((z,k)=>le(z,w[i][k]))))));
    pre.push(eq(plus(...arr(T,t=>isolated(i,t))),dot(a[i],v[i])));
    let cur = r[i];
    for(let t=0;t<h;t++){
      pre.push(eq(isolated(i,t),dot(a[i],cur)));
      cur = matvec(p[i],cur);
    }
    for (let t=h;t<T;t++) pre.push(le(isolated(i,t),frac(order[i]+2,h)));
    // Includes the finite deviation to Quit at each bin plus Never (d=T).
    // Exact fixture asks regret 0. For the theorem use (1+4 B (n+1))/H.
    for (let d=0;d<=T;d++) pre.push(le(pay(i,deviation(i,d)),pay(i,haz)));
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
  const z=arr(n,i=>arr(extra,b=>arr(h+1,k=>"zz"+i+"x"+b+"x"+k)));
  const u=arr(n,i=>arr(extra,b=>arr(h+1,k=>"uu"+i+"x"+b+"x"+k)));
  const y=order.map((m,i)=>arr(h,j=>arr(m,k=>"yy"+i+"x"+j+"x"+k)));
  const inner=[];
  for(let b=0;b<extra;b++){
    inner.push(le(0,lo[b]),le(lo[b],hi[b]),le(hi[b], b===0 ? pwr(lam,h) : lo[b-1]));
    for(let i=0;i<n;i++){
      inner.push(eq(plus(...u[i][b]),isolated(i,h+b)));
      for(let k=0;k<=h;k++) inner.push(le(0,u[i][b][k]),le(lo[b],z[i][b][k]),le(z[i][b][k],hi[b]));
    }
  }
  for(let i=0;i<n;i++) for(let j=1;j<=h;j++){
    // y solves y=x(r+P y) uniquely, exactly, for x=lambda^j in (0,1).
    const x = pwr(lam,j), vec = y[i][j-1];
    for(let k=0;k<order[i];k++) inner.push(eq(vec[k],times(x,plus(r[i][k],dot(p[i][k],vec)))));
    inner.push(eq(plus(
      ...arr(h,t=>times(isolated(i,t),pwr(lam,(t+1)*j))),
      ...arr(extra,b=>arr(h+1,k=>times(u[i][b][k],pwr(z[i][b][k],j)))).flat()
    ),dot(a[i],vec)));
  }
  pre.push(q("forall",[lam],imp(and(lt(0,lam),lt(lam,1)),
      q("exists",[lo,hi,z,u,y].flat(Infinity),and(...inner)))));
  const formula=q("exists",[haz,a,p,r,v].flat(Infinity),and(...pre));
  const render = (ast) => {
    if(!Array.isArray(ast)) {
      if (typeof ast==="boolean") return format==="wl" ? (ast?"True":"False") : String(ast);
      if (typeof ast==="number" && ast<0 && format==="smt") return "(- "+(-ast)+")";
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
  console.log(build({format, freeze: !process.argv.includes("free")}));
}

