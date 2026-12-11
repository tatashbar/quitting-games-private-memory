// Standalone exact check (BigInt fractions), no dependencies. Usage: node check_fourier_blocks.js
// Two-by-two Fourier blocks of the scaled singleton matrix for k = 2 at p = 1/100, F = 10^5,
// zeta = 10^-7, g = 1, t = 6: positivity of the inverse, shooting determinants, paid scores.
const abs=x=>x<0n?-x:x;function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a);}
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
const A=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), N=x=>[-x[0],x[1]], S=(x,y)=>A(x,N(y)), M=(x,y)=>f(x[0]*y[0],x[1]*y[1]), D=(x,y)=>f(x[0]*y[1],x[1]*y[0]);
const ab=x=>f(abs(x[0]),x[1]), gt=(x,y)=>S(x,y)[0]>0n, approx=x=>Number(x[0])/Number(x[1]), det=([a,b,c,d])=>S(M(a,d),M(b,c)), inv=([a,b,c,d])=>[d,N(b),N(c),a].map(x=>D(x,det([a,b,c,d]))), ck=(good,msg)=>{if(!good)throw Error(msg)};
const one=f(1), two=f(2), p=f(1,100), b=S(one,p), g=f(1), t=f(6), F=f(100000), z=f(1,10000000), w=f(100);
const y=A(one,z), y2=M(y,y), y3=M(y2,y), a=D(one,M(two,F)), beta=D(one,y2), ss=M(M(two,z),beta);
const l=D(S(A(M(b,ss),M(M(M(M(b,beta),p),z),g)),D(z,F)),M(p,z));
const h=D(A(M(M(M(beta,p),z),t),M(M(beta,b),ss)),ss);
const sy=[S(one,a),S(g,l),S(one,h),t], an=[N(A(one,a)),N(A(l,g)),A(one,h),N(t)];
const isy=inv(sy), ian=inv(an);isy.forEach((x,i)=>ck(gt(x,ab(ian[i])),'positive inverse '+i));
const ds=M(M(two,z),D(S(one,z),y3)), db=N(D(M(two,z),y3)), sr=D(ss,z), dr=D(ds,z);
const A1=D(one,F), A2=N(A(M(b,dr),M(M(M(b,p),g),db))), A3=A(A(l,sr),M(M(beta,p),g)), A4=N(M(M(b,beta),g));
const C1=N(M(M(beta,b),dr)), C2=S(M(h,dr),M(A(M(p,t),M(b,sr)),db)), C3=f(0), C4=M(beta,S(sr,t));
const sp=det([A(A1,A2),A(A3,A4),A(C1,C2),A(C3,C4)]), ap=det([S(A1,A2),S(A3,A4),S(C1,C2),S(C3,C4)]);
ck(gt(N(sp),f(4))&&gt(ap,f(800)),'shooting derivative');
const named=A(S(one,a),M(w,S(one,h))), anchor=A(S(g,l),M(w,t));
ck(gt(N(named),f(9,10)),'paid named solo');ck(gt(M(F,g),l),'strong favorite');
ck(gt(N(M(F,named)),D(anchor,M(two,g))),'paid cap');
console.log(JSON.stringify({l:approx(l),h:approx(h),inverse_dets:[approx(det(sy)),approx(det(an))],minimum_inverse_sign_reserve:Math.min(...isy.map((x,i)=>approx(S(x,ab(ian[i]))))),shooting_dets:[approx(sp),approx(ap)],named_paid_score:approx(named),anchor_score:approx(anchor)},null,2));
