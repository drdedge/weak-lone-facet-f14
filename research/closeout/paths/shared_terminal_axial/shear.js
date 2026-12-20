"use strict";
// Standalone ES2020 arbitrary-precision verifier. Number indices only.
// Physical scalars, branching coordinates and deciding comparisons are BigInt.
const geometry=process.argv.length===3&&process.argv[2]==="--control-radius";
const control=geometry||(process.argv.length===3&&process.argv[2]==="--control");
const split=control?"6":process.argv[2] || "6";
const join=process.argv[3]==="join"&&split!=="6";
const paired=process.argv[3]==="pair"&&split!=="6";
const span=paired||join||process.argv[3]==="span"&&split!=="6";
const opposed=process.argv[3]==="opposed"&&split!=="6";
const prefix=(opposed||process.argv[3]==="prefix")&&split!=="6";
const free=process.argv[3]==="free";
if(!["4","5","6"].includes(split)||process.argv.length>4||(process.argv.length===4&&!span&&!free&&!prefix&&process.argv[3]!=="angles"))
    throw Error("usage: node shear.js [4|5|6] [angles|free|prefix|opposed|span|join|pair]");
const S=1000000n,B=800000n;
function ck(ok){if(!ok)throw Error("certificate invariant");}
const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,abs=x=>x<0n?-x:x;
function div(a,b){
    ck(b>0n);
    return a>=0n?a/b:-((-a+b-1n)/b);
}
const D=(a,b)=>div(a*b,S), U=(a,b)=>-div(-a*b,S);
const L=(a,b)=>div(S*a,b), H=(a,b)=>-div(-S*a,b);
function root(a){
    const x=a*S;
    ck(x>=0n);
    if(!x)return 0n;
    let z=S;
    if(x<z*z) z=(z+x/z)/2n;
    else z=x/z;
    while(z*z>x) z=(z+x/z)/2n;
    ck(z*z<=x&&(z+1n)*(z+1n)>x);
    return z;
}
const sinL=d=>root(S-U(d,d)),sinH=d=>1n+root(S-D(d,d));
const step=20n,count=S/step;
function table(k,start){
    const v=new Int32Array(2000001);
    let at=0;
    const den=S**(k-1n);
    for(let i=start;i<=count;i++){
        const x=step*i;
        let a=1n,b=x;
        for(let j=1n;j<k;j++) [a,b]=[b,2n*x*b-S*S*a];
        ck(-S*den<=b&&b<=S*den);
        const stop=Number((b+S*den)/den);
        const cap=Number((x**k+den-1n)/den);
        while(at<=stop)v[at++]=cap;
    }
    ck(at===v.length);
    return v;
}
ck(2n*(35356n*step)**2n>S*S && (4n*40451n*step-S)**2n>5n*S*S);
const T=[null,null,null,table(3n,25000n),table(4n,35356n),table(5n,40451n)];
function G(k,d,len){
    if(k===2)return -div(-len-d,2n);
    const z=min(S,H(d,len));
    ck(z>=-S);
    return U(len,BigInt(T[k][Number(z+S)]));
}
function arm(d,A,sign,k,lo,hi){
    const w=sinL(max(abs(d),abs(A))),W=sinH(max(0n,max(d,-A)));
    const axial=d+D(D(lo,B),w);
    const x2=S+U(hi,U(B,B)),cy=H(S,S-hi);
    function length(y){return root(x2+U(cy,U(y,y)))+1n;}
    function support(l,h,pre=false){
        const y=sign===1?h:-l;
        const dot=U(y,y>=0n?W:w)-axial;
        return G(pre?k-1:k,dot,length(max(abs(l),abs(h))));
    }
    return {length,support};
}
const ys=[-48,-24,-16,-12,-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8,12,16,24,32,48].map(x=>BigInt(x)*125000n);
const n=ys.length;
function geo(a,b,cb=0n){
    let e=[],ap=[],bp=[],at=[],bt=[];
    for(const y of ys){
        if(span){
            const len=a.length(abs(y));
            e.push(split==="5"?G(3,-S,len):cb===0n?G(4,-S,len):
                max(G(3,-S,len),U(666667n,len-S)));
        }else e.push(prefix?U(666667n,a.length(abs(y))-S):free?G(split==="5"?3:4,-S,a.length(abs(y))):U(587500n,a.length(abs(y))-S));
        ap.push(a.support(y,y,true)); bp.push(b.support(y,y,true));
        at.push(a.support(y,y)); bt.push(b.support(y,y));
    }
    return {e,ap,bp,at,bt};
}
function rows(g,p,q){
    let base=[],a=[],b=[],h=[];
    for(let i=0;i<n;i++){
        let r=max(g.e[i],max(U(p,g.ap[i]),U(q,g.bp[i])));
        let x=U(p,g.at[i]),y=U(q,g.bt[i]);
        base.push(r); a.push(x); b.push(y); h.push(max(r,max(x,y)));
    }
    return {base,a,b,h};
}
function tangent(h){
    let N=0n,w=Array(n).fill(0n);
    for(let i=0;i<n-1;i++){
        let a=L(S,h[i]),b=L(S,h[i+1]),d=ys[i+1]-ys[i];
        let r=D(d,D(a,b)),aa=D(a,a),ab=D(a,b),bb=D(b,b);
        N+=D(r,aa+ab+bb);
        w[i]+=D(D(r,a),3n*aa+2n*ab+bb);
        w[i+1]+=D(D(r,b),aa+2n*ab+3n*bb);
    }

    return {N,w};
}
function credit(arm,r,own,other,base,w){
    let budget=0n,items=[];
    for(let i=0;i<n;i++){
        let c=max(other[i],base[i]);
        if(w[i]>0&&own[i]>c){
            items.push([w[i],ys[i],c]);
            budget+=D(w[i],own[i]-c);
        }
    }
    let extra=0n;
    for(let i=0;i<items.length;i++){
        let mass=0n,moment=0n,cost=0n;
        for(let j=i;j<items.length;j++){
            const [x,y,c]=items[j];
            mass+=x; moment+=x*y; cost+=D(x,c);

            const l=div(moment,mass),h=-div(-moment,mass);
            extra=max(extra,U(mass,U(r,arm.support(l,h)))-cost);
        }
    }

    return max(0n,budget-extra);
}
function kB(v,V,rho){
    const h=rho-D(S-rho,V)-1n;
    const X=div(S+D(v,h)-U(sinH(v),sinH(h)),2n);
    return X>0n?root(L(X,S-X)):0n;
}
function allowance(d,A,r,R,k,lo,hi,d0=d){
    const w=sinL(max(abs(d0),abs(A))),W=sinH(d);
    const tUsed=A>800000n?min(lo,300000n):lo;
    function raw(s,x){
        ck(x>0n&&x<=S&&s>0n);
        let end=0n;
        for(let e of [d0,A]){
            // Explicit raw-width positivity guard: 1/s - ex >= beta * t_used * x * sqrt(1 - e^2)
            ck(L(S,s)-U(e,x)>=U(U(B,tUsed),U(x,sinH(e))));
            const val=H(4n*H(S,s)-3n*D(e,x),sinL(e));
            end=max(end,val);
        }
        return U(end-3n*D(D(B,tUsed),x),U(x,U(x,x)));
    }
    const uncut=[raw(r,S),raw(R,S)];
    if(!k||w<U(B,R))return uncut;
    const z=root(H(hi,S-hi))+1n;
    const cut=H(U(k,A)+U(z,W),D(r,k+D(z,B)));
    if(cut>=S)return uncut;
    function improved(s){
        function top(x){
            const a=D(k,x-H(A,s)),b=H(W,s)-D(B,x);
            ck(a>=0n&&b>=0n);
            let best=0n;
            for(let t of [lo,hi]){
                let rad=D(a,a)-U(t,U(b,b));
                if(rad<0n)rad=0n; // feasibility follows from the cut
                best=max(best,H(U(S-t,W),s)-root(D(S-t,rad)));
            }
            return best;
        }
        let cc=U(cut,cut);
        return raw(s,cut)+U(S-cut,U(S+2n*cut+3n*cc,top(cut))+U(3n*S+2n*cut+cc,top(S)));
    }
    const result=[improved(r),improved(R)];
    return result[0]+result[1]<uncut[0]+uncut[1]?result:uncut;
}
function cap(d){
    let c=792600n;
    if(split==="4"){
        if(d>200000n)return -div(-S-d,2n);
        return U(c,U(d,c)+U(sinH(d),sinH(c)));
    }
    if(split==="5"){
        if(d>550000n)return -div(-2n*S-d,3n);
        return -div(-U(S+c,U(d,c)+U(sinH(d),sinH(c))),2n);
    }
    if(d>600000n)return -div(-3n*S-d,4n);
    return -div(-U(2n*S+c,U(d,c)+U(sinH(d),sinH(c))),3n);
}
function checkBox(l,h,factor=8n){
    let [u,v,p,rho,lo]=l,[A,V,P,rmax,hi]=h;
    if(u<0n)ck(u>=-50000n&&A<=0n&&hi<=250000n);
    p=max(p,div(50n*(S+u),143n)); P=min(P,cap(A));
    if(p>P)return null;
    let q=div(D(rho,S+v),2n),Q=-div(-U(rmax,S+V),2n);
    const ma=allowance(max(0n,u),max(0n,A),p,P,u<0n?1210000n:1299800n,lo,hi,u);
    const mb=allowance(v,V,q,Q,split==='6'?kB(v,V,rho):0n,lo,hi);
    return corners(u,A,v,V,lo,hi,p,P,q,Q,ma,mb,factor);
}
function corners(u,A,v,V,lo,hi,p,P,q,Q,ma,mb,factor,cb=0n){
    const a=arm(u,A,1,3,lo,hi),b=arm(v,V,-1,5,lo,hi);
    const g=geo(a,b,cb),top=rows(g,P,Q);
    const {N,w}=tangent(top.h);
    let minimum=null;
    for(let i of [1,0])for(let j of [1,0]){
        const x=i?P:p,y=j?Q:q;
        const r=i&&j?top:rows(g,x,y);
        let gap=N-factor*(ma[i]+mb[j]);
        for(let k=0;k<n;k++)gap+=D(w[k],top.h[k]-r.h[k]);
        if(gap<=0n)gap+=credit(b,y,r.b,r.a,r.base,w);
        if(gap<=0n)gap+=credit(a,x,r.a,r.b,r.base,w);

        if(gap<=0n)return gap;
        minimum=minimum===null?gap:min(minimum,gap);
    }
    return minimum;
}
function prove(left,right,mode='main',g0=0n,g1=100000n,vmin=100000n,ca=0n,cb=0n){
    let nodes=0n,leaves=0n,empty=0n,least=null;
    const weights=mode==='side'?[18n,25n,2n]:[10n,10n,4n,6n,5n];
    function visit(a,b){
        nodes++;
        const gap=mode==='side'?oneSide(a,b,ca,cb):checkBox(a,b);
        if(gap===null||gap>0n){
            leaves++;
            if(gap===null)empty++;
            else least=least===null?gap:min(least,gap);
            return;
        }
        let best=0n,j=0;
        for(let i=0;i<weights.length;i++){
            const z=(b[i]-a[i])*weights[i];
            if(z>best){best=z;j=i;}
        }
        const m=div(a[j]+b[j],2n);
        if(m<=a[j])throw Error("unresolved "+a+" to "+b);
        let c=b.slice(),d=a.slice();
        c[j]=d[j]=m;
        visit(a,c);
        visit(d,b);
    }
    if(mode==='side')visit([left,vmin,g0],[right,800000n,g1]);
    else visit([left,100000n,div(50n*(S+left),143n),800000n,g0],
          [right,800000n,cap(right),S,g1]);
    ck(nodes+1n===2n*leaves&&least>0n);
    return [left,right,nodes,leaves,empty,least].join(" ");
}

// Check the derivative signs for the two shorter A prefixes.
{
    const c=792600n;
    for(const [m,d] of [[0n,200000n],[1n,550000n],[2n,600000n]]){
        ck((m*S+2n*c)*d*sinH(c) <
           (m*S*c+2n*c*c-S*S)*sinL(d));
    }
}
ck(3n*89800n**2n*(S*S-50000n**2n)>4n*50000n**2n*S*S);
ck(792600n**2n*S*S>1299800n**2n*(S*S-792600n**2n));
// Additional angular ranges in the e,b meridian. F=x+t y.
function tilted(h,t){
    let N=0n,w=Array(n).fill(0n);
    for(let i=0;i<n-1;i++){
        const f=S-U(t,ys[i]),g=S-U(t,ys[i+1]);
        if(f<0n||g<0n)continue;
        const a=L(S,h[i]),b=L(S,h[i+1]),d=ys[i+1]-ys[i];
        const m=D(a,f),z=D(b,g);
        const r=D(d,D(a,b)),aa=D(m,m),ab=D(m,z),bb=D(z,z);
        N+=D(r,aa+ab+bb);
        w[i]+=D(D(r,a),3n*aa+2n*ab+bb);
        w[i+1]+=D(D(r,b),aa+2n*ab+3n*bb);
    }
    return {N,w};
}
function prefixFloor(v){
    if(split==="4"){
        const x=div(S+root(div(S+v,2n)),2n);
        return D(800000n,D(x,x));
    }
    let l=S/2n,h=S;
    while(h-l>1n){
        const x=div(l+h,2n);
        if(4n*x**3n-3n*x*S*S<=v*S*S)l=x;
        else h=x;
    }
    return D(780000n,D(l,D(l,l)));
}
function oneSide(a,h,ca,cb){
    const [u,v,g]=a,[A,V,Gmax]=h;
    const P=join?upper(A,split==="4"?2:3,ca):prefix?G(split==="4"?2:3,A,S):free?-div(-3n*S-A,4n):cap(A);
    if(!join&&!prefix&&!free&&P<div(50n*(S+u),143n))return null;
    const hi=sinH(max(0n,max(u,-A))),lo=sinL(max(abs(u),abs(A)));
    const l=D(g,g<0n?hi:lo),r=U(Gmax,Gmax>0n?hi:lo);
    function make(d,x,y,k){
        function length(z){return root(S+U(z,z))+1n;}
        function support(i,j,pre=false){
            return G(pre?k-1:k,max(max(U(i,x),U(i,y)),max(U(j,x),U(j,y)))-d,length(max(abs(i),abs(j))));
        }
        return {length,support};
    }
    const ac=make(u,l,r,3),bc=make(v,sinL(V),sinH(v),5);
    const q=join||prefix?prefixFloor(v):free?L(S,3n*G(5,-v,S)):div(2n*(S+v),5n);
    const Q=join?upper(V,split==="4"?4:3,cb):prefix?G(split==="4"?4:3,V,S):free?G(4,V,S):-div(-S-V,2n);
    if(q>Q)return null;
    const z=geo(ac,bc,cb),top=rows(z,P,Q),bottom=rows(z,P,q);
    const W=sinL(V);
    for(const t of [250000n,200000n,300000n,150000n,350000n,400000n,180000n]){
        const den=D(t,S-H(U(t,V),W));
        if(den<=0n)continue;
        const {N,w}=tilted(top.h,t);
        let least=null;
        for(const s of [Q,q]){
            const row=s===Q?top:bottom;
            const m=S+U(t,H(H(S,s)-v,W));
            const m2=U(m,m);
            let gap=N-8n*H(U(m2,m2),den);
            for(let j=0;j<n;j++) gap+=D(w[j],top.h[j]-row.h[j]);
            if(gap<=0n)gap+=credit(bc,s,row.b,row.a,row.base,w);
            if(gap<=0n)gap+=credit(ac,P,row.a,row.b,row.base,w);
            least=least===null?gap:min(least,gap);
            if(gap<=0n)break;
        }
        if(least>0n)return least;
    }
    return -1n;
}

function test(u,A,v,V,lo,hi,strong){
    const short=split==="4";
    const p=div(50n*(S+u),143n);
    let P=short?G(2,A,S):cap(A);
    if(strong&&A<=(short?280000n:550000n)){
        P=min(P,U(short?800000n:900000n,U(800000n,A)+U(600000n,sinH(A))));
    }
    const q=prefixFloor(v),m=short?2n:1n;
    const Q=min(G(short?4:3,V,S),
        U(-div(-m*S-800000n,m+1n),U(800000n,V)+U(600000n,sinH(V))));
    if(p>P||q>Q)return null;
    const ma=allowance(u,A,p,P,strong?1333333n:short?0n:1299800n,lo,hi);
    const mb=allowance(v,V,q,Q,1333333n,lo,hi);
    return corners(u,A,v,V,lo,hi,p,P,q,Q,ma,mb,8n);
}
function upper(d,j,c){
    let r=G(j,d,S);
    if(c===0n||d>=c)return r;
    const m=BigInt(j-2);
    if((m*S+2n*c)*d*sinH(c)>(m*S*c+2n*c*c-S*S)*sinL(d))return r;
    return min(r,U(-div(-m*S-c,m+1n),U(c,d)+U(sinH(c),sinH(d))));
}
function rect(u,A,v,V,lo,hi,ca,cb){
    const short=split==="4";
    const p=short?D(390000n,S+u):D(770000n,L(prefixFloor(u),780000n)),P=upper(A,short?2:3,ca);
    const q=prefixFloor(v),Q=upper(V,short?4:3,cb);
    if(p>P||q>Q)return null;
    const ma=allowance(u,A,p,P,L(ca,sinH(ca)),lo,hi);
    const mb=allowance(v,V,q,Q,L(cb,sinH(cb)),lo,hi);
    return corners(u,A,v,V,lo,hi,p,P,q,Q,ma,mb,8n,cb);
}
function narrow(um,vm,tm,strong,ca=0n,cb=0n,ua=0n,va=0n){
 let nodes=0n,empty=0n,leaves=0n,least=null;
 function visit(l,h){
    nodes++;

    const gap=span?rect(l[0],h[0],l[1],h[1],l[2],h[2],ca,cb):test(l[0],h[0],l[1],h[1],l[2],h[2],strong);
    if(gap===null||gap>0n){
        leaves++;
        if(gap===null)empty++;
        else least=least===null?gap:min(least,gap);
        return;
    }
    let j=0,best=0n;
    for(let i=0;i<3;i++){
        const w=(h[i]-l[i])*[5n,10n,7n][i];
        if(w>best){j=i;best=w;}
    }
    const m=div(l[j]+h[j],2n);
    if(m<=l[j])throw Error("unresolved "+l+" to "+h);
    let a=h.slice(),b=l.slice();
    a[j]=b[j]=m;
    visit(l,a);visit(b,h);
 }
 visit([ua,va,0n],[um,vm,tm]);
 ck(nodes+1n===2n*leaves&&least>0n);
 if(span)console.log([ca,cb,ua,um,va,vm,nodes,leaves,empty,least].join(" "));
 else console.log([um,vm,tm,nodes,leaves,empty,least].join(" "));
}
// Ordered joint terminal and penultimate credit. Slopes are in the
// short arm sign convention. All vector sums retain the full scale.
function pairCredit(k,d,Dmax,sign,r,own,other,early,w){
    const W=sinH(d),w0=sinL(Dmax);
    const ids=[];
    let budget=0n;
    for(let i=0;i<n;i++){
        const y=BigInt(sign)*ys[i],dot=U(y,y<0n?w0:W)-d;
        const pre=k===3?max(0n,dot):G(3,dot,stretch(y));
        const c=max(early[i],max(other[i],U(r,pre)));
        if(w[i]>0n&&own[i]>c){
            ids.push([w[i],y,c]);
            budget+=D(w[i],own[i]-c);
        }
    }
    function data(x,y){
        const z=-div(-y,S);
        const dot=U(z,z<0n?w0:W)-D(x,d);
        const a=-div(-abs(y),S);
        const sq=U(x,x)+U(1000001n,U(a,a));
        return [dot,sq,root(sq)+1n];
    }
    const list=[[0n,0n,0n,-1,-1,0n,0n,0n]];
    for(let i=0;i<ids.length;i++){
        let x=0n,y=0n,c=0n;
        for(let j=i;j<ids.length;j++){
            const [v,t,b]=ids[j];
            x+=v;y+=v*t;c+=D(v,b);
            const [dot,,len]=data(x,y);
            list.push([x,y,c,i,j,U(r,G(k,dot,len)),U(r,G(k-1,dot,len)),len]);
        }
    }
    let extra=0n;
    for(const [x,y,c,i,j,single,,lambda] of list){
        for(const [a,b,e,l,h,,pre] of list){
            if(i>=0&&l>=0&&l<=j&&i<=h)continue;
            let gain=single+pre-c-e;
            if(gain<=extra)continue;
            if(x&&a){
                const [dot,sq]=data(x+2n*a,y+2n*b);
                for(const [slope,intercept] of dual[k]){
                    const shift=U(lambda,slope);
                    const z2=sq+U(shift,shift)+2n*U(dot,shift);
                    const len=root(z2)+1n;
                    const bound=G(k-1,dot+shift,len)+U(lambda,intercept+2n)+1n;
                    gain=min(gain,-div(-U(r,bound),2n)-c-e);
                    if(gain<=extra)break;
                }
            }
            extra=max(extra,gain);
        }
    }
    return max(0n,budget-extra);
}
function dualGrid(k){
    const grid=[];
    for(let j=100n;j>=(k===3?5n:71n);j--){
        const z=j*10000n;
        if(k===3)grid.push([H(S,2n*z),z/2n]);
        else {
            const den=8n*z**3n-4n*z*S*S;
            grid.push([-div(-(S**4n),den),-div(-(4n*z**6n-z**4n*S*S),den*S*S)]);
        }
    }
    return grid;
}
const dual={3:dualGrid(3),5:dualGrid(5)};
function stretch(y){return root(S+U(1000001n,U(y,y)))+1n;}
// Upper bound for the ideal meridian half width and positive moment.
// Each linear strip uses the SAME constraint at both endpoints.
function strip(d,A,r,t,first){
    const W=sinH(d),w=sinL(A),k=1333333n;
    const raw=x=>H(H(S,r)-D(x,x<0n?A:d),w);
    const cone=x=>H(W,r)+U(k,H(A,r)-x);
    ck(L(d,w)<k&&H(A,w)<k);
    ck(raw(-S)<3n*S&&3n*abs(t)<S);
    const a=min(S,L(2n*r,U(800000n,A)+U(600000n,W))-800000n);
    const h=L(L(r,900000n)-U(800000n,A),W);
    if(first){
        ck(h>0n&&a>0n);
        const g=U(800000n,A)+U(600000n,W);
        ck(D(2n*r,L(4n*w,3n*S)-A)>U(g,g));
        ck(w>U(800000n,U(r,H(2n*S,3240000n))+A));
    }
    function limit(x){
        if(!first||x<850000n)return 5n*S;
        let lo=0n,hi=D(800000n,x);
        function works(y){
            const z=D(800000n,x)+D(h,y);
            const sq=U(x,x)+U(y,y)-D(z,z);
            return D(a,z)-U(sinH(a),root(max(0n,sq))+1n)>2n*S-x;
        }
        if(!works(hi))return 5n*S;
        while(hi-lo>1n){
            const m=div(lo+hi,2n);
            if(works(m))hi=m;else lo=m;
        }
        return hi;
    }
    let sum=0n;
    const step=2500n;
    let lv=limit(-S);
    for(let x=-S;x<S;x+=step){
        const X=x+step,rv=limit(X);
        let best=null;
        for(const [y,Y] of [[raw(x),raw(X)],[cone(x),cone(X)],[lv,rv]]){
            if(y===5n*S||Y===5n*S)continue;
            ck(y>=0n&&Y>=0n);
            const f=x*S+t*y,g=X*S+t*Y;
            if(t<0n&&(f<0n||g<0n)){best=0n;break;}
            const b=max(f,0n),c=max(g,0n);
            const val=(b+c)*(b*b+c*c);
            if(best===null||(t>0n?val<best:val>best))best=val;
        }
        sum+=step*best;
        lv=rv;
    }
    return sum;
}
function central(l,h){
    const [u,v,p,q]=l,[A,V,P,Q]=h;
    const tilt=split==="4"?-250000n:-90000n;
    const aa=arm(u,A,1,3,0n,1n),bb=arm(v,V,-1,5,0n,1n);
    const g=geo(aa,bb,800000n),top=rows(g,P,Q);
    const {N,w}=tilted(top.h,tilt);
    const a=pairCredit(3,u,A,1,P,top.a,top.b,g.e,w);
    const b=pairCredit(5,v,V,-1,Q,top.b,top.a,g.e,w);
    const save=a+b;
    ck(5n*save<4n*N);
    const lower=div(N*(4n*N)**4n,(4n*N-save)**4n);
    const first=split==="5";
    const m=strip(v,V,q,-tilt,first)-strip(u,A,p,tilt,first);
    const upper=-div(-m*(S+30n)**4n,(-tilt)*S**9n);
    return [N,a,b,lower,upper,lower-8n*upper];
}
if(paired){
    const box=split==="4"?[450000n,450000n,720000n,830000n]:[450000n,450000n,800000n,800000n];
    const delta=split==="4"?5000n:180n;
    for(const z of [0n,delta]){
        const result=central(box.map(x=>x-z),box.map(x=>x+z));
        console.log([z,...result].join(" "));
        ck(result[5]>0n);
    }
}else if(join){
    for(const [ca,cb,start,end,g] of [
        [910000n,910000n,0n,850000n,-400000n],
        [0n,850000n,730000n,880000n,-400000n],
        [0n,850000n,880000n,930000n,-750000n]
    ]){
        console.log("side "+cb+" "+g+" "+prove(start,S,"side",g,S,0n,ca,cb));
        if(end!==880000n)console.log("side "+cb+" "+(-S)+" "+prove(end,S,"side",-S,S,0n,ca,cb));
        narrow(end,800000n,div(S+g,2n),false,ca,cb,start);
    }
}else if(span){
    const four=split==="4";
    const cases=[
        [910n,910n,0n,0n,800n],
        [0n,850n,730n,0n,800n],
        [0n,800n,600n,0n,240n],
        [0n,800n,0n,0n,50n],
        [0n,850n,0n,0n,130n],
        [0n,910n,0n,0n,four?400n:260n],
        [0n,0n,750n,750n,800n]
    ];
    for(const [a,b,u,v,V] of cases)
        narrow(850000n,V*1000n,100000n,false,a*1000n,b*1000n,u*1000n,v*1000n);
}else if(opposed){
    for(const [m,z] of [[0n,280000n],[1n,550000n],[2n,140000n]])
        ck((m*S+1600000n)*600000n*z<=(800000n*m+280000n)*S*sinL(z));
    ck(3n*1333333n<4n*S);
    narrow(850000n,split==="4"?100000n:110000n,100000n,false);
    narrow(850000n,split==="4"?140000n:120000n,100000n,true);
}else if(control){
    const l=[0n,100000n,349650n,800000n,0n],h=[100000n,187500n,494088n,900000n,100000n];
    if(geometry){l[2]=494088n;h[2]=638526n;}
    ck(checkBox(l,h)>0n);
    if(geometry)l[3]=500000n;
    const gap=checkBox(l,h,geometry?8n:30n);
    ck(gap!==null);
    if(gap<=0n){
        console.error("UNRESOLVED "+(geometry?"rho_min=0.50 ":"30M ")+l+" to "+h+" gap="+gap);
        process.exitCode=1;
    }else throw Error("unexpected control pass");
}else if(prefix){
    const boxes=split==="4"?
        [[150000n,0n],[200000n,-100000n],[300000n,-300000n],[400000n,-400000n],[500000n,-600000n],[600000n,-700000n]]:
        [[300000n,0n],[400000n,-100000n],[500000n,-200000n]];
    for(const [v,g] of boxes) console.log("prefix "+v+" "+g+" "+prove(0n,S,"side",g,S,v));
}else if(free){
    const boxes=split==="5"?
        [[990000n,400000n,-S],[950000n,600000n,-S],[800000n,400000n,0n],[750000n,500000n,0n]]:
        [[950000n,700000n,-S],[900000n,750000n,-S],[800000n,700000n,0n],[750000n,750000n,0n]];
    for(const [u,v,g] of boxes){
        ck(3n*G(3,-u,S)<S);
        console.log("free "+v+" "+g+" "+prove(u,S,"side",g,S,v));
    }
}else if(process.argv[3]==="angles"){
    for(const [left,right,g] of [[-450000n,-50000n,-800000n],[-50000n,0n,-500000n],[0n,850000n,0n],[850000n,S,-800000n]]){
        console.log("side "+g+" "+prove(left,right,"side",g,S));
    }console.log("shear 100000 250000 "+prove(-50000n,0n,"tilt",100000n,250000n));
    for(let i=0n;i<9n;i++){
        console.log("shear 100000 500000 "+prove(i*100000n,min(850000n,(i+1n)*100000n),"tilt",100000n,500000n));
    }
}else{
    for(let i=0n;i<7n;i++)console.log(prove(i*100000n,min(650000n,(i+1n)*100000n)));
}
