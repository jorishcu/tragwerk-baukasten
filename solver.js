// SOLVER-START
const SUPA={fest:2,los:1,einsp:3,pf:2};
const GP=[-Math.sqrt(.6),0,Math.sqrt(.6)],GW=[5/9,8/9,5/9];
function localK(EA,EI,L){
  const a=EA/L,b=12*EI/L**3,c=6*EI/L**2,d=4*EI/L,e=2*EI/L;
  return [[a,0,0,-a,0,0],[0,b,c,0,-b,c],[0,c,d,0,-c,e],[-a,0,0,a,0,0],[0,-b,-c,0,b,-c],[0,c,e,0,-c,d]];
}
function condense(k,fe,rel){
  const r=[0,1,2,3,4,5].filter(i=>!rel.includes(i));
  let inv;
  if(rel.length===1){inv=[[1/k[rel[0]][rel[0]]]]}
  else{const a=k[rel[0]][rel[0]],b=k[rel[0]][rel[1]],c=k[rel[1]][rel[0]],d=k[rel[1]][rel[1]],det=a*d-b*c;inv=[[d/det,-b/det],[-c/det,a/det]]}
  const K=[0,1,2,3,4,5].map(()=>new Array(6).fill(0)),F=new Array(6).fill(0);
  for(const i of r){
    let fs=fe[i];
    for(let p=0;p<rel.length;p++)for(let q=0;q<rel.length;q++)fs-=k[i][rel[p]]*inv[p][q]*fe[rel[q]];
    F[i]=fs;
    for(const j of r){
      let s=k[i][j];
      for(let p=0;p<rel.length;p++)for(let q=0;q<rel.length;q++)s-=k[i][rel[p]]*inv[p][q]*k[rel[q]][j];
      K[i][j]=s;
    }
  }
  return [K,F];
}
function loadDir(ld,c,s){
  if(ld.dir==='perp')return [0,-1];
  const g=ld.dir==='horiz'?[1,0]:[0,-1];
  return [g[0]*c+g[1]*s,-g[0]*s+g[1]*c];
}
function rotT(c,s){
  const T=[0,1,2,3,4,5].map(()=>new Array(6).fill(0));
  for(const o of [0,3]){T[o][o]=c;T[o][o+1]=s;T[o+1][o]=-s;T[o+1][o+1]=c;T[o+2][o+2]=1}
  return T;
}
function memAt(md,x){
  const f=md.f;let N=-f[0],Q=f[1],M=-f[2]+f[1]*x;
  for(const l of md.lds){
    if(x<=l.s1)continue;
    const e=Math.min(x,l.s2),Ls=e-l.s1;if(Ls<1e-12)continue;
    const qe=l.q1+(l.q2-l.q1)*Ls/(l.s2-l.s1),X=x-l.s1;
    const Rr=(l.q1+qe)/2*Ls,Mo=l.q1*(X*Ls-Ls*Ls/2)+(qe-l.q1)/Ls*(X*Ls*Ls/2-Ls**3/3);
    N-=Rr*l.lx;Q+=Rr*l.ly;M+=Mo*l.ly;
  }
  return {N,Q,M};
}
function analyze(md){
  const L=md.L,n=96,xs=new Set([0,L]);
  for(let i=1;i<n;i++)xs.add(L*i/n);
  for(const l of md.lds){xs.add(l.s1);xs.add(l.s2)}
  let qs=0;const m2=n*2,vals=[];
  for(let i=0;i<=m2;i++){const x=L*i/m2,v=md.at(x);vals.push([x,v]);qs=Math.max(qs,Math.abs(v.Q))}
  const tol=1e-7*qs+1e-10;md.ext=[];
  let ls=0,lx=0;
  for(const [x,v] of vals){
    const sg=v.Q>tol?1:v.Q<-tol?-1:0;
    if(sg&&ls&&sg!==ls){
      let a=lx,b=x;
      for(let k=0;k<60;k++){const mm=(a+b)/2,q=md.at(mm).Q;if((q>0)===(ls>0))a=mm;else b=mm}
      const xm=(a+b)/2;md.ext.push({x:xm,M:md.at(xm).M});xs.add(xm);
    }
    if(sg){ls=sg;lx=x}
  }
  md.samp=[...xs].sort((a,b)=>a-b).map(x=>({x,...md.at(x)}));
}
function solveSystem(M){
  const res={ok:false,mech:false,warn:[],react:new Map(),mem:new Map(),info:null,msg:''};
  const byId=new Map(M.nodes.map(n=>[n.id,n]));
  const mems=M.members.filter(m=>byId.has(m.a)&&byId.has(m.b)&&m.a!==m.b);
  if(!mems.length){res.msg='Noch kein Tragwerk: zeichne zuerst Stäbe, dann Lager und Lasten.';return res}
  const used=[],ix=new Map();
  for(const m of mems)for(const id of [m.a,m.b])if(!ix.has(id)){ix.set(id,used.length);used.push(byId.get(id))}
  const nd=used.length*3,K=[];
  for(let i=0;i<nd;i++)K.push(new Float64Array(nd));
  const P=new Float64Array(nd),rigid=new Array(used.length).fill(0),MD=[];
  let relCount=0;
  for(const m of mems){
    const A=byId.get(m.a),B=byId.get(m.b),dx=B.x-A.x,dy=B.y-A.y,L=Math.hypot(dx,dy);
    if(L<1e-9)continue;
    const c=dx/L,s=dy/L;
    const EI=Math.max(+m.EI||+M.EI||1e4,1e-9);
    const EA=M.dehnstarr!==false?EI*1e5:Math.max(+m.EA||2e6,1e-9);
    const pend=m.type==='pendel',rA=pend||!!m.relA||!!A.hinge,rB=pend||!!m.relB||!!B.hinge;
    const ia=ix.get(A.id),ib=ix.get(B.id);
    if(rA)relCount++;else rigid[ia]++;
    if(rB)relCount++;else rigid[ib]++;
    let k=localK(EA,EI,L),fe=new Array(6).fill(0);const lds=[];
    for(const ld of M.loads){
      if(ld.kind!=='q'||ld.member!==m.id)continue;
      let t1=+ld.ta,t2=+ld.tb,q1=+ld.qa,q2=+ld.qb;
      if(t2<t1){[t1,t2]=[t2,t1];[q1,q2]=[q2,q1]}
      const u1=Math.max(0,t1),u2=Math.min(1,t2);if(u2-u1<1e-9)continue;
      const qq=t=>q1+(q2-q1)*(t-t1)/(t2-t1);
      const s1=u1*L,s2=u2*L,qa=qq(u1),qb=qq(u2);
      const [lx,ly]=loadDir(ld,c,s),h=(s2-s1)/2,mid=(s1+s2)/2;
      for(let g=0;g<3;g++){
        const x=mid+h*GP[g],q=qa+(qb-qa)*(x-s1)/(s2-s1),xi=x/L,W=GW[g]*h,px=q*lx*W,py=q*ly*W;
        fe[0]+=px*(1-xi);fe[3]+=px*xi;
        fe[1]+=py*(1-3*xi*xi+2*xi**3);fe[2]+=py*L*(xi-2*xi*xi+xi**3);
        fe[4]+=py*(3*xi*xi-2*xi**3);fe[5]+=py*L*(xi**3-xi*xi);
      }
      lds.push({s1,s2,q1:qa,q2:qb,lx,ly,id:ld.id});
    }
    const rel=[];if(rA)rel.push(2);if(rB)rel.push(5);
    if(rel.length)[k,fe]=condense(k,fe,rel);
    const d=[3*ia,3*ia+1,3*ia+2,3*ib,3*ib+1,3*ib+2],T=rotT(c,s);
    const kt=k.map(r=>[0,1,2,3,4,5].map(j=>r.reduce((a,v,p)=>a+v*T[p][j],0)));
    for(let i=0;i<6;i++){
      let f=0;for(let p=0;p<6;p++)f+=T[p][i]*fe[p];
      P[d[i]]+=f;
      for(let j=0;j<6;j++){let v=0;for(let p=0;p<6;p++)v+=T[p][i]*kt[p][j];K[d[i]][d[j]]+=v}
    }
    MD.push({m,A,B,L,c,s,k,fe,lds,d,T,rA,rB,EI});
  }
  for(const ld of M.loads){
    if(!ix.has(ld.node))continue;const i=3*ix.get(ld.node);
    if(ld.kind==='F'){const a=ld.ang*Math.PI/180;P[i]+=ld.F*Math.cos(a);P[i+1]+=ld.F*Math.sin(a)}
    if(ld.kind==='M')P[i+2]+=+ld.M;
  }
  const fix=new Uint8Array(nd),drop=new Uint8Array(nd),rotN=[];let a=0;
  used.forEach((n,i)=>{
    const sp=n.sup;if(!sp)return;a+=SUPA[sp.type]||0;const b=3*i;
    if(sp.type==='fest'){fix[b]=fix[b+1]=1}
    else if(sp.type==='einsp'){fix[b]=fix[b+1]=fix[b+2]=1}
    else{rotN.push([b,+sp.angle||0]);fix[b+1]=1;if(sp.type==='pf')fix[b+2]=1}
  });
  let k0=0;
  used.forEach((n,i)=>{
    if(rigid[i]===0&&!fix[3*i+2]){drop[3*i+2]=1;k0++;
      if(Math.abs(P[3*i+2])>1e-12)res.warn.push('Ein Einzelmoment sitzt direkt auf einem Gelenk und kann nicht übertragen werden. Setze es neben das Gelenk.')}
  });
  const r=relCount-k0,s=MD.length,k=used.length;
  res.info={a,s,k,r,n:a+3*s-3*k-r};
  const K0=K.map(row=>Float64Array.from(row)),P0=Float64Array.from(P);
  const rotv=ang=>{const t=ang*Math.PI/180;return [Math.cos(t),Math.sin(t),-Math.sin(t),Math.cos(t)]};
  for(const [b,ang] of rotN){
    const [tx,ty,nx,ny]=rotv(ang);
    for(let j=0;j<nd;j++){const u=K[b][j],v=K[b+1][j];K[b][j]=tx*u+ty*v;K[b+1][j]=nx*u+ny*v}
    for(let q=0;q<nd;q++){const u=K[q][b],v=K[q][b+1];K[q][b]=u*tx+v*ty;K[q][b+1]=u*nx+v*ny}
    const u=P[b],v=P[b+1];P[b]=tx*u+ty*v;P[b+1]=nx*u+ny*v;
  }
  const fr=[];for(let i=0;i<nd;i++)if(!fix[i]&&!drop[i])fr.push(i);
  const n=fr.length,A=fr.map(i=>Float64Array.from(fr.map(j=>K[i][j]))),bb=fr.map(i=>P[i]);
  let mx=0;for(let i=0;i<n;i++)mx=Math.max(mx,Math.abs(A[i][i]));
  for(let c=0;c<n;c++){
    let p=c;for(let q=c+1;q<n;q++)if(Math.abs(A[q][c])>Math.abs(A[p][c]))p=q;
    if(!(Math.abs(A[p][c])>1e-11*mx)){
      res.mech=true;
      res.msg=res.info.n<0?`Es fehlen mindestens ${-res.info.n} Bindung${res.info.n<-1?'en':''} (Lager oder steife Ecken), damit das System stabil steht.`:'Das Abzählkriterium ist erfüllt, trotzdem ist das System verschieblich (Ausnahmefall): z. B. drei Gelenke auf einer Geraden oder alle Lagerkräfte durch einen Punkt.';
      return res;
    }
    if(p!==c){[A[p],A[c]]=[A[c],A[p]];[bb[p],bb[c]]=[bb[c],bb[p]]}
    for(let q=c+1;q<n;q++){const f=A[q][c]/A[c][c];if(!f)continue;for(let j=c;j<n;j++)A[q][j]-=f*A[c][j];bb[q]-=f*bb[c]}
  }
  const x=new Float64Array(n);
  for(let i=n-1;i>=0;i--){let sm=bb[i];for(let j=i+1;j<n;j++)sm-=A[i][j]*x[j];x[i]=sm/A[i][i]}
  const u=new Float64Array(nd);fr.forEach((d,i)=>u[d]=x[i]);
  for(const [b,ang] of rotN){const [tx,ty,nx,ny]=rotv(ang),ut=u[b],un=u[b+1];u[b]=tx*ut+nx*un;u[b+1]=ty*ut+ny*un}
  res.u=u;res.ix=ix;
  let sx=0,sy=0,sm=0;
  used.forEach((nn,i)=>{
    if(!nn.sup)return;const b=3*i,Rv=[0,0,0];
    for(let q=0;q<3;q++){let v=-P0[b+q];for(let j=0;j<nd;j++)v+=K0[b+q][j]*u[j];Rv[q]=v}
    const t=nn.sup.type;if(t!=='einsp'&&t!=='pf')Rv[2]=0;
    res.react.set(nn.id,{x:Rv[0],y:Rv[1],m:Rv[2],type:t,angle:+nn.sup.angle||0});
    sx+=Rv[0];sy+=Rv[1];sm+=nn.x*Rv[1]-nn.y*Rv[0]+Rv[2];
  });
  for(const ld of M.loads){
    if(!ix.has(ld.node))continue;const nn=byId.get(ld.node);
    if(ld.kind==='F'){const an=ld.ang*Math.PI/180,fx=ld.F*Math.cos(an),fy=ld.F*Math.sin(an);sx+=fx;sy+=fy;sm+=nn.x*fy-nn.y*fx}
    if(ld.kind==='M'&&!drop[3*ix.get(ld.node)+2])sm+=+ld.M;
  }
  for(const md of MD){
    const ug=md.d.map(i=>u[i]),ul=md.T.map(row=>row.reduce((a,v,j)=>a+v*ug[j],0));
    md.f=md.k.map((row,i)=>row.reduce((a,v,j)=>a+v*ul[j],0)-md.fe[i]);
    md.at=x=>memAt(md,x);
    for(const l of md.lds){
      const gx=l.lx*md.c-l.ly*md.s,gy=l.lx*md.s+l.ly*md.c,h=(l.s2-l.s1)/2,mid=(l.s1+l.s2)/2;
      for(let g=0;g<3;g++){const xx=mid+h*GP[g],q=(l.q1+(l.q2-l.q1)*(xx-l.s1)/(l.s2-l.s1))*GW[g]*h,px=md.A.x+md.c*xx,py=md.A.y+md.s*xx;sx+=q*gx;sy+=q*gy;sm+=px*q*gy-py*q*gx}
    }
    analyze(md);
    res.mem.set(md.m.id,md);
  }
  res.eq={x:sx,y:sy,m:sm};
  res.ok=true;
  return res;
}
// SOLVER-END
if(typeof module!=='undefined')module.exports={solveSystem};
