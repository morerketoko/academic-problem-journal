read("boyer-cross-axes.gp");
pieces=[0,0];visits=[0,0,0];parallelhits=[];
verify(p,r)={
  my(m=matrix3(p,r),d=matrank(m));if(d>2,return());visits[1]++;
  if(d<2,if(p*r[1]!=r*p[1],error("independent rank-one seeds"));visits[2]++;return());
  my(k=matker(m)[,1],aa=k[1],bb=k[2],cc=k[3]);if(!aa*bb*cc,return());my(pt=aa*bb*p+aa*cc*q+bb*cc*r);if(pt==vector(7),return());visits[3]++;
  my(sq=had(pt,pt));if(rel(sq)!=vector(4),error("invalid fourth point"));my(da=sq[4]-sq[1],db=sq[2]-sq[1],cen=sq[1]+da+db);
  if(#Set([0,abs(da),abs(db),abs(da+db),abs(da-db)])==5,parallelhits=setunion(parallelhits,[[cen,min(abs(da),abs(db)),max(abs(da),abs(db))]/gcd([cen,da,db])]));
};
checkgraph(p,r,g)={
  if(poldegree(g,x)!=1,error("not a graph"));my(t=-polcoef(g,0,x)/polcoef(g,1,x),pp=subst(p,x,t),m=matrix3(pp,r));
  if(matrank(m)<2,if(pp*r[1]!=r*pp[1],error("unexplained rank-one graph"));pieces[1]++;return());
  my(k=0);for(i=1,3,for(j=i+1,4,my(v=cross3(Vec(m[i,]),Vec(m[j,])));if(v!=[0,0,0],k=v;break(2))));
  my(aa=k[1],bb=k[2],cc=k[3],pt=aa*bb*pp+aa*cc*q+bb*cc*r);
  if(!aa*bb*cc||pt==vector(7)||had(pt,pt)*q[1]^2!=had(q,q)*pt[1]^2,error("unexpected generic residual"));pieces[2]++;
  foreach(roots1(numerator(aa),y),val,if(subst(denominator(t),y,val),verify(subst(pp,y,val),subst(r,y,val))));
};
border(p,r,t)={my(h=gcd(minors(matrix3(p,r))));if(!h,error("full border"));foreach(roots1(h,t),val,verify(subst(p,t,val),subst(r,t,val)))};
parallelcase(l,a,b)={
  my(p=axis(x,l,a),r=axis(y,l,b),fs=minors(matrix3(p,r)),g=gcd(fs));if(!g,error("all minors vanish"));
  my(ff=factor(g));for(j=1,matsize(ff)[1],checkgraph(p,r,ff[j,1]));fs=vector(4,j,fs[j]/g);
  my(el=0);for(i=1,3,for(j=i+1,4,el=gcd(el,polresultant(fs[i],fs[j],x))));if(!el,error("unresolved resultant"));
  foreach(roots1(el,y),val,my(h=gcd(subst(fs,y,val)));if(!h,error("vertical component"));foreach(roots1(h,x),raw,verify(subst(p,x,raw),subst(r,y,val))));
  border(at(p,x,oo),r,y);border(p,at(r,y,oo),x);verify(at(p,x,oo),at(r,y,oo));
};
foreach([la,lb],l,for(a=0,15,for(b=a,15,parallelcase(l,a,b))));print([pieces,visits,parallelhits]);
