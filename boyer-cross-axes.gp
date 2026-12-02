rel(v)=[v[3]+v[1]-2*v[2],v[5]+v[1]-v[2]-v[4],v[6]+v[1]-2*v[4],v[7]+2*v[1]-v[2]-2*v[4]];
had(v,w)=vector(7,j,v[j]*w[j]);
cross3(v,w)=[v[2]*w[3]-v[3]*w[2],v[3]*w[1]-v[1]*w[3],v[1]*w[2]-v[2]*w[1]];
axis(t,levels,mask)={my(rr=[t^2-2*t-1,t^2+1,t^2+2*t-1],seen=[],pos=0,z=vector(7));for(j=1,7,my(l=levels[j],s=1);if(setsearch(seen,l),s=(-1)^bittest(mask,pos);pos++,seen=setunion(seen,[l]));z[j]=s*rr[l]);return(z)};
roots1(f,t)={my(ff=factor(f));return(Set(select(v->v!=oo,vector(matsize(ff)[1],i,my(z=ff[i,1]);if(poldegree(z,t)==1,-polcoef(z,0,t)/polcoef(z,1,t),oo)))))};
minors(m)=vector(4,k,matdet(matrix(3,3,i,j,m[if(i<k,i,i+1),j])));
q=[23,205,289,373,425,527,565];la=[1,1,1,2,2,3,3];lb=[1,2,3,1,2,1,2];
matrix3(p,r)=Mat([rel(had(p,q))~,rel(had(p,r))~,rel(had(q,r))~]);
at(v,t,val)=if(val==oo,vector(#v,i,polcoef(v[i],2,t)),subst(v,t,val));
stats=[0,0,0];hits=[];
inspect(p,r)={
  my(m=matrix3(p,r));if(matrank(m)>2,return());stats[1]++;
  if(#Set(apply(abs,p))!=1||#Set(apply(abs,r))!=1,error("nonconstant seed"));
  if(matrank(m)<2,if(p*r[1]!=r*p[1],error("independent rank-one"));stats[2]++;return());
  my(k=matker(m)[,1],aa=k[1],bb=k[2],cc=k[3]);if(!aa*bb*cc,return());my(pt=aa*bb*p+aa*cc*q+bb*cc*r);if(!vecmax(apply(abs,pt)),return());stats[3]++;
  my(sq=had(pt,pt));if(rel(sq)!=[0,0,0,0],error("quadrics"));my(da=sq[4]-sq[1],db=sq[2]-sq[1],cen=sq[1]+da+db);
  if(#Set([0,abs(da),abs(db),abs(da+db),abs(da-db)])==5,hits=setunion(hits,[[cen,min(abs(da),abs(db)),max(abs(da),abs(db))]/gcd([cen,da,db])]));
};
fiber(p,r,t)={my(f=gcd(minors(matrix3(p,r))));if(!f,error("whole fiber"));foreach(roots1(f,t),val,inspect(subst(p,t,val),subst(r,t,val)))};
trial(a,b)={
  my(p=axis(x,la,a),r=axis(y,lb,b),fs=minors(matrix3(p,r)));
  my(el=0);for(i=1,3,for(j=i+1,4,el=gcd(el,polresultant(fs[i],fs[j],x))));
  if(!el,error("common component"));foreach(roots1(el,y),val,fiber(p,at(r,y,val),x));
  fiber(at(p,x,oo),r,y);fiber(p,at(r,y,oo),x);inspect(at(p,x,oo),at(r,y,oo));
};
for(a=0,15,for(b=0,15,trial(a,b)));print([stats,hits]);
