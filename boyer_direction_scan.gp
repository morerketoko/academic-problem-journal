slots=[1,0;0,1;1,1;1,-1];rankcache=Map();
hom(f,u,v)=polcoef(f,0)*v^2+polcoef(f,1)*u*v+polcoef(f,2)*u^2;
localok(fs,p,q)={my(sq=vector(q),ok=0);for(z=0,q-1,sq[1+z^2%q]=1);for(z=0,q-1,if(prod(l=1,3,sq[1+hom(fs[l],z,1)%q]),return(1)));forstep(z=0,q-1,p,if(prod(l=1,3,sq[1+hom(fs[l],1,z)%q]),return(1)));0};
rats(f)={my(fac=factor(f),out=List());for(z=1,matsize(fac)[1],my(g=fac[z,1]);if(poldegree(g)==1,listput(out,-polcoef(g,0)/polcoef(g,1))));Vec(out)};
finite(f)={
  my(a=polcoef(f,4),b=polcoef(f,3),c=polcoef(f,2),d=polcoef(f,1),e=polcoef(f,0),iv=12*a*e-3*b*d+c^2,jv=72*a*c*e+9*b*c*d-27*a*d^2-27*b^2*e-2*c^3);
  my(key=[iv,jv],data);if(!mapisdefined(rankcache,key,&data),my(E=ellinit([-iv/3,-jv/27]),rk=ellrank(E));if(rk[2],data=[0],my(tors=elltors(E),pts=[[0]]);for(z=1,#tors[2],pts=concat(vector(tors[2][z],l,vector(#pts,m,elladd(E,pts[m],ellmul(E,tors[3][z],l-1))))));data=[1,Set([pt[1]|pt<-pts,#pt==2])]);mapput(rankcache,key,data));
  if(!data[1],return([0]));my(ts=Set(rats(f)),nx=3*deriv(f)^2-4*f*deriv(deriv(f)));for(z=1,#data[2],ts=setunion(ts,Set(rats(nx-12*data[2][z]*f))));[1,ts];
};
direction(m,n,q)={
  my(center=q^2*(1+x^2),off1=2*q^2*x,off2=2*(m-n*x)*(n+m*x),local=0,rankzero=0,openm=List(),hits=Set([]),mods=[[2,256],[3,81],[5,125],[7,49],[11,121],[13,169],[17,289],[19,19],[23,23],[29,29],[31,31],[37,37],[41,41],[43,43]]);
  for(i=1,3,for(j=i+1,4,my(ids=[i,j],rest=setminus([1,2,3,4],ids));forstep(rel=-1,1,2,my(ab=matrix(2,2,r,c,slots[ids[r],c])^-1*[off1,rel*off2]~,other=matrix(2,2,r,c,slots[rest[r],c])*ab);
    forstep(s1=-1,1,2,forstep(s2=-1,1,2,my(fs=[center,4*(center+s1*other[1]),4*(center+s2*other[2])],bad=0,done=0);
      for(z=1,#mods,if(!localok(fs,mods[z][1],mods[z][2]),bad=1;break));if(bad,local++;next);
      for(u=1,2,for(v=u+1,3,my(ans=finite(fs[u]*fs[v]));if(!ans[1],next);done=1;
        my(params=concat([[t,1]|t<-ans[2]],[[1,0]]));for(z=1,#params,my(t=params[z]);if(prod(l=1,3,issquare(hom(fs[l],t[1],t[2]))),my(grid=Set(vector(9,idx,hom(center+(((idx-1)\3)-1)*ab[1]+(((idx-1)%3)-1)*ab[2],t[1],t[2]))));if(#grid==9 && sum(l=1,9,issquare(grid[l]))>=7,hits=setunion(hits,[[ids,rel,s1,s2,t]]))));break);if(done,break));
      if(done,rankzero++,listput(openm,[i,j,rel,s1,s2])))))));
  if(local+rankzero+#openm!=48,error("layout count"));print([m,n,q]," local/rank0/open ",[local,rankzero,#openm]," hits ",hits);[local,rankzero,Vec(openm),hits];
};
