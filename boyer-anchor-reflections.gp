good(F,t)={my(v=apply(f->subst(f,x,t),F));#Set(v)==9 && sum(j=1,9,issquare(v[j]))>=7}
reflection(F,U,pivot)={
  my(s=if(pivot,polcoef(U[pivot],1),1),c=if(pivot,polcoef(U[pivot],0),0),V=if(pivot,vector(4,j,if(j==pivot,x,my(a=polcoef(U[j],1)/s);a+(polcoef(U[j],0)-a*c)*x)),U));
  if(pivot && good(F,-c/s),error("candidate at pivot",[F,-c/s]));
  if(vecmin(apply(poldegree,V))<1,return(-1));
  my(roots=apply(f->-polcoef(f,0)/polcoef(f,1),V),K=prod(j=1,4,pollead(V[j])));
  if(#Set(roots)<4,return(-1));
  my(mid=vecsum(roots)/4,dist=Set(apply(r->(r-mid)^2,roots)));if(#dist!=2 || dist[1]==0,return(-1));
  my(a=K*dist[1],b=K*dist[2],E=ellinit([0,-a-b,0,a*b,0]),upper=ellrank(E)[2]);if(upper,return(upper));
  my(T=elltors(E));for(i=0,T[2][1]-1,for(j=0,T[2][2]-1,my(P=elladd(E,ellmul(E,T[3][1],i),ellmul(E,T[3][2],j)),root);
    if(#P==1,next);if(!issquare(P[1]/K,&root),next);forstep(sign=-1,1,2,my(z=mid+sign*root);if(pivot && !z,next);my(t=if(pivot,(1/z-c)/s,z));if(good(F,t),error("candidate",[F,t])))));
  0
}
anchors(d,kind)={
  my(F=vector(9,i,my(a=(i-1)\3,b=(i-1)%3);1+d*a+x*(b-if(kind==2,a,kind))),off=select(i->poldegree(F[i])==1,[1..9]),classified=List());
  for(mask=1,63,if(hammingweight(mask)!=4,next);my(U=apply(i->F[off[i]],select(i->bittest(mask,i-1),[1..6])),r=select(v->v>=0,vector(5,j,reflection(F,U,j-1))));if(#r,listput(classified,[mask,vecmin(r)])));
  print([d,kind,Vec(classified)])
}
forstep(d=24,840,816,for(kind=0,2,anchors(d,kind)))
