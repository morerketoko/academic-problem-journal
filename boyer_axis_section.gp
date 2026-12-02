rats(f)={my(fac=factor(f));Set([-polcoef(fac[j,1],0)/polcoef(fac[j,1],1)|j<-[1..matsize(fac)[1]],poldegree(fac[j,1])==1])};
section(h,k)={
  my(q=1+z^2,m=1-z^2,n=2*z,l=m+k*n,L=l^2,B=-4*(h*q^2+k*(m^2-n^2)),C=2*q^2-12*k*m*n);
  my(a2=C,a4=-B^2-4*L^2,a6=2*B^2*L-4*C*L^2,X=-2*L,Y=2*B*l,b2=4*a2,b4=2*a4,b6=4*a6,b8=4*a2*a6-a4^2);
  if(Y^2!=X^3+a2*X^2+a4*X+a6,error("section"));
  my(D=vector(12),bad=Set([]));D[1]=1;D[2]=2*Y;D[3]=3*X^4+b2*X^3+3*b4*X^2+3*b6*X+b8;D[4]=D[2]*(2*X^6+b2*X^5+5*b4*X^4+10*b6*X^3+10*b8*X^2+(b2*b8-b4*b6)*X+b4*b8-b6^2);
  for(j=5,12,my(s=j\2);D[j]=if(j%2,D[s+2]*D[s]^3-D[s-1]*D[s+1]^3,D[s]*(D[s+2]*D[s-1]^2-D[s-2]*D[s+1]^2)/D[2]);if(denominator(D[j])!=1,error("recurrence")));
  for(j=2,12,if(!D[j],error("zero polynomial"));bad=setunion(bad,rats(D[j])));
  my(disc=-b2^2*b8-8*b4^3-27*b6^2+9*b2*b4*b6,ex=setunion(bad,rats(disc)));if(#setminus(ex,[-1,0,1]),error("nonparallel exception"));
  for(v=2,4,my(E=ellinit([0,subst(a2,z,v),0,subst(a4,z,v),subst(a6,z,v)]),p=[subst(X,z,v),subst(Y,z,v)]);for(j=2,12,if(subst(D[j]^2,z,v)!=subst(subst(elldivpol(E,j),x,p[1])^2,z,v)*if(j%2,1,1/(4*p[2]^2)),error("division check"))));
  print([h,k]," torsion candidates ",bad," including singular ",ex);bad};
forstep(k=-1,1,2,for(h=-2,2,if(h,section(h,k))));
