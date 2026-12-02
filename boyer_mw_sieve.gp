forms=[97633*x^2-286310*x+83521,-40967*x^2-113830*x+222121,-96575*x^2+325410*x+277729,-138071*x^2+192030*x+319225,-179567*x^2+58650*x+360721];
imagex(f,t,p)={my(v=subst(f,x,t));if(!v,return(p));lift(subst(deriv(f),x,t)^2/(4*v)-subst(deriv(deriv(f)),x,t)/3)};
rev(f,n)=Polrev(vector(n+1,k,polcoef(f,n+1-k)));
sieve(i,j,k)={
  my(f=forms[i]*forms[j],a=polcoef(f,4),b=polcoef(f,3),c=polcoef(f,2),d=polcoef(f,1),e=polcoef(f,0));
  my(iv=12*a*e-3*b*d+c^2,jv=72*a*c*e+9*b*c*d-27*a*d^2-27*b^2*e-2*c^3);
  my(E=ellinit([-iv/3,-jv/27]),rk=ellrank(E,2),gen,tors=elltors(E),ts=[[0]],M=120,alive,used=List());
  if(rk[1]!=2 || rk[2]!=2 || #rk[4]!=2,error("rank"));gen=ellsaturation(E,rk[4],23);
  for(z=1,#tors[2],ts=concat(vector(tors[2][z],h,vector(#ts,s,elladd(E,ts[s],ellmul(E,tors[3][z],h-1))))));
  alive=matrix(#ts,M^2,r,s,1);
  forprime(p=5,20000,
    if(!Mod(E.disc,p) || denominator([gen,ts])%p==0,next);
    my(ep=ellinit([E.a4,E.a6],p),card=ellcard(ep));if(vecmax(factor(card)[,1])>=23,next);
    my(g1=gen[1]*Mod(1,p),g2=gen[2]*Mod(1,p),o1=ellorder(ep,g1),o2=ellorder(ep,g2),good=vector(p+1),fp=f*Mod(1,p));if(M%o1 || M%o2,next);
    for(t=0,p,my(arg=Mod(t,p));
      if(prod(z=1,3,issquare(if(t==p,Mod(polcoef(forms[[i,j,k][z]],2),p),subst(forms[[i,j,k][z]],x,arg)))),
        my(xx=if(t==p,imagex(rev(fp,4),Mod(0,p),p),imagex(fp,arg,p)));good[xx+1]=1));
    for(r=1,#ts,my(base=if(#ts[r]==1,[0],ts[r]*Mod(1,p)),res=matrix(o1,o2));
      for(n=1,o1,my(pt=base);for(m=1,o2,res[n,m]=good[1+if(#pt==1,p,lift(pt[1]))];pt=elladd(ep,pt,g2));base=elladd(ep,base,g1));
      for(n=0,M-1,for(m=0,M-1,if(!res[n%o1+1,m%o2+1],alive[r,n*M+m+1]=0))));
    listput(used,p);if(!vecsum(alive*vectorv(M^2,z,1)),break));
  print("mask ",[i,j,k]," modulus ",M," primes ",Vec(used)," surviving classes ",vecsum(alive*vectorv(M^2,z,1)));
};
sieve(1,3,2);sieve(1,4,2);sieve(1,3,4);sieve(2,4,3);sieve(2,4,5);
