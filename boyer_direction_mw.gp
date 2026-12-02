directionmw(m,n,q,modulus,cap)={
  my(cubic=(x-q^2)*(x^2-16*m^2*x+16*m^2*q^2),curve=ellinit([0,polcoef(cubic,2),0,polcoef(cubic,1),polcoef(cubic,0)]),rk=ellrank(curve),tor=elltors(curve),base,alive=matrix(6,modulus,i,j,1),used=0);
  if(m^2+n^2!=q^2||rk[1..2]!=[1,1]||#rk[4]!=1||tor[1]!=2,error("direction hypotheses"));base=ellsaturation(curve,rk[4],vecmax(factor(modulus)[,1])+1)[1];
  forprime(p=7,cap,if((2*m*n*q*curve.disc)%p==0,next);my(ep=ellinit([0,curve.a2,0,curve.a4,curve.a6],p),ex=ellgroup(ep)[1]);if(modulus%ex||denominator(base)%p==0,next);used++;my(g=Mod(1,p)*base,ord=ellorder(ep,g),slots=matrix(3,p+1));
    for(k=0,p,my(v=Mod(if(k==p,1,k),p),w=Mod(k!=p,p),cc=q^2*(w^2+v^2),f=2*q^2*v*w,h=2*(m*w-n*v)*(n*w+m*v));if(!issquare(cc+f+h)||!issquare(cc-f-h),next);my(dx=q*(w^2+v^2)-m*(w^2-v^2)+2*n*v*w,nx=2*q*cc);if(!dx&&!nx,error("base locus"));my(j=if(dx,lift(nx/dx),p)+1);for(s=-1,1,if(issquare(cc+s*(f-h)),slots[s+2,j]=1)));
    for(k=0,1,my(pt=if(k,Mod(1,p)*tor[3][1],[0]));for(i=0,ord-1,my(j=if(#pt==1,p,lift(pt[1]))+1);for(s=1,3,if(!slots[s,j],forstep(index=i+1,modulus,ord,alive[s+3*k,index]=0)));pt=elladd(ep,pt,g)))
  );my(out=vector(6,k,[j-1|j<-[1..modulus],alive[k,j]]));print([[m,n,q],base,used,apply(length,out)]);if(vecmax(apply(length,out))<=12,print(out));out
};
