slots=[1,0;0,1;1,1;1,-1];
independent(h,k,E,P,Q)={my(es=ellinit(subst([0,E.a2,0,E.a4,E.a6],z,2)),pp=subst(P,z,2),qq=subst(Q,z,2),w=vector(4));if(elltors(es)[1]%3==0,error("torsion"));
  forprime(p=5,2000,if(es.disc%p==0 || denominator([pp,qq])%p==0,next);my(ep=ellinit([0,es.a2,0,es.a4,es.a6],p),ex=ellgroup(ep)[1]);if(ex%3,next);my(g=pp*Mod(1,p),v=qq*Mod(1,p),pts=[g,v,elladd(ep,g,v),ellsub(ep,g,v)]);for(j=1,4,if(!w[j] && #ellmul(ep,pts[j],ex/3)>1,w[j]=p));if(vecmin(w),break));if(!vecmin(w),error("inconclusive"));print([h,k]," independence primes ",w)};
sections(h,k,N,NQ=0,audit=0,full=0)={my(q=1+z^2,m=1-z^2,n=2*z,l=m+k*n,L=l^2,B=-4*(h*q^2+k*(m^2-n^2)),C=2*q^2-12*k*m*n,b=B/L,c=C/L,E=ellinit([0,C,0,-B^2-4*L^2,2*B^2*L-4*C*L^2]),P=[-2*L,2*B*l],out=Set([]),Q=[0]);
  if(abs(h)==1,my(t0=if(h==k,-z,(1-z)/(1+z)),y0=(1+t0^2)*(m-if(h==k,1,-1)*h*n)/l,x0=2*(y0+t0^2)+b*t0);Q=[L*x0,l^3*((b^2-4*x0-4*c)*t0-b*x0+2*b)/2],if(full,Q=[8*q^2+2*L,32*if(h*k==2,n,m)*q^2],NQ=0));if(!ellisoncurve(E,Q),error("second section"));if(audit,independent(h,k,E,P,Q));
  for(j=-N,N,for(vv=-NQ,NQ,my(pt=elladd(E,ellmul(E,P,j),ellmul(E,Q,vv)));if(#pt==1,next);my(xx=pt[1]/L,yy=pt[2]/l^3,den=b^2-4*xx-4*c,num=2*yy+b*xx-2*b,t);if(den,t=num/den,if(num || 2*b*xx-4*b==0,next);t=(xx^2-4)/(2*b*xx-4*b));if(!t || t^2==1,next);my(r=2*t/(1-t^2));if((m-n*r)*(n+m*r)==0,next);out=setunion(out,[r])));out};
grid(zv,r,ids,rel)={my(q=1+zv^2,m=1-zv^2,n=2*zv,u=denominator(r),v=numerator(r),center=q^2*(u^2+v^2),A=2*q^2*u*v,B=2*(m*u-n*v)*(n*u+m*v),ab=matrix(2,2,i,j,slots[ids[i],j])^-1*[A,rel*B]~,cells=Set(vector(9,i,center+(((i-1)\3)-1)*ab[1]+(((i-1)%3)-1)*ab[2])));
  if(#cells<9,return([]));my(raw=[center,max(abs(ab[1]),abs(ab[2])),min(abs(ab[1]),abs(ab[2]))]);raw/=content(raw);if(sum(i=1,9,issquare(cells[i]))<7,error("seventh square lost"));raw};
run(N,NQ=0,full=0)={my(cat=Map(),cache=Map(),pairs=0,roots=Set([]),hits=Set([]),deg=0);
  for(h=-2,2,if(h,forstep(k=-1,1,2,mapput(cat,[h,k],sections(h,k,N,NQ,0,full)))));
  for(i=1,2,for(j=i+1,4,my(ids=[i,j],rest=setminus([1,2,3,4],ids));forstep(rel=-1,1,2,my(ab=matrix(2,2,r,c,slots[ids[r],c])^-1*[1,0;0,rel],other=matrix(2,2,r,c,slots[rest[r],c])*ab,labels=[Vec(other[1,]),Vec(-other[1,]),Vec(other[2,]),Vec(-other[2,])]);
    for(f=1,3,for(g=f+1,4,my(ss=mapget(cat,labels[f]),tt=mapget(cat,labels[g]));for(a=1,#ss,for(bb=1,#tt,
      my(R=ss[a],S=tt[bb],eq=numerator(R)*denominator(S)-numerator(S)*denominator(R));pairs++;if(!eq,error("coincident sections"));eq/=content(eq)*sign(pollead(eq));my(rr);if(!mapisdefined(cache,eq,&rr),rr=nfroots(,eq);mapput(cache,eq,rr));
      for(vv=1,#rr,my(zz=rr[vv]);if(zz==0||abs(zz)==1,next);roots=setunion(roots,[zz]);if(!subst(denominator(R),z,zz),deg++;next);my(row=grid(zz,subst(R,z,zz),ids,rel));if(#row,hits=setunion(hits,[row]),deg++)))))))));
  print("multiple cap ",N," comparisons ",pairs," polynomials ",#cache," nonparallel rational directions ",roots," repeated-grid incidences ",deg," hits ",hits);hits};
