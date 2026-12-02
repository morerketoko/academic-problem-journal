read("boyer_ray_certificate.gp");
splitprime(prime)={my(other);for(coord=1,sqrtint(prime),if(issquare(prime-coord^2,&other),return(coord+I*other)));error("not split")};
mark(prime,kk,gap)={if(kk<=sectorbase*gap || kk>=(sectorbase+1)*gap,error("outside"));points=setunion(points,[[prime,kk,kk-gap]])};
strip(poly,prime,small,ka,ga,kb,gb)={
  my(pp=splitprime(prime),deg=poldegree(poly,x),spec=sum(idx=0,deg,polcoef(poly,idx,x)*pp^(idx*small)*conj(pp)^((deg-idx)*small)),lead);
  if(!spec,error("identically zero strip",[prime,small,ka,ga,kb,gb]));
  lead=pollead(spec,y);for(big=1,valuation(norm(lead),prime),mark(prime,small*ka+big*kb,small*ga+big*gb));
};
cone(poly,ka,ga,kb,gb,half)={
  my(dx=poldegree(poly,x),dy=poldegree(substvec(poly,[x,y],[y,x]),x),corner=polcoef(polcoef(poly,dx,x),dy,y),fac,prime,diag);
  if(!corner,
    diag=subst(poly,y,x);if(!diag,error("zero diagonal"));fac=factorint(norm(pollead(diag)));for(row=1,matsize(fac)[1],prime=fac[row,1];if(prime%4==1 && (!half || prime%8==1),for(mult=1,fac[row,2],mark(prime,mult*(ka+kb),mult*(ga+gb)))));
    cone(subst(poly,y,x*y),ka+kb,ga+gb,kb,gb,half);cone(subst(poly,x,x*y),ka,ga,ka+kb,ga+gb,half);return());
  fac=factorint(norm(corner));for(row=1,matsize(fac)[1],prime=fac[row,1];if(prime%4==1 && (!half || prime%8==1),for(small=1,fac[row,2],strip(poly,prime,small,ka,ga,kb,gb);strip(substvec(poly,[x,y],[y,x]),prime,small,kb,gb,ka,ga))));
};
shiftmask(base,half,aa,bb,lead,den,modu)={
  my(units=List(),mask=vector(modu),coef,tracepart,part,power,shift);
  for(rr=0,modu-1,for(ii=0,modu-1,if((rr^2+ii^2)%modu==1 && (modu==3 || ii%gcd(4,modu)==0),listput(units,rr+I*ii))));
  for(gg=1,#units,part=0;power=conj(units[gg])^(2*(1+half));
    for(idx=0,base\2,coef=den*lead*binomial(1/2,idx)*if(half,-1,aa*bb)^idx;part+=coef*power^idx);
    for(kk=1,#units,tracepart=lift(2*real(part*units[kk]^(1+half)));shift=(den-tracepart)%modu;mask[1+shift]=1;if(modu==3,mask[1+(-den-tracepart)%modu]=1)));
  return(mask);
};
sector(base,{localfilter=1})={
  my(top=x^base*y^(base+1),gap=x*y,low=top/gap,first=(top^2-top^-2)/(2*I),second=(low^2-low^-2)/(2*I),head,lead,rad,den,bound,poly,total=0,peak=0,coef,mask2,mask3,mod2);
  points=[];sectorbase=base;
  for(half=0,1,forstep(aa=-1,1,2,forstep(bb=-1,1,2,
    if(!half,lead=(1-aa*I)/2;rad=1+aa*first+bb*second,lead=if(aa==bb,I/4,1/4);rad=(1+aa*(first+second)/2)*(1+bb*(first-second)/2));
    head=0;den=1;bound=3;for(idx=0,base\2,coef=lead*binomial(1/2,idx)*if(half,-1,aa*bb)^idx;head+=coef*top^(1+half)*gap^(-2*(1+half)*idx);den=lcm(den,lcm(denominator(real(coef)),denominator(imag(coef))));bound+=2*(abs(real(coef))+abs(imag(coef))));bound=floor(den*bound);
    head+=substvec(conj(head),[x,y],[1/x,1/y]);
    if(localfilter,mod2=min(2*den,256);mask2=shiftmask(base,half,aa,bb,lead,den,mod2);mask3=shiftmask(base,half,aa,bb,lead,den,3));
    for(shift=-bound,bound,if(localfilter && (!mask2[1+shift%mod2] || !mask3[1+shift%3]),next);poly=simplify(top^4*((den*head+shift)^2-den^2*rad));if(!poly,error("zero sector"));cone(poly,base,1,base+1,1,half);total++))));
  for(idx=1,#points,peak=max(peak,raygrid(points[idx][1],1,points[idx][2],points[idx][3])));
  print([base,total,#points,peak]);if(peak>=7,print(select(pt->raygrid(pt[1],1,pt[2],pt[3])>=7,points)));
};
