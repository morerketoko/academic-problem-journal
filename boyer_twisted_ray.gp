read("boyer_ray_certificate.gp");
splitphase(prime)={my(rep=qfbsolve(Qfb(1,0,1),prime),gauss=rep[1]+I*rep[2]);return(gauss/conj(gauss))};
twistharm(unit,order)=(unit^2*x^(2*order)-conj(unit)^2*x^(-2*order))/(2*I);
twistedray(fixed,major,minor,upper,lower,{sieve=2})={
  my(scale=fixed^max(abs(upper),abs(lower)),phase=splitphase(fixed),uu=phase^upper,vv=phase^lower,first=twistharm(uu,major),second=twistharm(vv,minor),rad,lead,other,peak=0,hits=Set([]),prime,expo,unit,center,off1,off2,layouts,count);
  if(!isprime(fixed) || fixed%4!=1 || minor<0 || major<=minor || (minor==0 && lower==0),error("invalid twist"));candidates=[];shifts=0;
  forstep(aa=-1,1,2,forstep(bb=-1,1,2,scan(1+aa*first+bb*second,major,uu*(1-aa*I)/2,0,sieve,scale)));
  forstep(aa=-1,1,2,forstep(bb=-1,1,2,rad=(1+aa*(first+second)/2)*(1+bb*(first-second)/2);lead=uu^2*if(aa==bb,I/4,1/4);scan(rad,2*major,lead,0,sieve,scale^2)));
  forstep(sign=-1,1,2,for(kind=1,3,other=if(kind==1,(first+sign*second)/2,if(kind==2,2*first+sign*second,first+2*sign*second));lead=uu^2*[1/4,1,1/2][kind];scan(1-other^2,2*major,lead,0,sieve,scale^2)));
  for(idx=1,#candidates,prime=candidates[idx][1];expo=candidates[idx][2];if(prime==fixed,next);unit=splitphase(prime)^expo;center=(scale*prime^(major*expo))^2;off1=center*abs(imag((uu*unit^major)^2));off2=center*abs(imag((vv*unit^minor)^2));layouts=[[off1,off2],[(off1+off2)/2,(off1-off2)/2],[off1,off1-off2],[off1,off1+off2],[off2,off2-off1],[off2,off2+off1]];
    for(pos=1,6,count=gridcount(center,layouts[pos][1],layouts[pos][2]);peak=max(peak,count);if(count>=7,hits=setunion(hits,[[prime,expo,center,vecsort(absvec(layouts[pos]))]]))));print([fixed,major,minor,upper,lower,shifts,#candidates,peak,hits]);
};
absvec(values)=apply(abs,values);
