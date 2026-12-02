inertbranches(prime,major,minor,{step=1})={
  my(ii=ffgen(Mod(1,prime)*(t^2+1),'w),gen=ffprimroot(ii)^(step*(prime-1)),bez=bezout(minor,-major),worst=vector(14,j,10000));
  for(idx=0,(prime+1)/step-1,my(uu=gen^(idx*bez[1]),vv=gen^(idx*bez[2]),first=(uu*x^(2*major)-uu^-1)/(2*ii),second=(vv*x^(major+minor)-vv^-1*x^(major-minor))/(2*ii),one=x^major,forms=List());
    forstep(aa=-1,1,2,forstep(bb=-1,1,2,listput(forms,one+aa*first+bb*second);listput(forms,(one+aa*(first+second)/2)*(one+bb*(first-second)/2))));
    forstep(sign=-1,1,2,for(kind=1,3,my(other=if(kind==1,(first+sign*second)/2,if(kind==2,2*first+sign*second,first+2*sign*second)));listput(forms,one^2-other^2)));
    for(j=1,14,my(poly=Pol(forms[j]),der=gcd(poly,deriv(poly)),distinct=poly/der);if(!polcoef(poly,0),error("lost endpoint"));worst[j]=min(worst[j],poldegree(distinct/gcd(distinct,der)))));
  return(worst);
};
universalbranches(limit)={my(primes=[3,7,11,19,23,31,43,47],best,minima=List());for(m=2,limit,for(n=1,m-1,if(gcd(m,n)==1,best=vector(14);for(idx=1,#primes,my(row=inertbranches(primes[idx],m,n));best=vector(14,j,max(best[j],row[j]));if(vecmin(best)>=3,break));listput(minima,vecmin(best));if(vecmin(best)<3,print([m,n,best])))));print([#minima,vecmin(Vec(minima))]);};
simplecount(poly)={my(der=gcd(poly,deriv(poly)),distinct=poly/der);if(!polcoef(poly,0),error("lost endpoint"));return(poldegree(distinct/gcd(distinct,der)));};
triplebranches(prime,major,minor)={
  my(ii=ffgen(Mod(1,prime)*(t^2+1),'w),gen=ffprimroot(ii)^(prime-1),bez=bezout(minor,-major),worst=matrix(6,4,j,k,10000));
  for(idx=0,prime,my(uu=gen^(idx*bez[1]),vv=gen^(idx*bez[2]),first=(uu*x^(2*major)-uu^-1)/(2*ii),second=(vv*x^(major+minor)-vv^-1*x^(major-minor))/(2*ii),one=x^major,layouts=[[first+second,first-second],[(first+second)/2,(first-second)/2],[first+second,2*first+second],[first-second,2*first-second],[second+first,2*second+first],[second-first,2*second-first]]);
    for(j=1,6,my(pair=layouts[j],cells=[one+pair[1],one-pair[1],one+pair[2],one-pair[2]],counts=matrix(4,4));for(a=1,3,for(b=a+1,4,counts[a,b]=simplecount(Pol(cells[a]*cells[b]))));for(miss=1,4,my(peak=0);for(a=1,3,for(b=a+1,4,if(a!=miss && b!=miss,peak=max(peak,counts[a,b]))));worst[j,miss]=min(worst[j,miss],peak))));return(worst);
};
universaltriples(limit)={my(primes=[3,7,11,19,23,31,43,47],best,minima=List());for(m=2,limit,for(n=1,m-1,if(gcd(m,n)==1,best=matrix(6,4);for(idx=1,#primes,my(row=triplebranches(primes[idx],m,n));best=matrix(6,4,j,k,max(row[j,k],best[j,k]));if(vecmin(best)>=6,break));listput(minima,vecmin(best));if(vecmin(best)<6,print([m,n,best])))));print([#minima,vecmin(Vec(minima))]);};
