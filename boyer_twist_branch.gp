twistbranch(fixed,exponent,major,minor,upper,lower)={
  my(prime=1009,ii=sqrt(Mod(-1,prime)),rep=qfbsolve(Qfb(1,0,1),fixed),phase=(rep[1]+ii*rep[2])/(rep[1]-ii*rep[2]),uu=phase^(2*upper),vv=phase^(2*lower),first=(uu*x^(2*major)-uu^-1)/(2*ii),second=(vv*x^(major+minor)-vv^-1*x^(major-minor))/(2*ii),one=x^major,forms=List(),rad,poly,der,distinct,simple,minsimple=10000);
  if(prime==fixed || exponent!=max(abs(upper),abs(lower)) || gcd(major,minor)!=1 || major<=minor || minor<1,error("invalid test"));
  forstep(aa=-1,1,2,forstep(bb=-1,1,2,listput(forms,one+aa*first+bb*second);listput(forms,(one+aa*(first+second)/2)*(one+bb*(first-second)/2))));
  forstep(sign=-1,1,2,for(kind=1,3,my(other=if(kind==1,(first+sign*second)/2,if(kind==2,2*first+sign*second,first+2*sign*second)));listput(forms,one^2-other^2)));
  for(idx=1,#forms,poly=Pol(forms[idx]);if(polcoef(poly,0)==0,error("lost endpoint"));der=gcd(poly,deriv(poly));distinct=poly/der;simple=poldegree(distinct/gcd(distinct,der));minsimple=min(minsimple,simple));return(minsimple);
};
smalltwists(fixed,exponent,limit)={my(total=0,least=10000,worst=[]);for(m=2,limit,for(n=1,m-1,if(gcd(m,n)==1,for(a=-exponent,exponent,for(b=-exponent,exponent,if(max(abs(a),abs(b))==exponent,my(val=twistbranch(fixed,exponent,m,n,a,b));if(val<least,least=val;worst=[m,n,a,b]);total++))))));print([total,least,worst]);};
