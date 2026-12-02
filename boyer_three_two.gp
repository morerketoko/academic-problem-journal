seen=Set([]); cases=0; vacuous=0; splitcases=0;
endpointbound(expr)={
  my(poly=4096*numerator(expr),coeffs);
  if(!poly,return(0));
  coeffs=Vec(poly);for(idx=1,#coeffs,if(denominator(real(coeffs[idx]))!=1 || denominator(imag(coeffs[idx]))!=1,error("nonintegral")));
  return(gcd(norm(pollead(poly)),norm(polcoef(poly,valuation(poly,'x)))));
};
testpoly(expr,reality,half)={
  my(bound=gcd(endpointbound(expr),endpointbound(reality)),fac,prime);
  cases++;
  if(!bound,vacuous++;return());
  fac=factorint(bound);
  for(row=1,matsize(fac)[1],prime=fac[row,1];if(prime%4==1 && (!half || prime%8==1),splitcases++;for(expo=1,fac[row,2],seen=setunion(seen,[[prime,expo]]))));
};
run()={
  my(z='x,wave=(z^4-z^-4)/(2*I),high=(z^6-z^-6)/(2*I),beta,coef,lam,barlam,err);
  for(realpart=-32,32,for(impart=-32,32,beta=realpart+I*impart;
    if(norm(beta)<121,forstep(sgn=-1,1,2,forstep(aa=-1,1,2,forstep(bb=-1,1,2,
      coef=aa+I*bb;lam=(beta*z-sgn/z)/(4*I*conj(coef));barlam=(conj(beta)/z-sgn*z)/(-4*I*coef);
      err=4*lam*((coef*z^3+conj(coef)/z^3)/2-lam)-sgn*wave;testpoly(err,lam-barlam,0)))));
    if(norm(beta)<1089,forstep(sgn=-1,1,2,forstep(eps=-1,1,2,
      lam=(beta*z^2+z^-2)/(sgn*16*I);barlam=(conj(beta)*z^-2+z^2)/(-sgn*16*I);
      testpoly(16*lam*(lam-1-eps*high/2)+wave^2,lam-barlam,1))));
    if(norm(beta)<289,forstep(eps=-1,1,2,forstep(eta=-1,1,2,
      lam=(beta*z^2+z^-2)/(4*eps);barlam=(conj(beta)*z^-2+z^2)/(4*eps);
      testpoly((2+eta*wave)^2-(lam/z^2-eps*z^4)*(lam*z^2-eps/z^4),lam-barlam,1))));
  ));
  print("templates=",cases," vacuous=",vacuous," candidates=",seen);
  if(vacuous,error("unconstrained template"));
};
countgrid(center,left,right)={my(cells=Set(vector(9,idx,center+((idx-1)\3-1)*left+((idx-1)%3-1)*right)));if(#cells!=9,return(0));return(sum(idx=1,9,issquare(cells[idx])))};
checkgrid(prime,expo)={
  my(pp,center=prime^(6*expo),off1,off2,layouts);
  for(coord=1,sqrtint(prime),if(issquare(prime-coord^2,&pp),pp=coord+I*pp;break));
  if(norm(pp)!=prime,error("Gaussian prime"));
  off1=abs(imag(pp^(12*expo)));off2=prime^(2*expo)*abs(imag(pp^(8*expo)));
  layouts=[[off1,off2],[(off1+off2)/2,(off1-off2)/2],[off1,off1-off2],[off1,off1+off2],[off2,off2-off1],[off2,off2+off1]];
  return(vecmax(vector(6,idx,countgrid(center,layouts[idx][1],layouts[idx][2]))));
};
run();if(countgrid(180625,138600,41496)!=7,error("positive control"));print("per-candidate maximal square counts: ",vector(#seen,idx,checkgrid(seen[idx][1],seen[idx][2])));
