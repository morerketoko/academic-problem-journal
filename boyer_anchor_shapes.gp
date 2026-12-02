rankfactor(poly)={
  my(curve,lead=pollead(poly),shifted,root,aa,bb,cc,dd);
  if(poldegree(poly)==3,
    shifted=lead^2*subst(poly,x,x/lead);curve=ellinit([0,polcoef(shifted,2),0,polcoef(shifted,1),polcoef(shifted,0)]),
    shifted=subst(poly,x,x+1);if(!issquare(polcoef(shifted,0),&root) || !root,error("anchor"));
    aa=polcoef(shifted,4);bb=polcoef(shifted,3);cc=polcoef(shifted,2);dd=polcoef(shifted,1);
    curve=ellinit([0,cc,0,dd*bb-4*root^2*aa,root^2*bb^2+aa*dd^2-4*root^2*aa*cc]));
  return(ellrank(curve)[1]);
};
shaperanks(major,minor)={
  my(delta=4*major*minor*(major^2-minor^2)/(major^2+minor^2)^2,extra=[x,2*x-1,2*x-1+delta,2*x-1-delta],forms,lower=List());
  for(one=1,3,for(two=one+1,4,forms=[x+delta,x-delta,extra[one],extra[two]];
    listput(lower,rankfactor(prod(idx=1,4,forms[idx]))+sum(skip=1,4,rankfactor(prod(idx=1,4,if(idx==skip,1,forms[idx])))))));
  return(Vec(lower));
};
