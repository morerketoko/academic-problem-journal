read("boyer-gap-thue.gp");
if(gapthue(3,-2,47,2)!=[1],error("unexpected primitive solution"));
checkdifference(sign)={
  my(first=10*x^2-24*sign*x+18,second=40*x^2+48*sign*x+108);
  for(delta=-26,26,
    my(poly=(second-4*first-delta^2)^2-16*delta^2*first);
    if(!poly,error("vanishing eliminant"));
    foreach(factor(poly)[,1]~,fac,if(poldegree(fac)!=1,next);my(root=-polcoef(fac,0)/polcoef(fac,1));
      if(denominator(root)==1 && root>53 && issquare(subst(first,x,root)) && issquare(subst(second,x,root)),error("unexpected integer solution"))));
};
checkdifference(1);checkdifference(-1);print("six nonunit branches excluded");
