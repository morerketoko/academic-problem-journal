read("boyer_corner_three.gp");
fourthtags(w)={
  my(aa=2-1/w^2,dd=2-w^2,curve=ellinit([0,-4*aa*dd,0,4*aa*dd,0]),covers=ell2cover(curve),tags=[1]);
  foreach(covers,cov,my(cc=coverchar(cov));tags=setunion(tags,Set(apply(prev->sqclass(prev*cc),tags))));
  return([sqclass(aa),tags]);
};
fourthfails(w)={my(result=fourthtags(w));return(!setsearch(result[2],result[1]))};
