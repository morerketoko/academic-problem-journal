halfpoint(curve,pt)={if(#pt==1,return(1));my(f=x*(x^2+curve.a2*x+curve.a4),xs=nfroots(,(x^2-curve.a4)^2-4*pt[1]*f));for(i=1,#xs,my(yy=subst(f,x,xs[i]));if(yy && issquare(yy),return(1)));return(0)};
mwreps(curve)={
  my(rr=ellrank(curve),tors=elltors(curve),reps=[[0]],add,generators);
  if(rr[1]!=rr[2] || #rr[4]!=rr[2],return([]));if(#tors[3]!=1,error("torsion structure"));
  generators=concat(tors[3],rr[4]);for(idx=1,#generators,add=apply(pt->elladd(curve,pt,generators[idx]),reps);if(sum(j=1,#add,halfpoint(curve,add[j])),return([]));reps=concat(reps,add));return(reps);
};
mwlabels(curve,p)={
  my(f=Mod(1,p)*(x^3+curve.a2*x^2+curve.a4*x),roots=polrootsmod(f,p),tab=vector(p+1));
  for(idx=0,p-1,tab[idx+1]=sum(j=1,#roots,2^(j-1)*!issquare(if(Mod(idx,p)==roots[j],subst(deriv(f),x,idx),Mod(idx,p)-roots[j]))));return(tab);
};
mwcorner(w,{bound=97})={
  my(aa=2-1/w^2,dd=2-w^2,curves=[ellinit([0,-4/aa,0,4*dd/aa,0]),ellinit([0,-4/dd,0,4*aa/dd,0])],reps=apply(mwreps,curves),pairs,history=List());
  if(!#reps[1] || !#reps[2],return([-1,[]]));pairs=vector(#reps[1]*#reps[2],idx,[(idx-1)\#reps[2]+1,(idx-1)%#reps[2]+1]);
  forprime(p=3,bound,if(valuation(aa,p) || valuation(dd,p) || valuation(1-aa*dd,p),next);
    my(tabs=apply(cc->mwlabels(cc,p),curves),labels=vector(2,i,apply(pt->tabs[i][if(#pt==1 || valuation(pt[1],p)<0,p+1,1+lift(Mod(pt[1],p)))],reps[i])),allowed=[]);
    for(zz=0,p,my(mid=if(zz==p,Mod(aa,p),Mod(aa*zz^2+dd,p)));if(!issquare(mid) || (zz!=p && (!issquare(mid+2*zz) || !issquare(mid-2*zz))),next);
      my(first=if(zz==p,p,lift(mid)),second=if(!zz,p,if(zz==p,lift(mid),lift(mid/zz^2))));allowed=setunion(allowed,[[tabs[1][1+first],tabs[2][1+second]]]));
    my(old=#pairs);pairs=select(pair->!!setsearch(allowed,[labels[1][pair[1]],labels[2][pair[2]]]),pairs);if(#pairs<old,listput(history,[p,#pairs]));if(!#pairs,break));return([#pairs,Vec(history)]);
};
