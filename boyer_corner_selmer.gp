read("boyer_corner_mw.gp");
localbasis(curve,pack,p,tab)={
  if(pack[1],return(apply(pt->tab[if(#pt==1 || valuation(pt[1],p)<0,p+1,1+lift(Mod(pt[1],p)))],pack[2])));
  my(labs=[0],cov,xx,rr,ord,xxe,tag);
  for(idx=1,#pack[2],cov=pack[2][idx];tag=-1;
    for(pos=0,p+1,xx=if(pos==p,1/p,if(pos==p+1,-1/p,pos));rr=subst(cov[1],x,xx);if(!rr,next);ord=valuation(rr,p);if(ord%2 || !issquare(Mod(rr/p^ord,p)),next);
      xxe=lift(Mod(subst(cov[2][1],x,xx),y^2-rr));if(poldegree(xxe,y)>0,error("cover x not rational"));xxe=polcoef(xxe,0,y);
      tag=tab[if(valuation(xxe,p)<0,p+1,1+lift(Mod(xxe,p)))];break);
    if(tag<0,return([]));labs=concat(labs,apply(prev->bitxor(prev,tag),labs)));
  return(labs);
};
selmercorner(w,{bound=97},{forcecovers=0})={
  my(aa=2-1/w^2,dd=2-w^2,curves=[ellinit([0,-4/aa,0,4*dd/aa,0]),ellinit([0,-4/dd,0,4*aa/dd,0])],packs=vector(2,idx,my(rr=if(forcecovers,[],mwreps(curves[idx])));if(#rr,[1,rr],[0,ell2cover(curves[idx])])),sizes=apply(pack->if(pack[1],#pack[2],2^#pack[2]),packs),pairs,history=List());
  pairs=vector(prod(idx=1,2,sizes[idx]),idx,[(idx-1)\sizes[2]+1,(idx-1)%sizes[2]+1]);
  forprime(p=3,bound,if(valuation(aa,p) || valuation(dd,p) || valuation(1-aa*dd,p),next);
    my(tabs=apply(cc->mwlabels(cc,p),curves),labels=vector(2,i,localbasis(curves[i],packs[i],p,tabs[i])),allowed=[]);if(!#labels[1] || !#labels[2],next);
    for(zz=0,p,my(mid=if(zz==p,Mod(aa,p),Mod(aa*zz^2+dd,p)));if(!issquare(mid) || (zz!=p && (!issquare(mid+2*zz) || !issquare(mid-2*zz))),next);
      my(first=if(zz==p,p,lift(mid)),second=if(!zz,p,if(zz==p,lift(mid),lift(mid/zz^2))));allowed=setunion(allowed,[[tabs[1][1+first],tabs[2][1+second]]]));
    my(old=#pairs);pairs=select(pair->!!setsearch(allowed,[labels[1][pair[1]],labels[2][pair[2]]]),pairs);if(#pairs<old,listput(history,[p,#pairs]));if(!#pairs,break));return([#pairs,Vec(history),apply(pack->pack[1],packs)]);
};
