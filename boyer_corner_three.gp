read("boyer_corner_selmer.gp");
sqclass(value)=core(numerator(value)*denominator(value));
coverchar(cov)={
  my(tt=varlower("t"),rad=subst(cov[1],x,tt),image=lift(Mod(subst(cov[2][1],x,tt),y^2-rad)),ff,cc);
  if(poldegree(image,y)>0,error("nonrational x map"));ff=polcoef(image,0,y);
  for(power=0,1,my(test=ff/rad^power);cc=pollead(numerator(test),tt)/pollead(denominator(test),tt);if(issquare(test/cc),return(sqclass(cc))));error("uncertified squareclass");
};
squareids(curve,pack)={
  my(chars=[1]);if(pack[1],chars=apply(pt->if(#pt==1,1,sqclass(if(pt[1],pt[1],curve.a4))),pack[2]),for(idx=1,#pack[2],my(cc=coverchar(pack[2][idx]));chars=concat(chars,apply(prev->sqclass(prev*cc),chars))));return(select(pos->chars[pos]==1,vector(#chars,pos,pos)));
};
threecorner(w,{bound=97},{forcecovers=0})={
  my(aa=2-1/w^2,dd=2-w^2,curves=[ellinit([0,-4/aa,0,4*dd/aa,0]),ellinit([0,-4/dd,0,4*aa/dd,0]),ellinit([0,2*aa*dd-4,0,(aa*dd)^2,0])],packs=vector(3,idx,my(rr=if(forcecovers,[],mwreps(curves[idx])));if(#rr,[1,rr],[0,ell2cover(curves[idx])])),ids=vector(3,idx,squareids(curves[idx],packs[idx])),triples=vector(#ids[1]*#ids[2]*#ids[3],i,[ids[1][(i-1)\(#ids[2]*#ids[3])+1],ids[2][((i-1)\#ids[3])%#ids[2]+1],ids[3][(i-1)%#ids[3]+1]]),history=List());
  forprime(p=3,bound,if(valuation(aa,p) || valuation(dd,p) || valuation(1-aa*dd,p),next);
    my(tabs=apply(cc->mwlabels(cc,p),curves),labels=vector(3,i,localbasis(curves[i],packs[i],p,tabs[i])),allowed=[]);if(sum(i=1,3,!#labels[i]),next);
    for(zz=0,p,my(mid=if(zz==p,Mod(aa,p),Mod(aa*zz^2+dd,p)));if(!issquare(mid) || (zz!=p && (!issquare(mid+2*zz) || !issquare(mid-2*zz))),next);
      my(first=if(zz==p,p,lift(mid)),second=if(!zz,p,if(zz==p,lift(mid),lift(mid/zz^2))),third=if(zz==p,p,lift(Mod(aa^2*zz^2,p))));allowed=setunion(allowed,[[tabs[1][1+first],tabs[2][1+second],tabs[3][1+third]]]));
    my(old=#triples);triples=select(row->!!setsearch(allowed,vector(3,i,labels[i][row[i]])),triples);if(#triples<old,listput(history,[p,#triples]));if(!#triples,break));return([#triples,Vec(history),apply(pack->pack[1],packs)]);
};
