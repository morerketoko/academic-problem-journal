read("boyer_corner_fourth.gp");
jointchars(pack)={my(chars=[1]);foreach(pack[2],cov,my(cc=coverchar(cov));chars=concat(chars,apply(prev->sqclass(prev*cc),chars)));return(chars)};
jointcorner(w,{bound=193},{stream=0})={
  my(aa=2-1/w^2,dd=2-w^2,prodad=aa*dd,curves=[ellinit([0,-4/aa,0,4*dd/aa,0]),ellinit([0,-4/dd,0,4*aa/dd,0]),ellinit([0,2*prodad-4,0,prodad^2,0]),ellinit([0,-4*prodad,0,4*prodad,0])],packs=apply(curve->[0,ell2cover(curve)],curves),ids=vector(4,i,my(chars=jointchars(packs[i]));select(pos->chars[pos]==if(i==4,sqclass(aa),1),vector(#chars,j,j))),rows=List(),history=List());
  my(filters=List());if(!stream,foreach(ids[1],one,foreach(ids[2],two,foreach(ids[3],three,foreach(ids[4],plus,foreach(ids[4],minus,listput(rows,[one,two,three,plus,minus]))))));rows=Vec(rows));
  forprime(p=3,bound,if(!stream && !#rows,break);if(valuation(aa,p)||valuation(dd,p)||valuation(1-prodad,p),next);
    my(tabs=apply(curve->mwlabels(curve,p),curves),labs=vector(4,i,localbasis(curves[i],packs[i],p,tabs[i])),allowed=List());if(sum(i=1,4,!#labs[i]),next);
    for(zz=0,p,my(mid=Mod(if(zz==p,aa,aa*zz^2+dd),p),delta=if(zz==p,0,2*zz),rr,uu,vv,plus,minus,one,two,three);
      if(!issquare(mid,&rr)||!issquare(mid+delta,&uu)||!issquare(mid-delta,&vv),next);
      one=if(zz==p,p,lift(mid));two=if(!zz,p,if(zz==p,lift(mid),lift(mid/zz^2)));three=if(zz==p,p,lift(Mod(aa^2*zz^2,p)));
      plus=if(zz==p,[p,1],[lift(aa*(rr+uu)^2),lift(aa*(rr-uu)^2)]);minus=if(zz==p,[p,1],[lift(aa*(rr+vv)^2),lift(aa*(rr-vv)^2)]);
      foreach(plus,pos,foreach(minus,neg,listput(allowed,[tabs[1][one+1],tabs[2][two+1],tabs[3][three+1],tabs[4][pos+1],tabs[4][neg+1]]))));
    allowed=Set(allowed);if(stream,listput(filters,[labs,vector(5,depth,Set(apply(row->fromdigits(row[1..depth],8),allowed)))]);next);my(old=#rows);rows=select(row->!!setsearch(allowed,vector(5,i,labs[min(i,4)][row[i]])),rows);if(#rows<old,listput(history,[p,#rows])));if(stream,return(jointcount(ids,Vec(filters),1,vector(#filters))));return([#rows,Vec(history)]);
};
jointcount(ids,filters,depth,prefixes)={
  if(depth==6,return(1));my(total=0,slot=min(depth,4));foreach(ids[slot],pos,my(keys=vector(#filters,idx,8*prefixes[idx]+filters[idx][1][slot][pos]));if(sum(idx=1,#filters,!setsearch(filters[idx][2][depth],keys[idx]))==0,total+=jointcount(ids,filters,depth+1,keys)));return(total);
};
