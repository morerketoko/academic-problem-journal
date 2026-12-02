read("boyer_corner_three.gp");
read("boyer_factor_ratio.gp");
raycheck(kk,ww)={
  my(vv=kk*ww,cc=1+4*(ww*vv)^2,dd=4*ww*vv,mid=2*cc-(ww-vv)^2);
  if(!ww || sum(pos=-1,1,issquare(mid+pos*dd))!=3,return(0));return(if(#Set(vector(9,idx,cc+((idx-1)\3-1)*(mid-cc)+((idx-1)%3-1)*dd))==9,2,1));
};
edgeray(kk)={
  if(!kk,error("zero ratio"));if(!valuation(kk,2),return(["two"]));
  my(nn=abs(sqclass(kk)),cong=ellinit([0,0,0,-nn^2,0]));if(ellrank(cong)[2]==0 && torscoords(cong)==[-nn,0,nn],return(["progression"]));
  for(side=-1,1,my(curve=ellinit([0,-(kk-1)^2+4*side*kk,0,16*kk^2,0]));if(!#curve,next);
    if(ellrank(curve)[2]==0,my(deg=[],hits=[],root);foreach(torscoords(curve),xx,if(xx && issquare(xx/(8*kk^2),&root),my(tag=raycheck(kk,root));if(tag==1,deg=concat(deg,root));if(tag==2,hits=concat(hits,root))));return(["torsion",side,deg,hits]));
    my(tags=[1]);foreach(ell2cover(curve),cov,my(label=coverchar(cov));tags=setunion(tags,Set(apply(prev->sqclass(prev*label),tags))));if(!setsearch(tags,2),return(["class",side])));
  forprime(prime=3,97,if(valuation(kk,prime) || issquare(Mod(2,prime)),next);my(kmod=Mod(kk,prime));if(!sum(ww=0,prime-1,prod(pos=-1,1,issquare(8*kmod^2*ww^4+(-(kmod-1)^2+4*pos*kmod)*ww^2+2))),return(["local",prime])));
  return(["open"]);
};
edgeatlas(bound)={
  my(counts=Map(),open=List(),deg=List(),hits=List());for(num=1,bound,for(den=1,num,if(gcd(num,den)>1,next);foreach([-1,1],sgn,my(kk=sgn*num/den,result=edgeray(kk),key=result[1]);mapput(counts,key,1+if(mapisdefined(counts,key),mapget(counts,key),0));if(key=="open",listput(open,kk));if(key=="torsion",if(#result[3],listput(deg,[kk,result[3]]));if(#result[4],listput(hits,[kk,result[4]]))))));return([Mat(counts),#open,Vec(deg),Vec(hits)]);
};
edgejoint(kk,{bound=193},{progression=0},{corner=0})={
  my(step=if(corner,2,4)*kk,base=if(corner,-1-kk^2,-(kk-1)^2),lead=step^2/2,curves=vector(3,idx,ellinit([0,base+(idx-2)*step,0,step^2,0])));if(progression,curves=concat(curves,[ellinit([0,0,0,-step^2,0])]));
  my(dim=#curves,packs=apply(curve->[0,ell2cover(curve)],curves),ids=vector(dim,idx,my(tags=[1]);foreach(packs[idx][2],cov,my(cc=coverchar(cov));tags=concat(tags,apply(prev->sqclass(prev*cc),tags)));select(pos->tags[pos]==if(idx==4,1,2),vector(#tags,j,j))),rows=[[]]);
  foreach(ids,choices,my(extended=List());foreach(rows,row,foreach(choices,pos,listput(extended,concat(row,[pos]))));rows=Vec(extended));
  forprime(pp=3,bound,if(!#rows,break);if(valuation(kk,pp)||sum(idx=1,dim,valuation(curves[idx].disc,pp)!=0),next);
    my(tabs=apply(curve->mwlabels(curve,pp),curves),labs=vector(dim,idx,localbasis(curves[idx],packs[idx],pp,tabs[idx])),allowed=List(),km=Mod(kk,pp));if(sum(idx=1,dim,!#labs[idx]),next);
    for(ww=0,pp,my(xx,mid,extra=pp);if(ww==pp,if(!issquare(Mod(2,pp)),next);xx=pp,mid=Mod(lead,pp)*ww^4+base*ww^2+2;if(!prod(pos=-1,1,issquare(mid+pos*step*ww^2)),next);xx=lift(Mod(lead,pp)*ww^2);if(ww,extra=lift(mid/ww^2)));listput(allowed,vector(dim,idx,tabs[idx][1+if(idx==4,extra,xx)])));
    allowed=Set(allowed);rows=select(row->!!setsearch(allowed,vector(dim,idx,labs[idx][row[idx]])),rows);if(!#rows,return([0,pp])));return([#rows,0]);
};
edgecomplete(bound)={
  my(total=0,sections=0,unresolved=List(),joint=List());for(num=1,bound,for(den=1,num,if(gcd(num,den)!=1,next);foreach([-1,1],sg,my(kk=sg*num/den);total++;if(!valuation(kk,2),next);if(issquare(kk^2-6*kk+1),sections++;next);my(bad=0);forprime(pp=3,193,if(valuation(kk,pp)||issquare(Mod(2,pp)),next);my(km=Mod(kk,pp));if(!sum(ww=0,pp-1,prod(pos=-1,1,issquare(8*km^2*ww^4+(-(km-1)^2+4*pos*km)*ww^2+2))),bad=1;break));if(bad,next);my(res=edgeray(kk));if(res[1]=="torsion" && #res[4],error("nondegenerate hit",kk,res));if(res[1]!="open",next);res=edgejoint(kk);if(res[1],listput(unresolved,kk),listput(joint,[kk,res[2]])))));return([total,sections,Vec(unresolved),Vec(joint)]);
};
