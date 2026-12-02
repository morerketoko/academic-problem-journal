quarticfinite(rad)={
  my(anchor,root,found=0,shifted,aa,bb,cc,dd,curve,rank,tors,group=[[0]],old,xx,inv,candidates);
  for(den=1,8,for(num=-12,12,if(gcd(num,den)!=1,next);anchor=num/den;if(issquare(subst(rad,x,anchor),&root) && root,found=1;break(2))));
  if(!found,return([0,[]]));shifted=subst(rad,x,x+anchor);aa=polcoef(shifted,4);bb=polcoef(shifted,3);cc=polcoef(shifted,2);dd=polcoef(shifted,1);
  curve=ellinit([0,cc,0,dd*bb-4*root^2*aa,root^2*bb^2+aa*dd^2-4*root^2*aa*cc]);if(!#curve,error("singular quartic"));
  rank=ellrank(curve);if(rank[2]!=0,return([0,[]]));tors=elltors(curve);for(idx=1,#tors[2],old=group;group=concat(vector(tors[2][idx],pos,vector(#old,sub,elladd(curve,old[sub],ellmul(curve,tors[3][idx],pos-1))))));if(#group!=tors[1],error("torsion"));
  candidates=[anchor];for(idx=1,#group,if(#group[idx]==1,next);xx=group[idx][1];inv=(xx^2-4*root^2*aa)*x^2+(-2*dd*xx-4*root^2*bb)*x+dd^2-4*root^2*(xx+cc);if(!inv,error("zero inverse"));candidates=setunion(candidates,Set(apply(sol->sol+anchor,nfroots(,inv)))));
  return([1,candidates]);
};
localrows(forms)={
  my(tests=[16,81,25,49,11,13,17,19,23,29,31],out=List(),modu,prime,squares,co,divisor,mask,possible);
  for(test=1,#tests,modu=tests[test];prime=factorint(modu)[1,1];squares=Set(vector(modu,idx,(idx-1)^2%modu));
    co=matrix(5,3,row,col,polcoef(forms[row],col-1));for(row=1,5,divisor=prime^(2*floor(valuation(content(forms[row]),prime)/2));for(col=1,3,co[row,col]=lift(Mod(co[row,col]/divisor,modu))));possible=[];
    for(chart=0,1,for(idx=0,if(chart,modu/prime-1,modu-1),my(hh=if(chart,1,idx),jj=if(chart,idx*prime,1));mask=sum(row=1,5,2^(row-1)*!!setsearch(squares,(co[row,1]*jj^2+co[row,2]*hh*jj+co[row,3]*hh^2)%modu));possible=setunion(possible,[mask])));listput(out,possible));return(Vec(out));
};
descent(q,r,s)={
  my(cen=(1+x^2)/2,first=(1-x^2)/2,second=(q^2-r^2)*first/s^2-2*q*r*x/s^2,slots=[[1,0],[0,1],[1,1],[1,-1]],det,hor,ver,remaining,cells,cache,cert,model,vals,hits=[],covered=0,pairs=0,layoutcounts=List());
  if(q^2+r^2!=s^2,error("rotation"));
  for(left=1,3,for(right=left+1,4,
    det=slots[left][1]*slots[right][2]-slots[right][1]*slots[left][2];hor=(slots[right][2]*first-slots[left][2]*second)/det;ver=(slots[left][1]*second-slots[right][1]*first)/det;
    cells=[cen,cen+hor,cen-hor,cen+ver,cen-ver,cen+hor+ver,cen+hor-ver,cen-hor+ver,cen-hor-ver];remaining=List([1]);for(idx=1,4,if(idx!=left && idx!=right,if(idx==3,listput(remaining,6);listput(remaining,9),if(idx==4,listput(remaining,7);listput(remaining,8),listput(remaining,2*idx);listput(remaining,2*idx+1)))));
    my(masks=localrows(vector(5,idx,cells[remaining[idx]])));
    cache=matrix(5,5);for(one=1,4,for(two=one+1,5,cache[one,two]=quarticfinite(cells[remaining[one]]*cells[remaining[two]]);pairs+=cache[one,two][1]));my(before=covered);
    for(one=1,3,for(two=one+1,4,for(three=two+1,5,model=[one,two,three];my(want=sum(idx=1,3,2^(model[idx]-1)));if(sum(idx=1,#masks,!#select(bits->bitand(bits,want)==want,masks[idx])),covered++;next);cert=0;for(a=1,2,for(b=a+1,3,if(cache[model[a],model[b]][1],cert=cache[model[a],model[b]];break(2))));if(!cert,next);covered++;
      for(idx=0,#cert[2],vals=if(idx,vector(9,pos,subst(cells[pos],x,cert[2][idx])),vector(9,pos,polcoef(cells[pos],2)));if(#Set(vals)!=9,next);if(sum(pos=1,3,issquare(vals[remaining[model[pos]]]))!=3,next);if(sum(pos=1,9,issquare(vals[pos]))<7,error("grid"));hits=setunion(hits,[Set(vals/content(vals))]))
    )));listput(layoutcounts,covered-before)
  ));print([[q,r,s],pairs,covered,Vec(layoutcounts),hits]);
};
