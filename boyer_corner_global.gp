read("boyer_factor_ratio.gp");
globalcorner(w)={
  my(aa=2-1/w^2,dd=2-w^2,curve,coords,root,points,degenerate,hits);
  for(reverse=0,1,my(lead=if(reverse,dd,aa),constant=if(reverse,aa,dd));curve=ellinit([0,-4/lead,0,4*constant/lead,0]);
    if(ellrank(curve)[2],next);coords=torscoords(curve);points=[];hits=[];degenerate=issquare(aa) || issquare(dd);
    for(idx=1,#coords,if(!issquare((coords[idx]-constant)/lead,&root) || !root,next);my(zz=if(reverse,1/abs(root),abs(root)),mid=aa*zz^2+dd,cc=1+zz^2,off=mid-cc,vals);
      if(sum(pos=-1,1,issquare(mid+2*pos*zz))!=3,next);points=setunion(points,[zz]);vals=Set(vector(9,pos,cc+((pos-1)\3-1)*off+((pos-1)%3-1)*2*zz));if(#vals!=9,degenerate=1;next);if(sum(pos=1,9,issquare(vals[pos]))<7,error("grid count"));hits=setunion(hits,[vals/content(vals)])
    );return([1,degenerate,points,hits,reverse,ellrank(curve)[1..2],coords])
  );return([0]);
};
cornerbatch(ratios)={
  my(empty=0,degenerate=0,solved=0,uncertain=0,out);
  for(idx=1,#ratios,out=globalcorner(ratios[idx]);if(!out[1],uncertain++;next);if(#out[4],solved++;print([ratios[idx],out[4]]),if(out[2],degenerate++,empty++)));
  print([#ratios,empty,degenerate,solved,uncertain]);
};
