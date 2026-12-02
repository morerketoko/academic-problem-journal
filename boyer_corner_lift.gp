liftcheck(w,zz)={
  my(aa=2-1/w^2,dd=2-w^2,mid=aa*zz^2+dd,center=1+zz^2,offset=mid-center,vals);
  if(!zz || sum(sign=-1,1,issquare(mid+2*sign*zz))!=3,return(0));
  vals=Set(vector(9,pos,center+((pos-1)\3-1)*offset+((pos-1)%3-1)*2*zz));if(#vals!=9,return(1));if(sum(pos=1,9,issquare(vals[pos]))<7,error("invalid grid"));return(2);
};
liftparams(aa,dd,point)={
  if(#point==1 || !issquare(point[1]/aa),return([]));my(hh=point[1]/(2*aa));
  if(point[1]==1,return(if(point[2]==1,[(hh-2*dd)/2],[])));return([(point[2]/(2*aa)-hh)/(point[1]-1)]);
};
liftwalk(curve,gens,idx,left,point,visit)={
  if(idx>#gens,visit(point);return());my(step=gens[idx],current=ellsub(curve,point,ellmul(curve,step,left)));for(coeff=-left,left,liftwalk(curve,gens,idx+1,left-abs(coeff),current,visit);if(coeff<left,current=elladd(curve,current,step)));
};
liftvisit(w,aa,dd,pt)={checked++;foreach(liftparams(aa,dd,pt),zz,if(!zz,next);finite++;my(tag=liftcheck(w,zz));if(tag==1,listput(degen,abs(zz)));if(tag==2,listput(hits,abs(zz))))};
liftsearch(w,{radius=4})={
  local(checked=0,finite=0,degen=List(),hits=List());my(aa=2-1/w^2,dd=2-w^2,curve=ellinit([0,-4*aa*dd,0,4*aa*dd,0]),rankdata=ellrank(curve),gens=rankdata[4],tors=elltors(curve),points=[[0]]);
  for(idx=1,#tors[2],my(prev=points);for(mult=1,tors[2][idx]-1,points=concat(points,apply(pt->elladd(curve,pt,ellmul(curve,tors[3][idx],mult)),prev))));
  my(visit=pt->liftvisit(w,aa,dd,pt));
  foreach(points,pt,liftwalk(curve,gens,1,radius,pt,visit));return([checked,finite,Set(degen),Set(hits)]);
};
