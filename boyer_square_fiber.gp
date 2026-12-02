read("boyer_edge_five.gp");
read("boyer_corner_lift.gp");
fiberforms(fixed,edge)={if(edge,return([[1,1],[-1,1],[-1,1+fixed],[1,1-fixed],[2,1-fixed],[-2,1+fixed]]));return([[1,1],[-1,1],[1,1+fixed],[-1,1-fixed],[-1,1+fixed],[1,1-fixed]])};
fibergrid(fixed,edge,yy)={my(aa=if(edge,yy,fixed),bb=if(edge,fixed-yy,yy),vals=Set(vector(9,idx,1+((idx-1)\3-1)*aa+((idx-1)%3-1)*bb)));return(if(#vals==9 && sum(idx=1,9,issquare(vals[idx]))>=7,[vecmax([abs(aa),abs(bb)]),vecmin([abs(aa),abs(bb)])],[]))};
fibervisit(pt,model,fixed,edge,quart)={fiberchecked++;if(#pt==1 && !quart,return());if(#pt>1 && quart && !pt[1],return());my(yy=if(#pt==1,-model[3],if(quart,model[2]/pt[1]-model[3],pt[1]/model[2])),grid=fibergrid(fixed,edge,yy));if(#grid,listput(fiberhits,grid))};
fibersearch(fixed,edge,inds,radius)={
  local(fiberchecked=0,fiberhits=List());my(model=fibermodel(fiberforms(fixed,edge),inds),curve=model[1],gens=ellrank(curve,1)[4],tors=elltors(curve),pts=[[0]],visit=pt->fibervisit(pt,model,fixed,edge,#inds==4));for(idx=1,#tors[2],my(prev=pts);for(mult=1,tors[2][idx]-1,pts=concat(pts,apply(pt->elladd(curve,pt,ellmul(curve,tors[3][idx],mult)),prev))));foreach(pts,pt,liftwalk(curve,gens,1,radius,pt,visit));return([#gens,fiberchecked,Set(fiberhits)]);
};
fibermodel(forms,inds)={
  my(weights=apply(ff->ff[1],forms),off=apply(ff->ff[2]/ff[1],forms),twist=prod(idx=1,#inds,weights[inds[idx]]),quart=#inds==4,anchor=off[inds[#inds]],scale,shift);
  if(quart,my(dif=vector(3,idx,off[inds[idx]]-anchor));scale=twist*prod(idx=1,3,dif[idx]);shift=vector(3,idx,scale/dif[idx]),scale=twist;shift=vector(3,idx,scale*off[inds[idx]]));my(poly=prod(idx=1,3,x+shift[idx]),curve=ellinit([0,polcoef(poly,2),0,polcoef(poly,1),polcoef(poly,0)]));return([curve,scale,anchor]);
};
fiberscan(fixed,edge)={
  if(fixed<=0 || fixed>=1 || !issquare(1-fixed) || !issquare(1+fixed),error("not a complete pair"));my(forms=fiberforms(fixed,edge),resolved=0,hits=[],unknown=List(),cache=Map());
  for(mask=1,63,my(inds=select(idx->bittest(mask,idx-1),[1,2,3,4,5,6]));if(#inds!=4,next);my(done=0);foreach(concat(vector(4,skip,select(idx->idx!=inds[skip],inds)),[inds]),sub,my(candidates);if(!mapisdefined(cache,sub,&candidates),my(model=fibermodel(forms,sub),curve=model[1]);candidates=if(ellrank(curve)[2],0,if(#sub==3,apply(xx->xx/model[2],torscoords(curve)),concat([-model[3]],apply(xx->model[2]/xx-model[3],select(xx->xx!=0,torscoords(curve))))));mapput(cache,sub,candidates));if(type(candidates)=="t_INT",next);foreach(candidates,yy,my(grid=fibergrid(fixed,edge,yy));if(#grid,hits=setunion(hits,[grid])));done=1;break);if(done,resolved++,listput(unknown,mask)));
  return([resolved,Vec(unknown),hits]);
};
