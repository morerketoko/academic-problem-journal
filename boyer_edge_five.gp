read("boyer_edge_ray.gp");
fiveback(kk,xx)={
  my(base=-(kk-1)^2,plus,minus,hits=[]);if(!issquare((xx-base+8*kk)/2,&plus)||!issquare((xx-base-8*kk)/2,&minus),return([]));
  foreach([-1,1],sg,my(ww=abs((plus+sg*minus)/(4*kk)));if(raycheck(kk,ww),hits=setunion(hits,[ww])));return(hits);
};
fivequot(kk,inds)={
  return(fiveoffsetquot([0,4*kk,-4*kk,(kk-1)^2+8*kk,(kk-1)^2-8*kk],inds));
};
fiveoffsetquot(off,inds,{weights=[1,1,1,2,2]})={
  my(twist=prod(idx=1,#inds,weights[inds[idx]]),quart=#inds==4,anchor=off[inds[#inds]],scale,shift,tag);
  if(quart,my(dif=vector(3,idx,off[inds[idx]]-anchor));scale=twist*prod(idx=1,3,dif[idx]);shift=vector(3,idx,scale/dif[idx]);tag=vector(3,idx,sqclass(shift[idx]*weights[inds[idx]]*weights[inds[4]])),scale=twist;shift=vector(3,idx,scale*off[inds[idx]]);tag=vector(3,idx,sqclass(scale*weights[inds[idx]])));
  my(poly=prod(idx=1,3,x+shift[idx]),curve=ellinit([0,polcoef(poly,2),0,polcoef(poly,1),polcoef(poly,0)]));return([curve,shift,tag,scale,anchor]);
};
fivekummer(shift,pt)={if(#pt==1,return([1,1,1]));return(vector(3,idx,sqclass(if(pt[1]+shift[idx],pt[1]+shift[idx],prod(j=1,3,if(j==idx,1,shift[j]-shift[idx]))))))};
fivestatus(kk,{effort=0})={
  return(fiveoffsetstatus([0,4*kk,-4*kk,(kk-1)^2+8*kk,(kk-1)^2-8*kk],xx->fiveback(kk,xx),effort));
};
fiveoffsetstatus(off,back,effort,{weights=[1,1,1,2,2]})={
  my(exc=[]);if(#Set(off)!=#off,return(["collision"]));foreach(off,dd,exc=setunion(exc,back(-dd)));
  for(mask=1,2^#off-1,my(inds=select(idx->bittest(mask,idx-1),vector(#off,i,i)));if(#inds!=3 && #inds!=4,next);my(model=fiveoffsetquot(off,inds,weights),curve=model[1],shift=model[2],rr=ellrank(curve,effort),tors=elltors(curve));
    if(!rr[2],my(out=exc);foreach(torscoords(curve),xx,if(#inds==4 && !xx,next);out=setunion(out,back(if(#inds==3,xx/model[4],model[4]/xx-model[5]))));return(["finite",inds,out]));
    if(rr[2]+2>12,next);my(tags=[[1,1,1]]);foreach(concat(tors[3],rr[4]),pt,my(cc=fivekummer(shift,pt));tags=setunion(tags,Set(apply(prev->vector(3,idx,sqclass(prev[idx]*cc[idx])),tags))));if(#tags==2^(rr[2]+2) && !setsearch(tags,model[3]),return(["class",inds,exc])));return(["open"]);
};
fiveatlas(bound)={
  my(cert=edgecomplete(bound),left=List(),closed=List());foreach(cert[3],kk,my(res=fivestatus(kk,1));if(res[1]=="open",res=fivestatus(kk,2));if((res[1]=="finite" || res[1]=="class") && !#res[3],listput(closed,kk),listput(left,[kk,res])));return([cert[1],cert[2],#cert[3],#closed,Vec(left)]);
};
