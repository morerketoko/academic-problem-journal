read("boyer_corner_lift.gp");
gapvisit(pt)={if(#pt==2,listput(gapcoords,pt[1]))};
gapcenters(delta,radius)={
  my(curve=ellinit([0,0,0,-delta^2,0]),rr=ellrank(curve,1),gens=apply(pt->ellmul(curve,pt,2),rr[4]));local(gapcoords=List());liftwalk(curve,gens,1,radius,[0],gapvisit);my(coords=Set(gapcoords));foreach(coords,cc,if(!prod(sg=-1,1,issquare(cc+sg*delta)),error("not a square progression")));return([rr[1..2],#gens,coords]);
};
gapcheck(delta,cc,anchor)={
  my(off=abs(anchor-cc));if(!off || off==delta || off==2*delta || delta==2*off,return([]));my(rest=2*cc-anchor);if(!sum(sg=-1,1,issquare(rest+sg*delta)),return([]));my(vals=[cc,max(off,delta),min(off,delta)]);return(vals/content(vals));
};
gapscan(delta,radius)={
  my(data=gapcenters(delta,radius),coords=data[3],hits=[],pairs=0);foreach(coords,cc,foreach(coords,anchor,if(cc==anchor,next);pairs++;my(grid=gapcheck(delta,cc,anchor));if(#grid,hits=setunion(hits,[grid]))));return([data[1],data[2],#coords,pairs,hits]);
};
gapatlas(bound,radius)={
  my(norms=0,points=0,pairs=0,hits=List());for(delta=1,bound,if(!issquarefree(delta),next);norms++;my(out=gapscan(delta,radius));points+=out[3];pairs+=out[4];if(#out[5],listput(hits,[delta,out[5]])));return([norms,points,pairs,Vec(hits)]);
};
