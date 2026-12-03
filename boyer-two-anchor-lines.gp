okgrid(forms,t)={my(vals=apply(f->subst(f,x,t),forms)); #Set(vals)==9 && sum(i=1,9,issquare(vals[i]))>=7}
explore(forms,sub,base,quart,lead,curve,rank)={
  my(gens=rank[4],r=min(2,#gens),tors=elltors(curve),pt,shift,z,t,vals);
  if(!r,return());
  for(i=-5,5,for(j=if(r==2,-5,0),if(r==2,5,0),
    if(i<0 || (!i && j<=0),next);
    pt=ellmul(curve,gens[1],i);if(j,pt=elladd(curve,pt,ellmul(curve,gens[2],j)));
    for(a=0,tors[2][1]-1,for(b=0,if(#tors[2]>1,tors[2][2]-1,0),
      shift=elladd(curve,pt,ellmul(curve,tors[3][1],a));if(b,shift=elladd(curve,shift,ellmul(curve,tors[3][2],b)));
      if(#shift==1,next);z=shift[1]/lead;if(quart && !z,next);t=if(quart,base+1/z,z);
      if(mapisdefined(seen,t),next);mapput(seen,t,1);vals=apply(f->subst(f,x,t),forms);
      if(#Set(vals)<9,next);my(count=sum(k=1,9,issquare(vals[k])));if(count>=6,six++;maxbits=max(maxbits,logint(denominator(t),2)+1));
      if(count>=7,print("SOLUTION ",[forms,t]));
    ))))
}
checkcurve(forms,sub)={
  my(poly=prod(j=1,#sub,forms[sub[j]]),base=0,quart=(#sub==4),lead,coeffs,curve,rank,tors,pt,z,t);
  if(poldegree(gcd(poly,deriv(poly)))>0,return(0));
  if(quart,base=-polcoef(forms[sub[1]],0)/polcoef(forms[sub[1]],1);poly=simplify(x^4*subst(poly,x,base+1/x)));
  lead=pollead(poly);coeffs=vector(3,j,polcoef(poly,3-j)*lead^(j-1));
  curve=ellinit([0,coeffs[1],0,coeffs[2],coeffs[3]]);
  rank=ellrank(curve);if(rank[2]!=0,explore(forms,sub,base,quart,lead,curve,rank);return(0));
  if(quart && okgrid(forms,base),print("SOLUTION ",[forms,base]));
  tors=elltors(curve);
  for(i=0,tors[2][1]-1,for(j=0,if(#tors[2]>1,tors[2][2]-1,0),
    pt=ellmul(curve,tors[3][1],i);if(j,pt=elladd(curve,pt,ellmul(curve,tors[3][2],j)));
    if(#pt==1,next);z=pt[1]/lead;if(quart && !z,next);t=if(quart,base+1/z,z);
    if(okgrid(forms,t),print("SOLUTION ",[forms,t]));
  ));1
}
runline(d,kind)={
  seen=Map();six=0;maxbits=0;setrand(1);
  my(forms=vector(9,i,my(a=(i-1)\3,b=(i-1)%3);1+d*a+x*(b-if(kind==2,a,kind))),off=select(i->poldegree(forms[i])==1,[1..9]),left=List());
  for(mask=1,63,if(hammingweight(mask)!=4,next);my(sel=select(i->bittest(mask,i-1),[1..6]),sub=apply(i->off[i],sel),done=0);
    for(k=1,5,my(part=if(k==5,sub,vector(3,j,sub[j+(j>=k)])));if(checkcurve(forms,part),done=1;break));
    if(!done,listput(left,mask)));
  print([d,kind,Vec(left),#seen,six,maxbits])
}
forstep(d=24,840,816,for(kind=0,2,runline(d,kind)))
