cache=Map();pointcache=Map();solved=0;left=0;hits=Set([]);bounded=Set([]);pairs=0;
grids(forms,params)={my(out=[]);foreach(params,t,if(t>0,my(vals=subst(forms,x,t));if(#Set(vals)==9 && sum(k=1,9,issquare(vals[k]))>=7,my(c=vals[5],a=abs(vals[6]-c),b=abs(vals[8]-c));out=setunion(out,[[c,min(a,b),max(a,b)]/gcd(vals)]))));return(out)};
aptest(forms,slots)={
  foreach([3,5,9,6,10,12,7,11,13,14,15],mask,my(raw=prod(i=1,4,if(bittest(mask,i-1),forms[slots[i]],1)),fac=factor(raw),poly=prod(k=1,matsize(fac)[1],if(fac[k,2]%2,fac[k,1],1)),ans);
    if(poldegree(poly)!=4,next);
    if(!mapisdefined(cache,poly,&ans),ans=quarticsieve(poly);mapput(cache,poly,ans));
    if(ans,solved++;if(hammingweight(mask)==2,pairs++);my(cand=setunion(ans[1],Set(apply(z->-polcoef(z,0)/polcoef(z,1),select(z->poldegree(z)==1,Vec(fac[,1]))))));hits=setunion(hits,grids(forms,cand));return));
  left++;
  if(descentmode,my(prev=consolved);conic(forms,slots);if(descentmode==2&&prev==consolved,involution(forms,slots));return);
  foreach([7,11,13,14],mask,my(poly=prod(i=1,4,if(bittest(mask,i-1),forms[slots[i]],1)),params);if(!poldisc(poly),next);
    if(!mapisdefined(pointcache,poly,&params),params=Set(apply(pt->pt[1],hyperellratpoints(poly,10000)));mapput(pointcache,poly,params));bounded=setunion(bounded,grids(forms,params));return);
  error("no sextic");
};
