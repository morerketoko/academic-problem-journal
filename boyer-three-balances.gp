q=[23,205,289,373,425,527,565];
slots=[[-1,-1],[-1,0],[-1,1],[0,-1],[0,0],[1,-1],[1,0]];
roots(f)={my(ff=factor(f));return(select(v->v!=oo,vector(matsize(ff)[1],i,my(z=ff[i,1]);if(poldegree(z)==1,-polcoef(z,0)/polcoef(z,1),oo))))};
stats=[0,0,0,0];hits=[];
balance(pairs,free)={
  my(s=vector(7,j,(slots[j][1]+x*slots[j][2])/q[j]^2),h=vector(3,j,(s[pairs[j][1]]-s[pairs[j][2]])/4),m=vector(3,j,(s[pairs[j][1]]+s[pairs[j][2]])/2));
  if(matrank(matrix(3,2,i,j,polcoef(h[i],j-1)))!=2,error("zero-sum branch"));
  my(d=[h[1]^2-h[2]^2,h[1]^2-h[3]^2],l=[m[1]-m[2],m[1]-m[3]],f=d[1]*l[2]-d[2]*l[1]);if(!f,error("whole pencil"));stats[1]++;
  foreach(concat(roots(f),[oo]),v,my(aa=if(v==oo,0,1),bb=if(v==oo,1,v),dd=vector(2,j,if(v==oo,polcoef(d[j],2),subst(d[j],x,v))),ll=vector(2,j,if(v==oo,polcoef(l[j],1),subst(l[j],x,v))));
    if(dd==[0,0],if(ll==[0,0],error("full ray"));next);my(k=if(dd[1],ll[1]/dd[1],ll[2]/dd[2]));if(!k||k*dd!=ll,next);stats[2]++;
    my(hh=if(v==oo,polcoef(h[1],1),subst(h[1],x,v)),mm=if(v==oo,polcoef(m[1],1),subst(m[1],x,v)),t=1+k^2*hh^2-k*mm,cen=t*180625,a=t*138600+k*aa,b=t*41496+k*bb);
    my(vals=vector(7,j,cen+slots[j][1]*a+slots[j][2]*b));for(j=1,7,if(j!=free&&!issquare(vals[j]),error("six-square verification")));if(!issquare(vals[free]),next);stats[3]++;
    if(#Set([0,abs(a),abs(b),abs(a+b),abs(a-b)])==5,stats[4]++;hits=setunion(hits,[[cen,min(abs(a),abs(b)),max(abs(a),abs(b))]/gcd([cen,a,b])]));
  );
};
matchpairs(left,pairs,free)={if(!#left,balance(pairs,free);return());for(j=2,#left,matchpairs(setminus(left,[left[1],left[j]]),concat(pairs,[[left[1],left[j]]]),free))};
for(j=1,7,matchpairs(setminus([1..7],[j]),[],j));print([stats,hits]);
