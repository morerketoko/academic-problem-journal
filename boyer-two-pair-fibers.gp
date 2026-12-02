pairfibers()={
  my(g=y+I,h=x+I,cc=norm(g)*norm(h),u=imag((g*h)^2),v=imag((conj(g)*h)^2));
  my(layouts=[[u,v],[(u+v)/2,(u-v)/2],[u,u-v],[u,u+v],[v,v-u],[v,v+u]],exceptional=[],count=0);
  for(layout=1,6,my(a=layouts[layout][1],b=layouts[layout][2],rest=List([cc]),bad=[]);
    foreach([a,b,a+b,a-b],s,if(s!=u&&s!=-u&&s!=v&&s!=-v,listput(rest,cc+s);listput(rest,cc-s)));
    if(#rest!=5,error("wrong slot count"));
    for(i=1,5,for(j=i+1,5,for(k=j+1,5,my(f=rest[i]*rest[j]*rest[k]);
      if(poldegree(f,x)!=6,error("wrong degree"));
      my(d=poldisc(f,x));if(!d,error("identically singular"));
      my(ff=factor(d));for(n=1,matsize(ff)[1],my(z=ff[n,1]);if(poldegree(z,y)==1,bad=setunion(bad,[-subst(z,y,0)/pollead(z,y)])));count++)));
    print([layout,bad]);exceptional=setunion(exceptional,bad));
  print([count,exceptional]);
};
pairfibers();
pairscan(g,bound)={
  my(h=x+I,cc=norm(g)*norm(h),u=imag((g*h)^2),v=imag((conj(g)*h)^2));
  my(layouts=[[u,v],[(u+v)/2,(u-v)/2],[u,u-v],[u,u+v],[v,v-u],[v,v+u]],hits=[]);
  for(layout=1,6,my(a=layouts[layout][1],b=layouts[layout][2],rest=List([cc]));
    foreach([a,b,a+b,a-b],s,if(s!=u&&s!=-u&&s!=v&&s!=-v,listput(rest,cc+s);listput(rest,cc-s)));
    for(i=1,5,for(j=i+1,5,for(k=j+1,5,my(f=rest[i]*rest[j]*rest[k]);
      foreach(hyperellratpoints(f,bound),pt,my(t=pt[1],cen=subst(cc,x,t),aa=abs(subst(a,x,t)),bb=abs(subst(b,x,t)));
        if(#Set([0,aa,bb,aa+bb,abs(aa-bb)])==5&&vecmin(vector(3,n,issquare(subst(rest[[i,j,k][n]],x,t)))),my(d=gcd(cen,gcd(aa,bb)));hits=setunion(hits,[[cen,min(aa,bb),max(aa,bb)]/d])))))));
  print([g,bound,hits]);
};
pairscan(13+I,10000);
