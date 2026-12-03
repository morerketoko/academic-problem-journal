layouts=0;parallel=0;duplicate=0;hist=vector(20);solved=0;found=[];bounded=[];quart=Map();points=Map();
sidcheck(fs,params,den)={my(out=[]);foreach(params,t,if(t<=0||t>=1/2||!subst(den,x,t),next);my(vals=subst(fs,x,t));if(#Set(vals)==9&&sum(j=1,9,issquare(vals[j]))>=7,my(c=vals[5],a=abs(vals[6]-c),b=abs(vals[8]-c));out=setunion(out,[[c,min(a,b),max(a,b)]/gcd(vals)])));return(out)};
sidon(w,inds,det,weights,extra)={
  layouts++;my(z=[0,x,1-x,1],den=2*w*z~,num=-w*apply(t->t^2,z)~);if(!den,if(!num,error("dependent identity"));parallel++;return);
  my(div=gcd(num,den));num/=div;den/=div;my(roots=apply(t->(num+den*t)^2,z),a=roots[inds[1]],b=roots[inds[2]],c=roots[inds[3]]);
  my(fs=apply(v->det*(det*a+v[1]*(b-a)+v[2]*(c-a)),weights));if(#Set(fs)!=9,duplicate++;return);
  for(i=1,3,for(j=i+1,4,for(k=j+1,5,my(f=[fs[extra[i]],fs[extra[j]],fs[extra[k]]],odd=0,all=[],no=0);
    foreach(f,g,if(!g,error("zero cell"));my(fa=factor(g),ls=select(h->fa[h,2]%2,[1..matsize(fa)[1]]));all=setunion(all,Set(apply(h->fa[h,1],ls)));if(poldegree(g)%2,odd=1));
    my(count=odd+sum(h=1,#all,poldegree(all[h])),prodall=prod(jj=1,3,f[jj]));hist[count+1]++;if(!poldisc(prodall)||poldegree(prodall)!=count||!(count==6||count==12),error("genus certificate"));
    my(done=0);foreach([1,2,4,3,5,6],mask,my(poly=prod(jj=1,3,if(bittest(mask,jj-1),f[jj],1)),ans);if(poldegree(poly)!=4,next);my(cc=content(poly));poly=poly/cc*core(numerator(cc)*denominator(cc));if(!mapisdefined(quart,poly,&ans),ans=quarticsieve(poly);mapput(quart,poly,ans));if(ans,solved++;found=setunion(found,sidcheck(fs,ans[1],den));done=1;break));
    if(!done,my(poly=if(count==6,prodall,f[1]*f[2]),ans,cc=content(poly));poly=poly/cc*core(numerator(cc)*denominator(cc));if(!mapisdefined(points,poly,&ans),ans=Set(apply(pt->pt[1],hyperellratpoints(poly,5000)));mapput(points,poly,ans));bounded=setunion(bounded,sidcheck(fs,ans,den))))));
};
