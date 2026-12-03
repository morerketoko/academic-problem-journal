ncases=0;models=0;after=0;surv=Map();
ktri(v)=2*sum(i=1,3,v[i]^2)-vecsum(v)^2;
checkconic(seven,pts,tang)={ncases++;my(dual=#pts<3,ps=if(dual,tang,pts),ts=if(dual,pts,tang),P=Mat(apply(z->z~,ps[1..3])),inv=P^-1,v=[0,0,0]~,ell);
  if(#ps==4,my(h=inv*ps[4]~);v=[x,1,-(x*h[2]*h[3]+h[1]*h[3])/(h[1]*h[2])]~;ell=P~*ts[1]~,
    my(h=P~*ts[1]~,zero=select(i->!h[i],[1,2,3]));if(#zero>=2,return);if(!#zero,v=[x^2/h[1],1/h[2],(x+1)^2/h[3]]~,my(i=zero[1],j=i%3+1,k=j%3+1);v[i]=x;v[j]=1;v[k]=h[j]/h[k]);ell=P~*ts[2]~);
  my(eq=ktri(vector(3,i,ell[i]*v[i])));if(!eq,error("constraint not finite"));my(fac=factor(eq));foreach(select(z->poldegree(z)==1,Vec(fac[,1])),f,my(z=-polcoef(f,0)/polcoef(f,1),w=subst(v,x,z),a=w[1],b=w[2],c=w[3]);if(a*b*c==0,next);my(M=inv~*[0,c,b;c,0,a;b,a,0]*inv);if(dual,M=M^-1);my(N=M^-1);
    if(sum(i=1,#pts,(pts[i]*M*pts[i]~)!=0)||sum(i=1,#tang,(tang[i]*N*tang[i]~)!=0),next);models++;
    my(ok=1);for(i=1,#tang,for(j=i+1,#tang,foreach(concat(pts,apply(h->Vec(N*h~),tang)),p,my(u=tang[i]*p~,v=tang[j]*p~);if(u*v&&!issquare(u/v),ok=0;break(3)))));if(!ok,next);after++;mapput(surv,[seven,M/content(M)],1));
};
