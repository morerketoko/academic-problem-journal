branchmw(m,cap)={
  my(curve=ellinit([0,47,0,396,0]),base=[9,90],tors=[[0],[0,0],[-11,0],[-36,0]],alive=matrix(8,m,i,j,1),used=0);
  if(ellrank(curve)[1..2]!=[1,1] || elltors(curve)[1]!=4 || ellsaturation(curve,[base],vecmax(factor(m)[,1])+1)!=[base],error("basis check"));
  forprime(p=7,cap,if(curve.disc%p==0 || 3*5*7*11*13%p==0,next);my(ep=ellinit([0,47,0,396,0],p),ex=ellgroup(ep)[1]);if(m%ex,next);used++;my(g=Mod(1,p)*base,ord=ellorder(ep,g));
    for(k=1,4,my(pt=if(k==1,[0],Mod(1,p)*tors[k]));for(n=0,ord-1,my(inf=(#pt==1),v=if(inf,Mod(1,p),pt[1]),den=!inf,common=issquare(v)&&issquare(5*(v+11*den))&&issquare(5*(v+36*den)),ok=[common&&issquare(35*(v+26*den))&&issquare(35*(13*v+198*den)),common&&issquare(15*(v+6*den))&&issquare(75*(v+66*den))]);for(s=1,2,if(!ok[s],forstep(j=n+1,m,ord,alive[k+4*(s-1),j]=0)));pt=elladd(ep,pt,g)))
  );my(counts=vector(8,k,sum(j=1,m,alive[k,j])));if(!alive[1,2]||!alive[5,2]||!alive[1,m]||!alive[5,m],error("known points"));print([m,cap,used,counts]);for(k=1,8,if(counts[k]&&counts[k]<=50,print([k,[j-1|j<-[1..m],alive[k,j]]])));counts
};
