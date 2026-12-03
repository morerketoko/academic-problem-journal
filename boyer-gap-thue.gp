gapthue(a,c,b,d)={
  my(sol=[1,sqrtint(a+c),sqrtint(b+d)]~,form=matdiagonal([a*d-b*c,-d,c]));if(sol~*form*sol,error("bad conic point"));
  my(mat=qfparam(form,sol,1),v=mat*[x^2,x,1]~,f=(v[2]^2-a*v[1]^2)/c,den=denominator(Vec(f)),bound=matsnf(mat)[1]);
  if((v[3]^2-b*v[1]^2)/d!=f||!polisirreducible(den*f),error("quartic certificate"));
  my(init=thueinit(den*f,1),answers=[],tested=0,solutions=0);
  fordiv(bound,g,my(pts=thue(init,den*g^2));tested++;solutions+=#pts;
    foreach(pts,pt,my(m=pt[1],n=pt[2]);if(gcd(m,n)!=1,next);my(vec=mat*[m^2,m*n,n^2]~);if(gcd(Vec(vec))!=g,next);
      my(p=abs(vec[1])/g,u=abs(vec[2])/g,w=abs(vec[3])/g);if(u^2!=a*p^2+c||w^2!=b*p^2+d,error("false solution"));answers=setunion(answers,[p])));
  print([[a,c,b,d],bound,tested,solutions,answers]);return(answers);
};
foreach([[90,10,198,-2],[80,20,208,-12],[20,80,52,-48],[2,-1,30,19],[10,90,22,-18]],v,gapthue(v[1],v[2],v[3],v[4]));
