default(parisize,268435456);
read("boyer_section_intersections.gp");
support(f)={my(ff=factor(f),cc=factor(abs(content(f))));concat(concat([-1],Vec(cc[,1])),Vec(ff[,1]))};
faithful(s,t)={my(classes=[1]);for(j=1,#s,my(v=core(numerator(subst(s[j],z,t))*denominator(subst(s[j],z,t))));if(!v,return(0));classes=Set(concat(classes,[core(v*d)|d<-classes]));if(#classes!=2^j,return(0)));1};
rankbound(h,k,t)={my(m=1-z^2,n=2*z,q=1+z^2,L=(m+k*n)^2,G=-4*(h*q^2+k*(m^2-n^2)),C=2*q^2-12*k*m*n,A=C+6*L,B=8*L^2+4*C*L-G^2,D=A^2-4*B,ss=support(B),dd=support(D));if(!faithful(ss,t)||!faithful(dd,t),error("specialization"));my(E=ellinit([0,subst(A,z,t),0,subst(B,z,t),0]),rk=ellrank(E));if(rk[2]!=2,error("upper bound"));sections(h,k,1,0,1,1);print([h,k]," rank 2 at generic point; upper bound witness ",t)};
forstep(k=-1,1,2,for(h=-2,2,if(h,rankbound(h,k,if(abs(h)==1,if(h*k==1,-4,-14),if(h*k==2,-13,-12))))));
if(#run(3,2,1),error("inspect hits"));
