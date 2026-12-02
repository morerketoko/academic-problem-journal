quintic=4*x^5-x^4-12*x^3+6*x^2+8*x-9;
fac13=factormod(quintic,13)[2,1];if(poldegree(fac13)!=4,error("quartic prime"));
gen13=ffgen(fac13,'g);ringpol=Mod(1,169)*lift(fac13);start=Mod(Mod(1,169)*x,ringpol);
invunit(value)={my(answer=value^(13*(13^4-1)-1));if(answer*value!=1,error("nonunit denominator"));answer};
root169=start-subst(quintic,x,start)*invunit(subst(deriv(quintic),x,start));
if(subst(quintic,x,root169)!=0,error("Hensel lift"));
sumpt(left,right,quad,lin,dbl)={my(slope,xx);if(dbl,slope=(3*left[1]^2+2*quad*left[1]+lin)*invunit(2*left[2]),slope=(left[2]-right[2])*invunit(left[1]-right[1]));xx=slope^2-quad-left[1]-right[1];[xx,slope*(left[1]-xx)-left[2]]};
verify(e)={my(k=gen13-e,curve13=ellinit([0,-k*gen13,0,-2*k^2,2*gen13*k^3]),ord13=ellorder(curve13,[k*e,k^2]),k2=root169-e,quad=-k2*root169,lin=-2*k2^2,base=[k2*e,k2^2],pt=base,bits=binary(ord13-1),dx);for(j=2,#bits,pt=sumpt(pt,pt,quad,lin,1);if(bits[j],pt=sumpt(pt,base,quad,lin,0)));dx=liftall((pt[1]-base[1])*invunit(k2));if(content(dx)%13,error("incorrect reduction"));my(test=Mod(1,13)*(dx/13));print([e,ord13,test]);if(poldegree(test)<1,error("rational tangent"))};
verify(-1);verify(1);
