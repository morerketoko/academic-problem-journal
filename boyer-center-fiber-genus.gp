fiber(weights,i,j,divisor)={
  my(g=y+I,z=[weights[1]*g^2*(x+I)^2,weights[2]*conj(g)^2*(x+I)^2,weights[3]*g^2*(x-I)^2]);
  my(h=vecsum(z),f=real(h*conj(h)),p=(y^2+1)*(x^2+1));
  my(d=imag(conj(h)*(z[i]-z[j]))/divisor,k=d^2-p^2*f,v=real(conj(h)*z[1]));
  my(tests=[pollead(k,x),poldisc(k,x),polresultant(k,f,x),polresultant(k,v,x),poldisc(f,x),pollead(f,x)],exc=[]);
  if(poldegree(f,x)!=4||poldegree(k,x)!=8,error("unexpected degrees"));
  for(t=1,#tests,if(!tests[t],error("vanishing invariant: ",[weights,i,j,t]));my(ff=factor(tests[t]));for(n=1,matsize(ff)[1],my(u=ff[n,1]);if(poldegree(u,y)==1,exc=setunion(exc,[-subst(u,y,0)/pollead(u,y)]))));
  print([weights,i,j,exc]);
};
forstep(b=-1,1,2,forstep(c=-1,1,2,for(i=1,2,for(j=i+1,3,fiber([1,b,c],i,j,1)))));
forstep(b=-1,1,2,forstep(c=-1,1,2,fiber([2,b,c],2,3,2);fiber([1,2*b,c],1,3,2);fiber([1,b,2*c],1,2,2)));
