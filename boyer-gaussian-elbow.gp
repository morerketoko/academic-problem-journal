elbow(g,b,c)={
  my(h=(g^2+b*conj(g)^2)*(x+I)^2+c*g^2*(x-I)^2);
  my(f=real(h)^2+imag(h)^2,v=Vecrev(f));
  my(a=v[5],d=v[4],e=v[3],k=v[2],l=v[1]);
  my(ii=12*a*l-3*d*k+e^2,jj=72*a*e*l+9*d*e*k-27*a*k^2-27*d^2*l-2*e^3);
  if(!poldisc(f),error("singular quartic"));
  my(curve=ellminimalmodel(ellinit([-27*ii,-27*jj])),rr=ellrank(curve));
  if(rr[2],return([rr[2],0,[]]));
  my(points=hyperellratpoints(f,300),size=elltors(curve)[1]);
  if(#points+2*issquare(a)!=size,error("incomplete point list"));
  my(ns=Set(vector(#points,j,numerator(points[j][1])^2+denominator(points[j][1])^2)));
  if(issquare(a),ns=setunion(ns,[1]));
  return([0,size,ns]);
};
audit(p)={
  my(g=0);for(i=1,sqrtint(p),if(issquare(p-i^2),g=i+I*sqrtint(p-i^2);break));
  my(ok=1,ns=[]);forstep(b=-1,1,2,forstep(c=-2,2,4,my(v=elbow(g,b,c));if(v[1],ok=0,ns=setunion(ns,v[3]))));
  print([p,ok,ns]);
};
forprime(p=5,97,if(p%4==1,audit(p)));
