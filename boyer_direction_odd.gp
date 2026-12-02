slots=[1,0;0,1;1,1;1,-1];
delta(z,ii)=(z^2-z^(-2))/(2*ii);
verify(m,n,q,p,i,j)={
  my(ii=sqrt(-1+O(p^90)),ratio=(m+ii*n)/q,e=valuation(q,p));
  if(valuation(ratio,p)<0,ii=-ii;ratio=(m+ii*n)/q);if(valuation(ratio,p)!=e,error("direction valuation"));
  my(diagpair=(i==3 && j==4),z);
  if(diagpair && p%8==5,
    if(e%2,for(u=1,p-1,if(kronecker(u,p)==1 && kronecker(2*u,p)!=-1,error("squareclass")));return(0));
    my(s=1/ratio);if(!issquare(s),s*=ii);if(!issquare(s),error("half rotation"));z=sqrt(s)*(1+p^12),
    if(!e,error("outside scope"));z=1+p^12);
  my(first=delta(z,ii),second=delta(z*ratio,ii),sub=matrix(2,2,r,c,slots[[i,j][r],c]));
  forstep(sign=-1,1,2,my(ab=sub^-1*[first,sign*second]~,grid=vector(9,l,1+(((l-1)\3)-1)*ab[1]+(((l-1)%3)-1)*ab[2]));
    if(!prod(l=1,9,issquare(grid[l])),error("local square"));for(a=1,8,for(b=a+1,9,if(grid[a]==grid[b],error("collision")))));1;
};
run()={my(dirs=0,rejected=0,witnesses=0,extra=0);
  for(a=2,22,for(b=1,a-1,my(q=a^2+b^2);if(q>500||gcd(a,b)!=1||(a+b)%2==0,next);my(fac=factor(q),bad=0,m=a^2-b^2,n=2*a*b);dirs++;
    for(k=1,matsize(fac)[1],my(p=fac[k,1]);for(i=1,3,for(j=i+1,4,my(ok=verify(m,n,q,p,i,j));if(ok,witnesses++,bad=1))));
    if(bad,rejected+=8;if(q%8==1,extra+=8));
    forprime(p=5,53,if(p%8==5 && q%p,if(!verify(m,n,q,p,3,4),error("unit direction"));witnesses++))));
  print("directions ",dirs," rejected marked layouts ",rejected," extra vs parity ",extra," local witnesses ",witnesses);
};
run();
