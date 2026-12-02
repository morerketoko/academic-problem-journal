read("boyer_direction_scan.gp");
if(finite(x^4+1)!=[1,[-1,0,1]],error("rank zero control"));
checkall()={
  my(count=0,excluded=0,openm=0);
  for(a=2,22,for(b=1,a-1,my(q=a^2+b^2);if(q>500 || gcd(a,b)!=1 || (a+b)%2==0,next);
    my(ans=direction(a^2-b^2,2*a*b,q));if(ans[2] || #ans[4] || ans[1]!=8*(q%8==5),error("counts"));
    if(q%8==5 && sum(z=1,#ans[3],ans[3][z][1]==3 && ans[3][z][2]==4),error("wrong excluded layout"));
    count++;excluded+=ans[1];openm+=#ans[3]));print("directions ",count," excluded ",excluded," unresolved ",openm);
};
checkall();
quit;
