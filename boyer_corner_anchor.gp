anchored(limit,{required=1},{fullgrid=0},{heightfilter=0})={
  my(triples=0,scales=0,pivots=0,hits=Set([]),six=0,leg1,leg2,hyp,area,divs,sums,center,other,absdiff,off,cells,step);
  if(required<=0 || gcd(required,6)!=1,error("invalid root divisor"));
  for(major=2,sqrtint(limit),for(minor=1,min(major-1,sqrtint(limit-major^2)),if((major-minor)%2==0 || gcd(major,minor)!=1,next);
    hyp=major^2+minor^2;leg1=major^2-minor^2;leg2=2*major*minor;triples++;
    step=required/gcd(required,hyp);forstep(mult=step,limit\hyp,2*step,if(mult%3==0,next);scales++;area=leg1*leg2*mult^2;absdiff=2*area;
      divs=divisors(area);sums=Set(vector((#divs+1)\2,idx,divs[idx]^2+(area/divs[idx])^2));
      for(idx=1,#sums,center=sums[idx];if(heightfilter && center>=2*(hyp*mult)^2 && center^2>8*area^2*(hyp*mult)^2,next);off=(hyp*mult)^2-center;if(!off || gcd([center,off,absdiff])!=1,next);pivots++;other=center-off;
        if(fullgrid,if(center%24!=1 || issquare(center)+issquare(other)+issquare(other-absdiff)+issquare(other+absdiff)<2,next),if(!setsearch(sums,other),next));six++;
        cells=Set(vector(9,pos,center+((pos-1)\3-1)*off+((pos-1)%3-1)*absdiff));if(#cells!=9,next);if(sum(pos=1,9,issquare(cells[pos]))<7,error("anchor count"));hits=setunion(hits,[cells])
      )
    )
  ));print([limit,required,triples,scales,pivots,six,hits]);
};
