squareband(low,high)={
  my(buckets=vector(high-low+1,idx,List()),hits=Set([]),hyp,offset,center,full,first,second,layouts,cells,paircount=0,accepted=0);
  if(low<=0 || high<low,error("invalid band"));
  for(major=2,sqrtint(high),for(minor=1,min(major-1,sqrtint(high-major^2)),if((major-minor)%2==0 || gcd(major,minor)!=1,next);
    hyp=major^2+minor^2;offset=4*major*minor*(major^2-minor^2);
    for(mult=(low+hyp-1)\hyp,high\hyp,if(gcd(mult,6)==1,listput(buckets[hyp*mult-low+1],offset*mult^2)))));
  for(idx=1,#buckets,center=(idx+low-1)^2;full=Set(Vec(buckets[idx]));for(left=1,#full-1,for(right=left+1,#full,paircount++;first=full[left];second=full[right];layouts=[[first,second],[(first+second)/2,(first-second)/2],[first,first-second],[first,first+second],[second,second-first],[second,second+first]];
    for(pos=1,6,my(aa=layouts[pos][1],bb=layouts[pos][2]);if(gcd([center,aa,bb])!=1,next);cells=Set(vector(9,ix,center+((ix-1)\3-1)*aa+((ix-1)%3-1)*bb));if(#cells==9 && sum(ix=1,9,issquare(cells[ix]))>=7,accepted++;hits=setunion(hits,[cells])))
  )));print([low,high,paircount,accepted,hits]);
};
