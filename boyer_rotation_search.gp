rotatecheck(q,r,s,height)={
  my(cen=(1+x^2)/2,first=(1-x^2)/2,second=(q^2-r^2)*first/s^2-2*q*r*x/s^2,slots=[[1,0],[0,1],[1,1],[1,-1]],det,hor,ver,remaining,forms,rad,scale,pts,ratios,cells,values,common,hits=Set([]),models=0);
  if(q^2+r^2!=s^2,error("rotation"));
  for(left=1,3,for(right=left+1,4,
    det=slots[left][1]*slots[right][2]-slots[right][1]*slots[left][2];
    hor=(slots[right][2]*first-slots[left][2]*second)/det;ver=(slots[left][1]*second-slots[right][1]*first)/det;
    cells=[cen,cen+hor,cen-hor,cen+ver,cen-ver,cen+hor+ver,cen-hor-ver,cen+hor-ver,cen-hor+ver];
    remaining=List([cen]);for(idx=1,4,if(idx!=left && idx!=right,listput(remaining,cells[2*idx]);listput(remaining,cells[2*idx+1])));
    for(one=1,3,for(two=one+1,4,for(three=two+1,5,
      forms=[remaining[one],remaining[two],remaining[three]];rad=prod(idx=1,3,forms[idx]);scale=denominator(content(rad));rad=scale^2*rad;
      if(poldegree(rad)<5 || poldegree(gcd(rad,deriv(rad)))!=0,error("singular"));models++;
      pts=hyperellratpoints(rad,height);ratios=Set(vector(#pts,idx,pts[idx][1]));
      for(idx=1,#ratios,values=vector(9,pos,subst(cells[pos],x,ratios[idx]));if(#Set(values)!=9 || sum(pos=1,9,issquare(values[pos]))<7,next);
        common=content(values);hits=setunion(hits,[Set(values/common)]))
    )))
  ));print([models,hits]);
};
