read("boyer_edge_five.gp");
raymwsieve(kk,inds,{modulus=20160},{bound=997})={
  if(modulus<2 || modulus%2 || gcd(modulus,210^logint(modulus,2))!=modulus,error("unsupported modulus"));
  my(model=fivequot(kk,inds),curve=model[1],rr=ellrank(curve,2),off=[0,4*kk,-4*kk,(kk-1)^2+8*kk,(kk-1)^2-8*kk],weights=[1,1,1,2,2]);if(rr[2]!=1 || #rr[4]!=1,error("need rank-one witness"));
  my(gen=ellsaturation(curve,rr[4],8)[1],basis=elltors(curve)[3],tors=[[0]],rows=List(),history=List());foreach(basis,pt,tors=concat(tors,apply(prev->elladd(curve,prev,pt),tors)));if(#tors!=elltors(curve)[1],error("unsupported torsion"));
  for(idx=1,#tors,for(par=0,1,if(fivekummer(model[2],elladd(curve,tors[idx],ellmul(curve,gen,par)))!=model[3],next);forstep(coeff=par,modulus-1,2,listput(rows,[idx,coeff]))));rows=Vec(rows);
  forprime(pp=3,bound,if(!#rows,break);if(valuation(kk,pp)||valuation(curve.disc,pp)||#Set(apply(dd->Mod(dd,pp),off))!=5,next);
    my(ec=ellinit(curve,pp),exponent=ellgroup(ec)[1],mult=exponent/gcd(exponent,modulus),base=ellmul(ec,gen,mult),period=ellorder(ec,base),shifts=apply(pt->ellmul(ec,pt,mult),tors),allowed=List());if(period==1 && #Set(shifts)==1,next);
    for(raw=0,pp,my(xx);if(raw==pp,if(!issquare(Mod(2,pp)),next);xx=if(#inds==3,pp,0),if(!prod(idx=1,5,issquare(Mod(weights[idx]*(raw+off[idx]),pp))),next);xx=if(#inds==3,lift(Mod(model[4]*raw,pp)),if(Mod(raw+model[5],pp)==0,pp,lift(Mod(model[4],pp)/Mod(raw+model[5],pp)))));
      if(xx==pp,listput(allowed,[0]),foreach(ellordinate(ec,xx),yy,listput(allowed,lift(ellmul(ec,[xx,yy],mult))))));allowed=Set(allowed);
    my(pattern=vector(#tors,idx,vector(period,pos,!!setsearch(allowed,lift(elladd(ec,shifts[idx],ellmul(ec,base,pos-1)))))),old=#rows);rows=select(row->pattern[row[1]][1+row[2]%period],rows);if(#rows<old,listput(history,[pp,#rows])));return([#rows,Vec(history)]);
};
ray231cert()={
  my(kk=-231/94,model=fivequot(kk,[1,2,5]),curve=model[1],pt=[-11767/188,21525/376],tags=[[1,1,1]],off=[0,4*kk,-4*kk,(kk-1)^2+8*kk,(kk-1)^2-8*kk]);
  if(!ellisoncurve(curve,pt),error("point not on curve"));foreach(concat(elltors(curve)[3],[pt]),point,my(cc=fivekummer(model[2],point));tags=setunion(tags,Set(apply(prev->vector(3,idx,sqclass(prev[idx]*cc[idx])),tags))));
  return([ellrank(curve,0,[pt])[1..2],#tags,model[3],!!setsearch(tags,model[3]),apply(dd->fiveback(kk,-dd),off)]);
};
