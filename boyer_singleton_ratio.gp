read("boyer_edge_five.gp");
singleforms(kk,layout)={
  my(frames=[[1,0;0,1],[1,1;1,-1],[1,0;1,1],[1,0;-1,1],[1,1;1,0],[1,1;-1,0]],frame=frames[layout],pair=frame^(-1)*[kk^2*x-1,x-1]~,forms=[x]);foreach([[1,0],[0,1],[1,1],[1,-1]],slot,if(sum(i=1,2,slot==Vec(frame[i,]) || slot==-Vec(frame[i,])),next);my(delta=slot*pair);forms=concat(forms,[1+delta,1-delta]));return([forms,Vec(pair)]);
};
singleback(model,zz)={
  if(sum(idx=1,5,issquare(subst(model[1][idx],x,zz)))!=5,return([]));my(aa=abs(subst(model[2][1],x,zz)),bb=abs(subst(model[2][2],x,zz)),vals=Set(vector(9,idx,1+((idx-1)\3-1)*aa+((idx-1)%3-1)*bb)));if(#vals!=9,return([]));if(sum(idx=1,9,issquare(vals[idx]))<7,error("back substitution"));return([[max(aa,bb),min(aa,bb)]]);
};
singlestatus(kk,layout,{effort=0})={
  if(gcd(6,numerator(kk)*denominator(kk))!=1,return(["local",6]));my(model=singleforms(kk,layout),forms=model[1],weights=apply(ff->polcoef(ff,1),forms));if(vecmin(apply(abs,weights))==0,return(["special"]));my(off=vector(5,idx,polcoef(forms[idx],0)/weights[idx]));
  forprime(pp=3,193,if(sum(idx=1,5,valuation(weights[idx],pp)!=0 || denominator(off[idx])%pp==0),next);my(wm=apply(u->Mod(u,pp),weights),dm=apply(u->Mod(u,pp),off));if(prod(idx=1,5,issquare(wm[idx])),next);if(!sum(zz=0,pp-1,prod(idx=1,5,issquare(wm[idx]*(zz+dm[idx])))),return(["local",pp])));
  my(ids=List());for(idx=1,#off,my(matches=select(j->off[j]==off[idx],Vec(ids)));if(!#matches,listput(ids,idx),if(!issquare(weights[idx]/weights[matches[1]]),return(["finite",[matches[1],idx],singleback(model,-off[idx])]))));ids=Vec(ids);return(fiveoffsetstatus(apply(idx->off[idx],ids),zz->singleback(model,zz),effort,apply(idx->weights[idx],ids)));
};
singleatlas(bound)={
  my(tot=0,closed=0,hits=List(),left=List());for(num=2,bound,for(den=1,num-1,if(gcd(num,den)!=1,next);my(kk=num/den);for(layout=1,6,tot++;my(res=singlestatus(kk,layout));if(res[1]=="open",res=singlestatus(kk,layout,1));if(res[1]=="local" ||res[1]=="finite" ||res[1]=="class",closed++;if(#res>=3 && #res[3],listput(hits,[kk,layout,res[3]])),listput(left,[kk,layout])))));return([tot,closed,Vec(hits),Vec(left)]);
};
