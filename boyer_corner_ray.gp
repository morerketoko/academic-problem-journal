read("boyer_edge_five.gp");
cornerrayback(kk,xx)={
  my(plus,minus,hits=[]);if(!issquare((xx+1+kk^2+4*kk)/2,&plus)||!issquare((xx+1+kk^2-4*kk)/2,&minus),return([]));foreach([-1,1],sg,my(ww=abs((plus+sg*minus)/(2*kk)),mid=2*kk^2*ww^4-(1+kk^2)*ww^2+2);if(ww && sum(idx=-1,1,issquare(mid+2*idx*kk*ww^2))==3,hits=setunion(hits,[ww])));return(hits);
};
cornerrayatlas(bound)={
  my(total=0,sections=0,locals=0,descent=0,left=List());for(num=1,bound,for(den=1,num,if(gcd(num,den)!=1,next);my(kk=num/den);total++;if(issquare(1+kk^2),sections++;next);my(bad=0);forprime(pp=3,193,if(valuation(kk,pp)||issquare(Mod(2,pp)),next);my(km=Mod(kk,pp));if(!sum(ww=0,pp-1,prod(pos=-1,1,issquare(2*km^2*ww^4+(-1-km^2+2*pos*km)*ww^2+2))),bad=1;break));if(bad,locals++;next);my(off=[0,2*kk,-2*kk,1+kk^2+4*kk,1+kk^2-4*kk],res=fiveoffsetstatus(off,xx->cornerrayback(kk,xx),0));if(res[1]=="open",res=fiveoffsetstatus(off,xx->cornerrayback(kk,xx),2));if((res[1]=="finite" || res[1]=="class") && !#res[3],descent++,listput(left,[kk,res]))));return([total,sections,locals,descent,Vec(left)]);
};
