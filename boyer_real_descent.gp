field=bnfinit(y^2-11,1);rad11=Mod(y,y^2-11);
primegen(pr)=nfbasistoalg(field,bnfisprincipal(field,pr)[2]);
rootsfor(s,e)={my(beta=if(s<0,1,if(s==0,5,-1)),ll=if(s<0,13,if(s==0,1,3)),cc=if(s<0,198,if(s==0,66,-22)),off=if(s<0,26,if(s==0,6,-54)),k=beta*ll);[-12*rad11*k,-47*e*k,-e*beta*(ll*off+cc)]};
if(!bnfcertify(field)||field.no!=1,error("class number"));
