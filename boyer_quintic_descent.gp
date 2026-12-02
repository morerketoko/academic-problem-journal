fieldpol=x^5-3*x^4-6*x^3+26*x^2-22*x+6;
field=bnfinit(fieldpol,1);root5=Mod(x^4/4-3*x^2/2+x-3/2,fieldpol);
places=idealprimedec(field,2);units=concat(concat([-1],field.fu),apply(pr->nfbasistoalg(field,bnfisprincipal(field,pr)[2]),places));
constraint(sample,pr)=vector(#units,i,Mod(nfhilbert(field,units[i],sample,pr)<0,2));
localrows(aa,bb,pr,pi)={my(rows=matrix(0,#units),newrows,value,rhs,unit);for(idx=0,8191,my(expn=(idx%16)-6,mask=idx\16);unit=1+sum(j=1,9,bittest(mask,j-1)*pi^j);value=pi^expn*unit;rhs=value*(value^2+aa*value+bb);if(rhs!=0 && nfislocalpower(field,pr,rhs,2),newrows=matconcat([rows;Mat(constraint(value,pr))]);if(matrank(newrows)>matsize(rows)[1],rows=newrows)));matconcat([rows;Mat(constraint(bb,pr))])};
bound(aa,bb)={my(rows=matrix(0,#units));for(j=1,#places,rows=matconcat([rows;localrows(aa,bb,places[j],units[#units-2+j])]));#units-matrank(rows)};
if(!bnfcertify(field)||field.no!=1,error("class group"));
forstep(e=-1,1,2,my(c=root5-e,aa=2*c*root5,bb=c^2*(root5^2-2),dd=aa^2-4*bb,dim1=bound(-2*aa,dd),dim2=bound(aa,bb));print([e,dim1,dim2,dim1+dim2-2]));
