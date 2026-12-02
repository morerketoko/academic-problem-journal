read("boyer_half_six.gp");
certifyhalf(a,b,c,expected)={my(es=[a^2,b^2,c^2],rs=[-a*b-a*c-b*c,-a*b+a*c+b*c,a*b-a*c+b*c,a*b+a*c-b*c],ec=halfcurve(es,1),tor=elltors(ec),out=halfaudit(a,b,c));if(#Set(concat(es,rs))!=7||tor[1]!=4||prod(j=1,4,x-rs[j])!=x^4-2*ec.a4*x^2-8*ec.a6*x+ec.a4^2-4*ec.a2*ec.a6,error("halving hypotheses"));if(out[2]!=[]||out[3..5]!=[128-expected,8,16]||#out[1]!=expected||expected>=4,error("orbit not excluded"));print("certified: ",[a,b,c])};
certifyhalf(5,12,29,2);
certifyhalf(578,825,1072,0);
