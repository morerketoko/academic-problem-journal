default(parisize,134217728);
read("boyer_direction_lifts.gp");
run()={my(hits=Set([]),count=0);for(a=2,9,for(b=1,a-1,if(gcd(a,b)==1 && (a+b)%2 && a*a+b*b<=85,count++;hits=setunion(hits,scan(a*a-b*b,2*a*b,a*a+b*b,3)))));if(count!=14 || hits!=[[180625,138600,41496]],error("sweep"));scan(84,-13,85,2);print("verified directions ",count," normalized seven-square shapes ",hits)};
run();
quit;
