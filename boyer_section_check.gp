default(parisize,268435456);
read("boyer_section_sevenths.gp");
if(grid(-1/13,36/77,[1,4],1)!=[180625,138600,41496],error("grid control"));
forstep(h=-1,1,2,forstep(k=-1,1,2,sections(h,k,1,1,1)));
if(#run(8) || #run(3,2) || #single(100000),error("inspect new hits"));
quit;
