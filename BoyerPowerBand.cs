using System;
using System.Collections.Generic;

public static class BoyerPowerBand {
    sealed class Local {
        public int[] Values;
        int[] rightValues;
        public int[][] Table;
        public int Prime;
        bool[] square;
        int Mod(int value) { value %= Prime; return value < 0 ? value + Prime : value; }
        static bool IsSquareInt(int value) { int root = (int)Math.Sqrt(value); return root*root == value; }
        (int,int) Step(int centerPrime) {
            int prime=Prime;
            int leg=1; while(!IsSquareInt(centerPrime-leg*leg)) ++leg;
            int other=(int)Math.Sqrt(centerPrime-leg*leg), inv=1;
            while(centerPrime*inv%prime!=1) ++inv;
            int real=Mod((leg*leg-other*other)*inv), imag=Mod(2*leg*other*inv);
            return (Mod(real*real-imag*imag),Mod(2*real*imag));
        }
        (int,int) Twist(int fixedPrime,int power) {
            if(power==0) return (1,0);
            var (sr,si)=Step(fixedPrime); if(power<0) si=-si;
            int real=1,imag=0;
            for(int count=0;count<Math.Abs(power);++count) (real,imag)=(Mod(real*sr-imag*si),Mod(real*si+imag*sr));
            return (real,imag);
        }
        public Local(int prime, int centerPrime,int fixedPrime=0,int upper=0,int lower=0) {
            Prime=prime; square=new bool[prime];
            for(int root=0; root<prime; ++root) square[root*root%prime]=true;
            var (stepReal,stepImag)=Step(centerPrime); var (ur,ui)=Twist(fixedPrime,upper); var (lr,li)=Twist(fixedPrime,lower);
            var values=new List<int>(); var rights=new List<int>(); int real=1,imag=0;
            do { values.Add(Mod(ur*imag+ui*real));rights.Add(Mod(lr*imag+li*real));int next=Mod(real*stepReal-imag*stepImag);
                 imag=Mod(real*stepImag+imag*stepReal); real=next;
                 if(values.Count>prime+1) throw new InvalidOperationException();
            } while(real!=1 || imag!=0);
            Values=values.ToArray(); rightValues=rights.ToArray();
            if(Values.Length<=360) {
                Table=new int[Values.Length][];
                for(int left=0;left<Values.Length;++left) {
                    Table[left]=new int[Values.Length];
                    for(int right=0;right<Values.Length;++right) Table[left][right]=Mask(Values[left],rightValues[right]);
                }
            }
        }
        int Group(int left,int right) {
            int bits=0; bool lp=square[Mod(1+left)],lm=square[Mod(1-left)];
            if(square[Mod(1+right)]) bits|=(lp?1:0)|(lm?2:0);
            if(square[Mod(1-right)]) bits|=(lp?4:0)|(lm?8:0);
            return bits;
        }
        int Half(int value) { value=Mod(value); return (value+(value%2)*Prime)/2; }
        public int Mask(int left,int right) {
            int plus=left+right,minus=left-right;
            return Group(plus,minus) | Group(Half(plus),Half(minus))<<4 |
                Group(plus,left+plus)<<8 | Group(minus,left+minus)<<12 |
                Group(plus,right+plus)<<16 | Group(-minus,right-minus)<<20;
        }
        public int Get(int left,int right) {
            left%=Values.Length; right%=Values.Length;
            return Table==null ? Mask(Values[left],rightValues[right]) : Table[left][right];
        }
    }
    static bool Prime(int value) {
        if(value<2) return false;
        for(int div=2;div<=value/div;++div) if(value%div==0) return false;
        return true;
    }
    public static int BremnerMask() {
        int result=0xffffff;
        for(int aux=3;aux<1200;aux+=2) if(Prime(aux) && 180625%aux!=0) {
            var row=new Local(aux,5);
            int inv=1;while((180625%aux)*inv%aux!=1) ++inv;
            result &= row.Mask((138600%aux)*inv%aux,(97104%aux)*inv%aux);
        }
        return result;
    }
    public static string Scan(int centerPrime,int limit,int period=1260,int fixedPrime=0,int upper=0,int lower=0,bool reportBase=false) {
        if(centerPrime>10000 || !Prime(centerPrime) || centerPrime%4!=1 || limit<1 || limit>10000000 || period<1 || period>2520) throw new ArgumentOutOfRangeException();
        int cofactor=1;
        if(fixedPrime!=0) {
            if(fixedPrime==centerPrime || !Prime(fixedPrime) || fixedPrime%4!=1 || fixedPrime>10000 || Math.Max(Math.Abs(upper),Math.Abs(lower))==0) throw new ArgumentOutOfRangeException();
            for(int count=0;count<Math.Max(Math.Abs(upper),Math.Abs(lower));++count) {cofactor=checked(cofactor*fixedPrime);if(cofactor>32768)throw new ArgumentOutOfRangeException();}
        } else if(upper!=0 || lower!=0) throw new ArgumentOutOfRangeException();
        int height=0;while((1<<height)<cofactor)++height;
        int intercept=192+64*height,slope=32+128*height;
        var basis=new List<Local>(); var rest=new List<Local>();
        for(int aux=3;aux<1200;aux+=2) if(Prime(aux) && aux!=centerPrime && aux!=fixedPrime) {
            var row=new Local(aux,centerPrime,fixedPrime,upper,lower);
            if(period%row.Values.Length==0) basis.Add(row); else rest.Add(row);
        }
        var residues=new int[period][]; var masks=new int[period][];
        for(int left=0;left<period;++left) {
            var rr=new List<int>(); var mm=new List<int>();
            for(int right=0;right<period;++right) {
                int mask=0xffffff;
                foreach(var row in basis) {mask &=row.Get(left,right); if(mask==0) break;}
                if(mask!=0) {rr.Add(right);mm.Add(mask);}
            }
            residues[left]=rr.ToArray(); masks[left]=mm.ToArray();
        }
        if(reportBase) {
            var samples=new List<string>(); int size=0;
            for(int left=0;left<period;++left) for(int idx=0;idx<residues[left].Length;++idx) {
                ++size;if(samples.Count<25)samples.Add(left+":"+residues[left][idx]+":"+masks[left][idx]);
            }
            return "basis="+basis.Count+" size="+size+" "+string.Join(",",samples);
        }
        long pairs=0,passed=0,remaining=0; int cap=intercept;var examples=new List<string>();
        for(int high=(fixedPrime==0?2:1);high<=limit;++high) {
            while((long)(cap+1)*(cap+1-intercept)<=(long)slope*high) ++cap;
            int low=Math.Max(lower==0?1:0,high-cap), cls=high%period, rem=low%period;
            int stop=high+(upper<lower?1:0);
            pairs+=stop-low;
            for(int idx=0;idx<residues[cls].Length;++idx) {
                int shift=residues[cls][idx]-rem;if(shift<0)shift+=period;
                for(int minor=low+shift;minor<stop;minor+=period) {
                    ++passed; int mask=masks[cls][idx];
                    foreach(var row in rest) {mask &=row.Get(high,minor);if(mask==0)break;}
                    if(mask!=0) {++remaining;if(examples.Count<20)examples.Add(high+":"+minor+":"+mask);}
                }
            }
        }
        return "p="+centerPrime+" k<="+limit+" band="+pairs+" basis="+basis.Count+" passed="+passed+" remaining="+remaining+" "+string.Join(",",examples);
    }
}
