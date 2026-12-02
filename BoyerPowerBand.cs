using System;
using System.Collections.Generic;

public static class BoyerPowerBand {
    sealed class Local {
        public int[] Values;
        public int[][] Table;
        public int Prime;
        bool[] square;
        int Mod(int value) { value %= Prime; return value < 0 ? value + Prime : value; }
        static bool IsSquareInt(int value) { int root = (int)Math.Sqrt(value); return root*root == value; }
        public Local(int prime, int centerPrime) {
            Prime=prime; square=new bool[prime];
            for(int root=0; root<prime; ++root) square[root*root%prime]=true;
            int leg=1; while(!IsSquareInt(centerPrime-leg*leg)) ++leg;
            int other=(int)Math.Sqrt(centerPrime-leg*leg), inv=1;
            while(centerPrime*inv%prime!=1) ++inv;
            int real=Mod((leg*leg-other*other)*inv), imag=Mod(2*leg*other*inv);
            int stepReal=Mod(real*real-imag*imag),stepImag=Mod(2*real*imag);
            var values=new List<int>(); real=1; imag=0;
            do { values.Add(imag); int next=Mod(real*stepReal-imag*stepImag);
                 imag=Mod(real*stepImag+imag*stepReal); real=next;
                 if(values.Count>prime+1) throw new InvalidOperationException();
            } while(real!=1 || imag!=0);
            Values=values.ToArray();
            if(Values.Length<=360) {
                Table=new int[Values.Length][];
                for(int left=0;left<Values.Length;++left) {
                    Table[left]=new int[Values.Length];
                    for(int right=0;right<Values.Length;++right) Table[left][right]=Mask(Values[left],Values[right]);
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
            return Table==null ? Mask(Values[left],Values[right]) : Table[left][right];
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
    public static string Scan(int centerPrime,int limit,int period=1260) {
        if(centerPrime>10000 || !Prime(centerPrime) || centerPrime%4!=1 || limit<1 || limit>10000000 || period<1 || period>2520) throw new ArgumentOutOfRangeException();
        var basis=new List<Local>(); var rest=new List<Local>();
        for(int aux=3;aux<1200;aux+=2) if(Prime(aux) && aux!=centerPrime) {
            var row=new Local(aux,centerPrime);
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
        long pairs=0,passed=0,remaining=0; int cap=192;var examples=new List<string>();
        for(int high=2;high<=limit;++high) {
            while((long)(cap+1)*(cap+1-192)<=32L*high) ++cap;
            int low=Math.Max(1,high-cap), cls=high%period, rem=low%period;
            pairs+=high-low;
            for(int idx=0;idx<residues[cls].Length;++idx) {
                int shift=residues[cls][idx]-rem;if(shift<0)shift+=period;
                for(int minor=low+shift;minor<high;minor+=period) {
                    ++passed; int mask=masks[cls][idx];
                    foreach(var row in rest) {mask &=row.Get(high,minor);if(mask==0)break;}
                    if(mask!=0) {++remaining;if(examples.Count<20)examples.Add(high+":"+minor+":"+mask);}
                }
            }
        }
        return "p="+centerPrime+" k<="+limit+" band="+pairs+" basis="+basis.Count+" passed="+passed+" remaining="+remaining+" "+string.Join(",",examples);
    }
}
