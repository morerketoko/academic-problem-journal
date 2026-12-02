using System;
using System.Collections.Generic;

public static class BoyerSquareLcm {
    struct Pair {
        public int Hyp;
        public long Offset;
        public Pair(int hyp, long offset) { Hyp = hyp; Offset = offset; }
    }
    static int Gcd(int left, int right) {
        while (right != 0) { int rem = left % right; left = right; right = rem; }
        return left;
    }
    static bool[] Residues(int mod) {
        var mask = new bool[mod];
        for (long root = 0; root < mod; ++root) mask[root * root % mod] = true;
        return mask;
    }
    static readonly bool[] mask = Residues(64 * 63 * 65 * 11);
    static bool Square(long value) {
        if (value < 0 || !mask[value % mask.Length]) return false;
        long root = (long)Math.Sqrt(value);
        while (root * root > value) --root;
        while ((root + 1) * (root + 1) <= value) ++root;
        return root * root == value;
    }
    static void Check(long center, long first, long second, long unknownA, long unknownB, SortedSet<string> hits) {
        long major = Math.Max(Math.Abs(first), Math.Abs(second)), minor = Math.Min(Math.Abs(first), Math.Abs(second));
        if (minor == 0 || major == minor || major == 2 * minor) return;
        int count = (Square(center + unknownA) ? 1 : 0) + (Square(center - unknownA) ? 1 : 0);
        if (count < 2 && Square(center + unknownB)) ++count;
        if (count < 2 && Square(center - unknownB)) ++count;
        if (count >= 2) hits.Add(center + "," + major + "," + minor);
    }
    public static string Scan(int bound) {
        if (bound < 1 || bound > 20000000) throw new ArgumentOutOfRangeException();
        var prim = new List<Pair>();
        var supported = new bool[bound + 1]; supported[1] = true;
        for (int outer = 2; outer * outer < bound; ++outer)
            for (int inner = 1 + outer % 2; inner < outer; inner += 2) {
                int hyp = outer * outer + inner * inner;
                if (hyp > bound) break;
                if (Gcd(outer, inner) != 1) continue;
                supported[hyp] = true;
                prim.Add(new Pair(hyp, 4L * outer * inner * (outer * outer - inner * inner)));
            }
        var buckets = new List<Pair>[bound + 1];
        foreach (var entry in prim)
            for (int mult = 1; mult <= bound / entry.Hyp; mult += 4) {
                if (!supported[mult]) continue;
                int index = mult * entry.Hyp;
                if (buckets[index] == null) buckets[index] = new List<Pair>();
                buckets[index].Add(new Pair(entry.Hyp, entry.Offset * mult * mult));
            }
        var hits = new SortedSet<string>(); long pairs = 0;
        for (int index = 5; index <= bound; index += 4) {
            var bucket = buckets[index]; if (bucket == null) continue;
            long center = (long)index * index;
            for (int left = 0; left < bucket.Count; ++left)
                for (int right = 0; right < left; ++right) {
                    var one = bucket[left]; var two = bucket[right];
                    if ((long)(one.Hyp / Gcd(one.Hyp, two.Hyp)) * two.Hyp != index) continue;
                    ++pairs; long aa = one.Offset, bb = two.Offset;
                    Check(center, aa, bb, aa + bb, aa - bb, hits);
                    Check(center, (aa + bb)/2, (aa - bb)/2, (aa + bb)/2, (aa - bb)/2, hits);
                    foreach (int sign in signs) {
                        Check(center, aa, aa + sign * bb, aa + sign * bb, 2 * aa + sign * bb, hits);
                        Check(center, bb, bb + sign * aa, bb + sign * aa, 2 * bb + sign * aa, hits);
                    }
                }
        }
        return "bound=" + bound + " pairs=" + pairs + " hits=" + string.Join(";", hits);
    }
    static readonly int[] signs = { -1, 1 };
}
