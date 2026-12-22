// Exhaustive search for the multisets of Lemma "cover": elements g_1,...,g_d of (Z/p)/+-1 such that the
// 2d(d-1) residues +-g_k+-g_l (k<l) cover 0 exactly u-1 times and every nonzero residue exactly u times,
// where p u = 2d^2-2d+1.
//
// Method: choose the multiplicity n_r of each class r = 0,1,...,(p-1)/2 in turn, keep the number of times
// each class of residues is covered so far, and backtrack as soon as a class is covered too often.
// Residues +-v are counted together (class v != 0 may be covered 2u times, class 0 u-1 times).
// Not all g_k are 0, and multiplication by a unit of Z/p preserves the condition; so every solution can be
// normalised such that class 1 has the largest multiplicity among the classes r != 0. Class 1 is decided first and
// the others are bounded by it. With the option -a this normalisation is not used and all multisets are counted.
//
// Build: g++ -O2 -o search-covers search-covers.cpp       Run: ./search-covers [-a] d,p [d,p ...]
#include <cstdio>
#include <cstring>
#include <vector>
static int d, p, u, h, top;               // top: multiplicity of class 1 (normalised search), or 0
static bool all;
static long long nodes, sols;
static int cov[512], cap[512];
static std::vector<int> g;

static int cls(int x) { x %= p; if (x < 0) x += p; return x > h ? p - x : x; }

// add the pairs of x with all current elements; false if some class is covered too often
static bool add(int x, int sign) {
    bool ok = true;
    for (int y : g)
        for (int v : {cls(x + y), cls(x - y)}) { cov[v] += 2 * sign; if (cov[v] > cap[v]) ok = false; }
    return ok;
}

static void rec(int r) {                 // classes < r are decided
    nodes++;
    if ((int)g.size() == d) {
        for (int v = 0; v <= h; v++) if (cov[v] != cap[v]) return;
        if (++sols <= 4) { printf("   ("); for (int x : g) printf(" %d", x); printf(" )\n"); }
        return;
    }
    if (r > h) return;
    if (r == 1 && !all) { rec(2); return; }   // class 1 was decided first
    rec(r + 1);                          // multiplicity 0
    int added = 0;
    while ((int)g.size() < d && (all || r == 0 || added < top)) {   // multiplicity 1, 2, ...
        bool ok = add(r, 1);
        if (!ok) { add(r, -1); break; }
        g.push_back(r); added++;
        rec(r + 1);
    }
    while (added--) { g.pop_back(); add(r, -1); }
}

int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-a")) { all = true; continue; }
        if (sscanf(argv[i], "%d,%d", &d, &p) != 2) return 1;
        int N = 2 * d * d - 2 * d + 1;
        if (N % p) { printf("%d does not divide %d\n", p, N); return 1; }
        u = N / p; h = (p - 1) / 2; nodes = sols = 0; g.clear();
        for (int v = 0; v <= h; v++) { cov[v] = 0; cap[v] = v ? 2 * u : u - 1; }
        if (all) rec(0);
        else for (top = 1; top <= d; top++) {
            bool ok = add(1, 1); g.push_back(1);
            if (!ok) break;
            rec(0);
        }
        printf("d=%d N=%d p=%d u=%d: %lld %s multisets (%lld nodes)\n", d, N, p, u, sols, all ? "" : "normalised", nodes);
        fflush(stdout);
    }
}
