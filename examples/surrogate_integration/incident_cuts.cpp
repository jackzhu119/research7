// Exact balanced cut totals for a symmetric nonnegative integer matrix.
// One matrix per case, prefixed by its even dimension. No partition is output.
// Compile with a C++17 compiler and run with --test for the small examples.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using Count = std::int64_t;
using Matrix = std::array<std::array<int,30>,30>;

struct Totals {
    int least = std::numeric_limits<int>::max(), most = 0;
    Count number = 0, sum = 0;
    void add(int x) {
        least = std::min(least, x);
        most = std::max(most, x);
        ++number;
        sum += x;
    }
};

Count choose(int n, int m) {
    Count a = 1;
    for (int i=1; i<=m; ++i) a = a*(n-i+1)/i;
    return a;
}

class Search {
    // Ten-bit lookups contain partial incident sums, never candidate cuts.
    int partial[30][3][1024]{};
    int degree[30]{};
    Totals out;

    int insert(int v, unsigned mask, int cost) const {
        // Adding v creates its edges to outside and removes its edges to
        // inside. Each incident edge to the old set is subtracted twice
        // from the full degree. The selected vertices need no rescanning.
        const auto& row = partial[v];
        int inside = row[0][mask & 1023u] + row[1][(mask >> 10) & 1023u]
                   + row[2][mask >> 20];
        return cost + degree[v] - 2*inside;
    }

    void descend(int end, int need, unsigned mask, int cost) {
        // The next chosen index is the greatest of the remaining indices.
        // Every subset of size need appears in one branch, exactly once.
        if (need==1) {
            for (int v=0; v<end; ++v) out.add(insert(v,mask,cost));
            return;
        }
        for (int v=need-1; v<end; ++v) {
            descend(v,need-1,mask | (1u << v),insert(v,mask,cost));
        }
    }

public:
    Totals solve(const Matrix& w, int n) {
        if (n<2 || n>30 || n%2) throw std::invalid_argument("even dimension");
        out = Totals{};
        Count edge_sum = 0;
        for (int v=0; v<n; ++v) {
            degree[v] = 0;
            for (int j=0; j<n; ++j) {
                if (w[v][j]<0 || w[v][j]>2000 || w[v][j]!=w[j][v] ||
                    (v==j && w[v][j])) throw std::invalid_argument("weights");
                degree[v] += w[v][j];
                if (j<v) edge_sum += w[v][j];
            }
            for (int b=0; b<3; ++b) {
                auto& a = partial[v][b];
                for (int j=0; j<10; ++j) {
                    const int k=10*b+j;
                    for (int m=0; m<(1<<j); ++m)
                        a[(1<<j)+m] = a[m] + (k<n ? w[v][k] : 0);
                }
            }
        }
        // Fix the last vertex to remove complement symmetry.
        const int half = n/2;
        if (half==1) out.add(degree[1]);
        else descend(n-1,half-1,1u<<(n-1),degree[n-1]);

        // Each edge crosses exactly C(n-2,half-1) unoriented cuts.
        // Cost <= 225*2000, count <= C(29,14). Totals fit in int64.
        if (out.number!=choose(n-1,half-1) ||
            out.sum!=edge_sum*choose(n-2,half-1) ||
            out.least<0 || out.least>out.most || out.most>half*half*2000)
            throw std::logic_error("cut invariant");
        return out;
    }
};

int main(int argc, char** argv) {
    Search search;
    Matrix w{};
    if (argc==2 && std::string(argv[1])=="--test") {
        for (int j=0; j<4; ++j) w[j][(j+1)%4]=w[(j+1)%4][j]=1;
        Totals a=search.solve(w,4);
        assert(a.least==2 && a.most==4 && a.number==3 && a.sum==8);
        for (int i=0; i<6; ++i)
            for (int j=0; j<6; ++j) w[i][j]=int(i!=j)*3;
        Totals b=search.solve(w,6);
        assert(b.least==27 && b.most==27 && b.number==10 && b.sum==270);
        return 0;
    }
    int n;
    while (std::cin>>n) {
        if (n<2 || n>30 || n%2) return 2;
        for (int i=0; i<n; ++i)
            for (int j=0; j<n; ++j) if (!(std::cin>>w[i][j])) return 3;
        Totals a=search.solve(w,n);
        std::cout<<a.least<<' '<<a.most<<' '<<a.number<<' '<<a.sum<<'\n';
    }
    return std::cin.eof() ? 0 : 4;
}
