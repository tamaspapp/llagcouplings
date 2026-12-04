#pragma once
#include <vector>
#include <cstdint>

typedef unsigned int node_id_type;
#include "full_bipartitegraph.h"    // unmodified copy, kept alongside so relative #includes agree
#include "network_simplex_simple.h" // patched vs. the vendored original -- see that file's header for the fix

// Digraph + solver pair reused across many ot_solve() calls
struct ResizableDigraph : public lemon::FullBipartiteDigraph {
    ResizableDigraph(int n1, int n2) : lemon::FullBipartiteDigraph(n1, n2) {}
    void resize(int n1, int n2) { construct(n1, n2); }
};

struct PersistentOtSolver {
    using NS = lemon::NetworkSimplexSimple<ResizableDigraph, double, double, node_id_type>;
    ResizableDigraph di;
    NS net;
    std::vector<uint64_t> indI, indJ;
    std::vector<double> w1, w2;

    PersistentOtSolver() : di(1, 1), net(di, true, 2, 1, /*maxIter=*/0) {}

    bool solve(int n1, int n2, const double* a, const double* b, const double* cost, double* G) {
        indI.clear(); indJ.clear(); w1.clear(); w2.clear();
        for (int i = 0; i < n1; ++i) if (a[i] > 0) { w1.push_back( a[i]); indI.push_back(i); }
        for (int j = 0; j < n2; ++j) if (b[j] > 0) { w2.push_back(-b[j]); indJ.push_back(j); }

        uint64_t n = indI.size(), m = indJ.size();
        if (n == 0 || m == 0) return false;

        di.resize((int)n, (int)m);
        net._init_nb_nodes = (int)(n + m);
        net._init_nb_arcs = (int64_t)(n * m);
        net.reset();

        net.supplyMap(w1.data(), (int)n, w2.data(), (int)m);

        int64_t idarc = 0;
        for (uint64_t i = 0; i < n; ++i)
            for (uint64_t j = 0; j < m; ++j)
                net.setCost(di.arcFromId(idarc++), cost[indI[i] * n2 + indJ[j]]);

        int ret = net.run();
        if (ret == (int)NS::OPTIMAL || ret == (int)NS::MAX_ITER_REACHED) {
            ResizableDigraph::Arc a_arc; di.first(a_arc); // Arc/Node come from the digraph (solver's Arc typedef is private)
            for (; a_arc != INVALID; di.next(a_arc)) {
                uint64_t i = di.source(a_arc);
                uint64_t j = di.target(a_arc);
                G[indI[i] * n2 + indJ[j - n]] = net.flow(a_arc);
            }
            return true;
        }
        return false;
    }
};
