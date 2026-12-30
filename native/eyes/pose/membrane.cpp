#include "internal.hpp"

namespace nobody::eyes::pose {

// src/goz/kapak_oynat.ts gerginZar. Minimize ||L X||² for the closed
// eyelid. The stencil includes the fixed boundary, but the conjugate
// gradient updates only move free vertices. All coordinates are in mm.
void gerginZar(std::vector<double>& X, const Topo& T, const std::vector<uint8_t>& ser,
               const std::vector<uint8_t>& satirda, const Obstacle& engel) {
    const size_t n = ser.size();
    // Pack the active rows in mesh order. Offsets index individual xyz
    // components, avoiding a multiply for each neighbour on every iteration.
    std::vector<uint32_t> free3, row3, begin{0}, neighbour;
    for (uint32_t i = 0; i < n; ++i) {
        if (ser[i]) free3.push_back(3*i);
        if (!satirda[i]) continue;
        row3.push_back(3*i);
        for (uint32_t q = T.bas[i]; q < T.bas[i+1]; ++q)
            neighbour.push_back(3*T.kom[q]);
        begin.push_back(static_cast<uint32_t>(neighbour.size()));
    }

    const size_t ns = row3.size(), nf = free3.size();
    std::vector<double> g(neighbour.size()), diagonal(ns), contact(nf), target(3*n);
    // Matrix-free application of LᵀL plus the current contact penalty.
    const auto apply = [&](const std::vector<double>& V, std::vector<double>& Y) {
        std::fill(Y.begin(),Y.end(),0.0);
        for (size_t a = 0; a < ns; ++a) {
            const auto i = row3[a], b0 = begin[a], b1 = begin[a+1];
            const double t = diagonal[a];
            V3 d{};
            for (auto q = b0; q < b1; ++q) {
                const auto j = neighbour[q];
                for (int c = 0; c < 3; ++c) d[c] += g[q]*V[j+c];
            }
            for (int c = 0; c < 3; ++c) {
                d[c] = V[i+c]*t - d[c];
                Y[i+c] += d[c]*t;
            }
            for (auto q = b0; q < b1; ++q) {
                const auto j = neighbour[q];
                for (int c = 0; c < 3; ++c) Y[j+c] -= g[q]*d[c];
            }
        }
        for (size_t a = 0; a < nf; ++a) {
            const auto v = free3[a];
            for (int c = 0; c < 3; ++c) Y[v+c] += contact[a]*V[v+c];
        }
    };

    std::vector<double> r(3*n), p(3*n), Ap(3*n);
    for (int pass = 0; pass < 5; ++pass) {
        // The first pass is unconstrained. Retain contact for another
        // 0.02 mm beyond the obstacle to avoid switching at the boundary.
        if (pass) {
            for (size_t a = 0; a < nf; ++a) {
                const auto v = free3[a];
                const double radius = boy({X[v],X[v+1],X[v+2]});
                const double limit = engel(X[v],X[v+1],X[v+2],v/3);
                if (radius < limit || contact[a] != 0) {
                    contact[a] = radius < limit+0.02 ? 0.25 : 0;
                    const double scale = limit/radius;
                    for (int c = 0; c < 3; ++c) target[v+c] = X[v+c]*scale;
                }
            }
        }
        // Recompute weights after each solve. Short edges contribute more,
        // and the local mean edge length normalizes the curvature.
        for (size_t a = 0; a < ns; ++a) {
            const auto i = row3[a], b0 = begin[a], b1 = begin[a+1];
            double sum = 0;
            for (auto q = b0; q < b1; ++q) {
                const auto j = neighbour[q];
                g[q] = 1/(0.12+boy({X[i]-X[j],X[i+1]-X[j+1],X[i+2]-X[j+2]}));
                sum += g[q];
            }
            const double scale = 1/(sum*std::max(0.15,(b1-b0)/sum));
            double t = 0;
            for (auto q = b0; q < b1; ++q) {
                g[q] *= scale;
                t += g[q];
            }
            diagonal[a] = t;
        }

        apply(X,Ap);
        double rr = 0;
        std::fill(p.begin(),p.end(),0.0);
        for (size_t a = 0; a < nf; ++a) {
            for (int c = 0; c < 3; ++c) {
                const auto v = free3[a]+c;
                p[v] = r[v] = contact[a]*target[v] - Ap[v];
                rr += r[v]*r[v];
            }
        }
        const double threshold = 1e-9*double(nf);
        for (int k = 0; k < 400 && rr > threshold; ++k) {
            apply(p,Ap);
            double t = 0;
            for (auto v : free3) {
                for (int c = 0; c < 3; ++c) t += p[v+c]*Ap[v+c];
            }
            const double alpha = rr/t;
            double next = 0;
            for (auto v : free3) {
                for (int c = 0; c < 3; ++c) {
                    X[v+c] += alpha*p[v+c];
                    r[v+c] -= alpha*Ap[v+c];
                    next += r[v+c]*r[v+c];
                }
            }
            const double beta = next/rr;
            rr = next;
            for (auto v : free3) {
                for (int c = 0; c < 3; ++c) p[v+c] = r[v+c] + beta*p[v+c];
            }
        }
    }
}
} // namespace nobody::eyes::pose
