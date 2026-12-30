#include "common.hpp"
#include <cmath>
#include <stdexcept>

namespace nobody {
std::vector<uint8_t> decode(std::string_view base64) {
    static constexpr auto inverse = [] {
        constexpr std::string_view chars = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
        std::array<int,256> lookup{};
        lookup.fill(-1);
        for (int i=0; i<64; ++i) lookup[chars[i]]=i;
        return lookup;
    }();
    std::vector<uint8_t> out;
    out.reserve(base64.size()*3/4);
    uint32_t buffer=0;
    int bits=0, pad=0;
    for (unsigned char ch : base64) {
        if (ch=='=' ) { ++pad; continue; }
        if (ch==' ' || ch=='\n' || ch=='\r' || ch=='\t') continue;
        const int n=inverse[ch];
        if (n<0 || pad) throw std::invalid_argument("Bad base64 data in measurement table");
        buffer=(buffer<<6) | uint32_t(n);
        bits+=6;
        if (bits>=8) {
            bits-=8;
            out.push_back(uint8_t(buffer>>bits));
        }
    }
    if (bits==6 || (pad && pad*2!=bits)) throw std::invalid_argument("Invalid base64 length");
    return out;
}

// Match src/kil/kok.ts normaller. Accumulate in the source's Float32 precision
// at canonical indices before copying the result across UV chart boundaries.
void recalculateNormals(Mesh& mesh, const std::vector<uint32_t>& canonical) {
    auto source = [&](uint32_t i) { return canonical.empty() ? i : canonical.at(i); };
    auto& v=mesh.vertices;
    for (auto& p : v) p.normal={};
    for (size_t i=0; i<mesh.indices.size(); i+=3) {
        auto a=mesh.indices[i], b=mesh.indices.at(i+1), c=mesh.indices.at(i+2);
        V3 u,w;
        for(int j=0;j<3;++j) {
            u[j]=double(v.at(b).position[j])-v.at(a).position[j];
            w[j]=double(v.at(c).position[j])-v.at(a).position[j];
        }
        for (int j=0;j<3;++j) {
            const int l=(j+1)%3, m=(j+2)%3;
            const double n=u[l]*w[m]-w[l]*u[m];
            for(auto k:{a,b,c}) {
                auto& x=v.at(source(k)).normal[j];
                x=float(x+n);
            }
        }
    }
    for (uint32_t i=0; i<v.size(); ++i) {
        if (source(i)!=i) continue;
        auto& n=v[i].normal;
        double length=std::hypot(double(n[0]),double(n[1]),double(n[2]));
        if (length>0) for (auto& x:n) x=float(x/length);
    }
    if (!canonical.empty())
        for (uint32_t i=0; i<v.size(); ++i) v[i].normal=v.at(source(i)).normal;
}
void recalculateNormals(Mesh& mesh) { recalculateNormals(mesh, {}); }
}
