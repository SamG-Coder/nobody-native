#pragma once
#include "common.hpp"
#include <algorithm>
#include <limits>

// Strict triangle crossings in millimetres. Boundary touches, coplanar contact
// and shared vertices are permitted. Each BVH leaf holds at most eight faces.
namespace assembly {
using nobody::V3;
inline V3 difference(V3 a, V3 b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
inline V3 cross(V3 a, V3 b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
inline double dot(V3 a, V3 b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

struct Bounds {
    static constexpr double inf=std::numeric_limits<double>::infinity();
    V3 lo{inf,inf,inf}, hi{-inf,-inf,-inf};
    void include(V3 p) {
        for (int i=0; i<3; ++i) {
            lo[i]=std::min(lo[i],p[i]);
            hi[i]=std::max(hi[i],p[i]);
        }
    }
    bool overlaps(const Bounds& b) const {
        for (int i=0; i<3; ++i)
            if (lo[i]>b.hi[i] || hi[i]<b.lo[i]) return false;
        return true;
    }
};
using Triangle=std::array<V3,3>;
struct Face { Bounds box; size_t offset; };
struct Node { Bounds box; int begin, end, left=-1, right=-1; };
struct Tree {
    const nobody::Mesh& mesh;
    std::vector<Face> faces;
    std::vector<Node> nodes;
    V3 point(size_t offset) const {
        const auto& p=mesh.vertices[mesh.indices[offset]].position;
        return {1000.*p[0],1000.*p[1],1000.*p[2]};
    }
    Triangle triangle(const Face& f) const {
        return {point(f.offset),point(f.offset+1),point(f.offset+2)};
    }
    int build(int begin, int end) {
        Node node{{},begin,end};
        for (int i=begin; i<end; ++i) {
            node.box.include(faces[i].box.lo);
            node.box.include(faces[i].box.hi);
        }
        const int id=int(nodes.size());
        nodes.push_back(node);
        if (end-begin>8) {
            const auto extent=difference(node.box.hi,node.box.lo);
            const int a=int(std::max_element(extent.begin(),extent.end())-extent.begin());
            const int mid=(begin+end)/2;
            std::nth_element(faces.begin()+begin, faces.begin()+mid, faces.begin()+end,
                [a](const Face& x,const Face& y) {
                    return x.box.lo[a]+x.box.hi[a] < y.box.lo[a]+y.box.hi[a];
                });
            const int left=build(begin,mid), right=build(mid,end);
            nodes[id].left=left;
            nodes[id].right=right;
        }
        return id;
    }
    explicit Tree(const nobody::Mesh& m, size_t omitStart=0, size_t omitEnd=0) : mesh(m) {
        faces.reserve(mesh.indices.size()/3);
        for (size_t i=0; i<mesh.indices.size(); i+=3) {
            if (i>=omitStart && i<omitEnd) continue;
            Face f{{},i};
            for (int j=0; j<3; ++j) f.box.include(point(i+j));
            faces.push_back(f);
        }
        nodes.reserve(faces.size()/2+1);
        build(0,int(faces.size()));
    }
};

struct Crossings {
    const Tree &a, &b;
    Bounds where;
    size_t count=0;
    bool pierces(const Triangle& from, const Triangle& to) {
        const auto x=difference(to[1],to[0]), y=difference(to[2],to[0]), n=cross(x,y);
        double d[3];
        for (int i=0; i<3; ++i) d[i]=dot(n,difference(from[i],to[0]));
        for (int i=0; i<3; ++i) {
            const int j=(i+1)%3;
            if (d[i]*d[j]>=0.) continue;
            const double t=d[i]/(d[i]-d[j]);
            if (t<1e-7 || t>1.-1e-7) continue;
            V3 q;
            for (int k=0; k<3; ++k) q[k]=from[i][k]+(from[j][k]-from[i][k])*t;
            const auto v=difference(q,to[0]);
            const double u=dot(cross(v,y),n), w=dot(cross(x,v),n), den=dot(n,n);
            if (u>den*1e-8 && w>den*1e-8 && u+w<den*(1.-1e-8)) {
                where.include(q);
                return true;
            }
        }
        return false;
    }
    bool adjacent(const Face& x, const Face& y) const {
        for (int i=0; i<3; ++i)
            for (int j=0; j<3; ++j)
                if (a.mesh.indices[x.offset+i]==a.mesh.indices[y.offset+j]) return true;
        return false;
    }
    void visit(int i=0, int j=0) {
        const Node &x=a.nodes[i], &y=b.nodes[j];
        if (!x.box.overlaps(y.box)) return;
        const bool same=&a==&b;
        if (same && i==j && x.left>=0) {
            visit(x.left,x.left); visit(x.left,x.right); visit(x.right,x.right);
        } else if (x.left>=0 && (y.left<0 || x.end-x.begin>=y.end-y.begin)) {
            visit(x.left,j); visit(x.right,j);
        } else if (y.left>=0) {
            visit(i,y.left); visit(i,y.right);
        } else {
            for (int s=x.begin; s<x.end; ++s) for (int t=y.begin; t<y.end; ++t) {
                if (same && i==j && s>=t) continue;
                const auto &f=a.faces[s], &g=b.faces[t];
                if (!f.box.overlaps(g.box) || (same && adjacent(f,g))) continue;
                const auto p=a.triangle(f), q=b.triangle(g);
                if (pierces(p,q) || pierces(q,p)) ++count;
            }
        }
    }
};
}
