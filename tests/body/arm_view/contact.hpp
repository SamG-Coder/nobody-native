// Sweep hand triangles in Y, then check segment/triangle intersections.
// Exclude topological neighbours sharing a vertex. Coordinates in metres.
static bool piercing(Vec p,Vec q,Vec a,Vec b,Vec c) {
    Vec u=b-a,v=c-a,d=q-p, h=cross(d,v);
    double det=dot(u,h);
    if(std::abs(det)<1e-19) return false;
    double s=dot(p-a,h)/det;
    if(s<0 || s>1) return false;
    Vec k=cross(p-a,u);
    double t=dot(d,k)/det;
    if(t<0 || s+t>1) return false;
    double w=dot(v,k)/det;
    return w>0 && w<1;
}
static size_t contact(const nobody::Mesh& m) {
    struct Triangle {
        uint32_t index;
        Vec lo,hi;
    };
    std::vector<Triangle> list;
    auto p=[&](size_t i) { return m.vertices[m.indices[i]].position; };
    for(uint32_t i=0;i<m.indices.size();i+=3) {
        Vec lo=p(i),hi=lo;
        for(int a=1;a<3;a++) for(int k=0;k<3;k++) {
            lo[k]=std::min(lo[k],p(i+a)[k]);
            hi[k]=std::max(hi[k],p(i+a)[k]);
        }
        list.push_back({i,lo,hi});
    }
    std::sort(list.begin(),list.end(),[](auto a,auto b){return a.lo[1]<b.lo[1];});
    size_t hits=0;
    for(auto x=list.begin();x!=list.end();++x) {
        for(auto y=x+1;y!=list.end() && y->lo[1]<x->hi[1];++y) {
            if(y->lo[0]>x->hi[0] || y->hi[0]<x->lo[0] ||
               y->lo[2]>x->hi[2] || y->hi[2]<x->lo[2]) continue;
            auto a=x->index,b=y->index;
            bool shared=false;
            for(int i=0;i<3;i++) for(int j=0;j<3;j++)
                shared |= m.indices[a+i]==m.indices[b+j];
            if(shared) continue;
            bool hit=false;
            for(int k=0;k<3 && !hit;k++) {
                hit= piercing(p(a+k),p(a+(k+1)%3),p(b),p(b+1),p(b+2))
                  || piercing(p(b+k),p(b+(k+1)%3),p(a),p(a+1),p(a+2));
            }
            if(hit) {
                if(hits<8) std::cout << "crossing at " << p(a)[0] << ' ' << p(a)[1] << ' ' << p(a)[2] << ' ' << a/384 << ' ' << b/384 << '\n';
                ++hits;
            }
        }
    }
    std::cout << hits << " intersecting triangle pairs\n";
    for(int k:{420,470,515,565,620,675,725,780,860,925}) {
        float lo=1000;
        for(auto& v:m.vertices) if(std::abs(1000*v.position[1]+k)<5)
            lo=std::min(lo,1000*std::abs(v.position[0]));
        std::cout << "min |x| at -" << k << " mm is " << lo << " mm\n";
    }
    return hits;
}
