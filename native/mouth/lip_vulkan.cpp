#include "lip_shader.hpp"
#include "skin/gpu.hpp"
#include <stdexcept>

namespace nobody::mouth {

// Run dudakboya.wgsl at covered atlas texels only. In particular, its
// sin-based microrelief hash must be evaluated on the graphics device.
std::vector<F3> lipVulkan(const std::vector<LipPoint>& points,const LipFrame& frame,
                          const LipColour& colour,double age) {
    static_assert(sizeof(LipPoint)==9*sizeof(float));
    static_assert(sizeof(F4)==4*sizeof(float));
    if (points.empty()) return {};
    const F4 uniforms[]{colour.alt,colour.ust,colour.dis,colour.k0,colour.ciz,colour.sin,
                        colour.ten,colour.ust2,colour.yakin,colour.kos,colour.ic};
    std::array<F4,36> mouth{};
    mouth[0]={0,0,0,std::clamp(frame.lightX,-1.f,1.f)};
    mouth[1]={1,0,0,frame.halfWidth};
    mouth[2]={0,1,0,0};
    mouth[3]={0,0,1,frame.gap};
    for (size_t i=0;i<frame.cuts.size();++i)
        mouth[4+i]={frame.cuts[i][0],0,frame.cuts[i][1],0};

    skin::Gpu gpu;
    const auto params=gpu.uniform(uniforms), pose=gpu.storage(mouth);
    const auto gains=age==58?nullptr:gpu.storage(colour.gains);
    std::vector<F3> out;
    out.reserve(points.size());
    // Stay within the minimum Vulkan storage buffer and dispatch limits.
    constexpr size_t batch=1u<<20;
    for (size_t start=0;start<points.size();start+=batch) {
        const size_t n=std::min(batch,points.size()-start);
        const auto input=gpu.storage(std::span(points).subspan(start,n));
        const auto result=gpu.buffer(sizeof(F4)*n);
        skin::Bindings bindings{{0,params},{1,pose},{2,input},{3,result}};
        if (gains) bindings.emplace(4,gains);
        gpu.compute(age==58?"lip58":"lipAge",bindings,uint32_t((n+63)/64));
        for (const auto& c:gpu.read<F4>(result)) {
            if (!std::isfinite(c[0]) || !std::isfinite(c[1]) || !std::isfinite(c[2]))
                throw std::runtime_error("Non-finite Vulkan lip colour");
            out.push_back({c[0],c[1],c[2]});
        }
    }
    return out;
}
} // namespace nobody::mouth
