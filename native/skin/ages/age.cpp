#include "age.hpp"
#include "atoms.hpp"
#include "paint.hpp"
#include "shared.hpp"
#include "skin/half.hpp"
#include "skin/extra/extra.hpp"
#include "skin/extra/eyes/eyes.hpp"
#include "tables.hpp"

#include <algorithm>
#include <cmath>

namespace nobody::skin {
namespace {

constexpr uint32_t size = 2048;
constexpr uint32_t q = size / 4;
constexpr std::array<int,3> slots{0,1,3};
constexpr std::array<int,3> years{8,24,90};

void mipChain(Gpu& g, Resource texture, uint32_t layer, bool colour) {
    for (uint32_t m=1; (size>>m)>0; ++m)
        g.draw("tam",colour?"mip8":"mip",g.view(texture,m,layer),
               {{12,g.view(texture,m-1,layer)}},Blend::none,0,true);
}

// src/doku/yassapma.ts. The original vertex shader reads these deviations
// from the colour atlas next to the expression maps.
std::vector<uint8_t> normalDeviations(double w8,double w24) {
    constexpr int n = 96;
    std::array<std::vector<float>,4> ac;
    for (int i=0; i<4; ++i) {
        const auto& t = ages::SAPMA_TABLO[i];
        ac[i]=ages::ornekle(ages::katsayi(t),t.g,n,n);
    }
    std::vector<uint8_t> out(4*n*n);
    for (int i=0; i<n*n; ++i) for (int k=0; k<2; ++k) {
        const double f=w8*ac[k][i]+w24*ac[2+k][i];
        out[4*i+k]=uint8_t(std::clamp(std::floor(128.5+(127/.2126)*f),1.,255.));
    }
    return out;
}

// src/doku/yaskatman.ts pisir() and src/hucre/yaskabart.ts gec(). The
// second shader reads the complete array, so write it to a separate image
// and copy back before reading the layer to generate mip levels.
void bakeLayer(Gpu& g, const Passes& p, Resource params, int i) {
    constexpr auto gridSize=ages::IZGARA;
    const auto v=ages::ac(i);
    const auto grid=g.texture(Format::rgba16,gridSize,gridSize,3);
    std::vector<uint16_t> encoded;
    encoded.reserve(v.izgara.size());
    for(float f:v.izgara) encoded.push_back(half(f));
    g.upload(grid,encoded,0,0,0,gridSize,gridSize,3);
    for (bool colour:{false,true}) {
        const auto& values=colour?v.renk:v.kab;
        const auto dest=colour?p.B:p.A;
        const auto layer=uint32_t((colour?3:8)+i);
        const auto temp=g.texture(colour?Format::rg16:Format::r16,size,size);
        const auto tv=g.view(temp,0,0);
        const Bindings stroke{{0,params},{16,g.storage(values)}};
        const int count=int(values.size()/8);
        for(int first=0;first<count;first+=1500)
            g.draw("atdort",colour?"atomR":"atomH",tv,stroke,Blend::add,
                   std::min(1500,count-first),first==0,0,0,0,0,first);

        const Bindings layers{{0,params},{1,p.TP},{2,p.orn},{12,tv},{17,grid}};
        const auto target=g.view(dest,0,layer);
        const uint32_t tile=size/8;
        for(uint32_t c=0;c<64;++c)
            g.draw("tam",colour?"yasR":"yasH",target,layers,Blend::none,
                   0,c==0,tile*(c%8),tile*(c/8),tile,tile);
        const auto adjusted=g.texture(colour?Format::rgba8:Format::r16,size,size);
        const auto writeView=g.view(adjusted,0,0);
        const Bindings relief{{0,p.Au},{1,p.orn},{2,p.A},{3,p.B},{4,p.D},{5,p.H}};
        for(uint32_t c=0;c<64;++c)
            g.draw("hcTam",colour?"hcRenk":"hcYuk",writeView,relief,Blend::none,
                   0,c==0,tile*(c%8),tile*(c/8),tile,tile,i);
        g.copyLayer(adjusted,dest,layer);
        mipChain(g,dest,layer,colour);
    }
}

} // namespace

void applyAge(Gpu& g, const DeriData& data, Passes& p, double age) {
    if (age==58) return;
    const auto w=ages::yasAgirlik(age);
    const auto b=ages::yasBoyaKur(data,age);
    // All three spot tiles share one mip chain. The final quadrant holds
    // each ear's fine strokes, including the original age 58 tile.
    for(int i=0;i<3;++i) {
        const uint32_t k=slots[i];
        g.upload(p.B,b.benek[i],2*q*(i&1),2*q*(i>>1),2,2*q,2*q);
        g.upload(p.B,extra::kulakIzKaro(years[i]),size/2+16+(k&1)*244,
                 size/2+16+(k>>1)*244,2,244,244);
    }
    g.upload(p.B,b.sabit,0,2*q,1,q,q);
    g.upload(p.B,b.sabit2,0,3*q,1,q,q);
    mipChain(g,p.B,2,true);

    // The browser bakes asynchronously. For native generation wait for each
    // active age before exposing the final age weights and material.
    const auto params=g.uniform(ayarVeri());
    std::array<double,4> ready{};
    constexpr std::array<std::string_view,3> eyeTables{
        tables::goz_cocuk_tablo_T,tables::goz_genc_tablo_T,tables::goz_yasli_tablo_T};
    for(int i=0;i<3;++i) if(w[slots[i]]>0) {
        bakeLayer(g,p,params,i);
        ready[i]=ready[3]=1;
        g.upload(p.B,decode(eyeTables[i]),q+176+i*48,2*q+128,1,48,72);
    }
    g.upload(p.B,b.karo,q,2*q,1,176,124);
    g.upload(p.B,b.isik,q,3*q,1,88,62);
    g.upload(p.B,extra::cevreYas(age),q,2*q+128,1,16,24);
    g.upload(p.B,extra::cevreKivrim(age),q,2*q+160,1,48,2);
    if(w[0]+w[1]>0) g.upload(p.B,normalDeviations(w[0],w[1]),q+64,2*q+128,1,96,96);
    // New uniform rather than overwriting p.Au while it can still be read
    // by the previously submitted age correction passes.
    p.Au=g.uniform(ayar(age,b.sayi,ready));
}

} // namespace nobody::skin
