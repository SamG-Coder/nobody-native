#include "hair.hpp"
#include "eyes/pose/pose.hpp"
#include "age/young.hpp"
#include "age_shader/age.hpp"
#include <future>
#include <mutex>

namespace nobody::hair {
namespace {
// Exactly the two startup workers from src/sayfa/kil_is.ts. Only the facial
// worker sees the lid position used for planting. The final display pose is
// applied to the packed, triangle-relative strands by makeTubes.
struct Planting {
    Kafa templateHead, planted;
    Teller scalp, face, all;
    std::vector<uint32_t> ayva;
    mutable std::once_flag youngReady;
    mutable Teller young;
    explicit Planting(const Kafa& raw):templateHead(raw), planted(raw) {
        auto task=std::async(std::launch::async,[&raw] {return kilYari(raw,{},true);});
        eyes::pose::poseLids(planted,58,true);
        face=kilYari(planted,{},false);
        ayva=ayvaTablo(planted);
        scalp=task.get();
        all=birlestir(scalp,face);
    }
    const Teller& supplemental() const {
        // The original delays seeding these until the age slider is used.
        std::call_once(youngReady,[this] {
            auto task=std::async(std::launch::async,[this] {return gencTeller(planted,{},scalp,true);});
            const auto b=gencTeller(planted,{},face,false);
            constexpr int ayvaSon=24000;
            young=sigdir(birlestir(task.get(),b),PARCA_SON-2*ayvaSon-int(all.parca.size()));
        });
        return young;
    }
    bool matches(const Kafa& k) const {
        const Kafa& a=templateHead;
        if(k.konum!=a.konum||k.ucgen!=a.ucgen||k.asil!=a.asil||k.bolge!=a.bolge||
           k.uv!=a.uv||k.maske!=a.maske||k.egri!=a.egri||k.goz.size()!=a.goz.size()) return false;
        for(const auto& [side,eye]:k.goz) {
            auto it=a.goz.find(side);
            if(it==a.goz.end()||eye.merkez!=it->second.merkez||eye.yaricap!=it->second.yaricap) return false;
        }
        return true;
    }
};

// Both skin passes and the geometry need the very same roots. Keep the most
// recent immutable result alive across these requests, including concurrent use.
std::shared_ptr<const Planting> plant(const Kafa& k) {
    static std::mutex lock;
    static std::shared_ptr<const Planting> last;
    std::lock_guard guard(lock);
    if(!last || !last->matches(k)) last=std::make_shared<Planting>(k);
    return last;
}
}
Kokler kokler(const Kafa& k) {return plant(k)->all.kok;}

std::vector<uint8_t> kokHaritasi(const Kafa& raw58,double age) {
    const auto groom=plant(raw58);
    // The original generates this map before merging the two batches.
    // In particular, (i * 7919) % 100 counts from the start of the facial batch.
    auto map=deriHaritasi(groom->planted,groom->face,DeriPay::kok);
    const auto patch=onDeri(map.kok,map.boy,std::round(32*kis((age-46)/12,0,1))/32);
    for(int y=0;y<patch.boy;++y)
        std::copy_n(patch.veri.begin()+4*y*patch.en,4*patch.en,
                    map.kok.begin()+4*((patch.y+y)*map.boy+patch.x));
    if(age!=58) {
        const auto masks=yasMaske(groom->all,groom->supplemental(),raw58);
        deriYas(map,masks,age);
    }
    return std::move(map.kok);
}
}

namespace nobody {
void addHair(Scene& scene,const Kafa& live,double age) {
    const auto groom=hair::plant(kafaKur(58));
    if(age==58) {
        hair::makeTubes(scene,live,groom->all,age,groom->ayva);
        return;
    }
    auto combined=hair::ardina(groom->all,&groom->supplemental());
    combined.tel=hair::yasTeller(groom->templateHead,combined,groom->all.kok.sayi,age);
    hair::makeTubes(scene,live,combined,age,groom->ayva);
}
}
