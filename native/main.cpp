#include "interchange.hpp"
#include "head/display_age.hpp"
#include "eyes/pose/pose.hpp"
#include "mouth/lips.hpp"
#include "tissue/tissue.hpp"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace nobody;
using Path = std::filesystem::path;

double number(std::string_view s) {
    double v{};
    const auto [ptr,ec]=std::from_chars(s.data(),s.data()+s.size(),v);
    if (ec!=std::errc{} || ptr!=s.data()+s.size() || !std::isfinite(v))
        throw std::invalid_argument("Invalid number "+std::string(s));
    return v;
}

void describe(const Scene& scene,const SkinMap& skin) {
    uint64_t vertices=0,triangles=0;
    float low=10,high=-10;
    std::map<Material,std::array<uint64_t,2>> counts;
    for (const auto& m:scene) {
        vertices+=m.vertices.size();
        triangles+=m.indices.size()/3;
        counts[m.material][0]+=m.vertices.size();
        counts[m.material][1]+=m.indices.size()/3;
        for (const auto& v:m.vertices) {
            low=std::min(low,v.position[1]); high=std::max(high,v.position[1]);
        }
    }
    std::cout<<scene.size()<<" meshes, "<<vertices<<" vertices, "<<triangles<<" triangles, "
             <<high-low<<" m vertical extent\n";
    constexpr const char* names[]={"plain","skin","eyes","hair","cloth","cornea","mouth","leather","mapped skin"};
    for (const auto& [material,totals] : counts)
        std::cout<<"  "<<names[material]<<"  "<<totals[0]<<" vertices  "<<totals[1]<<" triangles\n";
    if(skin.width) std::cout<<"  "<<skin.width<<" x "<<skin.height<<" material maps\n";
}

void generate(const Path& path,double age,const std::map<int,double>& actions,double seconds,bool studioBody) {
    const auto start=std::chrono::steady_clock::now();
    auto stage=[start](const char* name) {
        auto elapsed=std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now()-start);
        std::clog<<elapsed.count()<<" ms  "<<name<<'\n';
    };
    stage("Head, projection, UV charts, landmarks and age");
    const auto original=kafaKur(age);
    // Preserve the reference's unposed head for the garment solver, fitting
    // mouth parts and rooting hair. Pose only the copy used for drawing.
    auto live=original;
    tissue::Pose pose;
    if (!actions.empty()) {
        stage("Solving facial tissue");
        pose=tissue::pose(live,actions,seconds);
    }
    stage("Skin, pigment and relief");
    auto skin=makeSkin(original,age);
    stage("Lids and lips");
    if (actions.empty()) eyes::pose::poseLids(live,age);
    else eyes::pose::poseLids(live,original,pose.squint,pose.closed,pose.raised);
    adaptLips(live,age);
    Scene scene;
    scene.push_back(headMesh(live,skin));
    paintLips(skin,live,scene.front(),age);
    stage("Mouth");
    if (actions.empty()) addMouth(scene,original,age);
    else addMouth(scene,live,age,pose.jaw);
    stage("Eyes");
    addEyes(scene,live,age);
    // EnglandRPG owns its resident's exterior, costume and cloth simulation.
    // Keep the source's neck rings intact for the resident fitting.
    if (studioBody) {
        stage("Standalone body study");
        addBody(scene,original,age);
    }
    if (!actions.empty()) removeMouthRidge(scene.front(),original);
    stage("Hair and vellus");
    addHair(scene,live,age);
    stage("Validating and writing mesh and skin data");
    describe(scene,skin);
    saveScene(path,scene,skin);
    stage("Done");
    std::cout<<std::filesystem::absolute(path).string()<<'\n';
}
}

int main(int argc,char** argv) try {
    double age=58,seconds=0.35;
    std::map<int,double> actions;
    bool studioBody=false;
    Path path,inspect;
    for(int i=1;i<argc;++i) {
        std::string option=argv[i];
        auto argument=[&] {
            if(++i>=argc) throw std::invalid_argument("Missing argument for "+option);
            return std::string(argv[i]);
        };
        if (option=="--age") age=nobody::head::modelAge(number(argument()));
        else if (option=="--studio-body") studioBody=true;
        else if (option=="--model-age") age=number(argument());
        else if (option=="--seconds") seconds=number(argument());
        else if (option=="--au") {
            auto value=argument();
            auto split=value.find('=');
            if (split==std::string::npos) throw std::invalid_argument("Expected --au NUMBER=WEIGHT");
            double id=number(value.substr(0,split)), weight=number(value.substr(split+1));
            if (id!=std::floor(id) || id<1 || id>80 || weight<0 || weight>1)
                throw std::invalid_argument("Expected an action unit ID and a weight in [0,1]");
            actions[int(id)]=weight;
        }
        else if (option=="--output") path=argument();
        else if (option=="--inspect") inspect=argument();
        else if (option=="--help") {
            std::cout<<"nobody [--age 8..90 | --model-age 8..90] [--output out/Resident.nobody]\n"
                       "nobody --studio-body [--output out/Studio.nobody]\n"
                       "nobody --age 58 [--au NUMBER=WEIGHT ...] [--seconds 0.35] [--output PATH]\n"
                       "nobody --inspect out/Resident.nobody\n";
            return 0;
        } else throw std::invalid_argument("Unknown option "+option);
    }
    if(!inspect.empty()) {
        SkinMap skin;
        auto scene=loadScene(inspect,skin);
        describe(scene,skin);
    } else {
        if (path.empty()) path=studioBody ? "out/Studio.nobody" : "out/Resident.nobody";
        if(age<8 || age>90) throw std::invalid_argument("Age must be in [8,90]");
        if(path.extension()!=".nobody") throw std::invalid_argument("Output filename must end in .nobody");
        if (!actions.empty() && age!=58) throw std::invalid_argument("Expression export requires the original physical age 58");
        generate(path,age,actions,seconds,studioBody);
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"Nobody failed. "<<e.what()<<'\n';
    return 1;
}
