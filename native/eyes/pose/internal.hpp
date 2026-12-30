#pragma once
#include "eyes/optics.hpp"
#include "pose.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <vector>

namespace nobody::eyes::pose {
constexpr int SUTUN = 73, KAYIT = 28, YAYT = 4*4*SUTUN;
constexpr double KAPALI = 9.3, KIRP_CEVRE = 0.85, GERI = 0.7;
constexpr int tb(int halka, int alt, int j) {
    return 4*((2*halka+alt)*SUTUN+j);
}
inline double arti(double x, double h) {
    return x <= -h ? 0 : x >= h ? x : (x+h)*(x+h)/(4*h);
}
struct Topo {
    std::vector<uint32_t> id, bas, kom, ka, kb;
    std::vector<int32_t> no;
};
struct Zemin {
    V3 C;
    double yon;
    Topo T;
    std::vector<double> P, u;
    std::vector<float> r, la, be, s, k_;
    std::vector<uint32_t> uo, ao, ua, aa;
    std::vector<uint8_t> ust, icte, kenar;
    std::array<double,SUTUN> kv;
};
struct KapakHal {
    double ust{}, alt{}, altYan{}, altYay{}, altGul{}, kirp{}, kisma{}, kas{},
           kose{1}, pinar{}, dudak{}, disKose{}, altDudak{};
    Don don;
};
struct Kurgu {
    V3 C;
    double yon;
    std::vector<float> on, s, tablo;
    std::vector<uint32_t> kopya, kopyaBas, kal;
    std::array<std::vector<uint32_t>,2> dis, capa;
};
Zemin zemin(const Kafa& K,bool left);
Zemin zeminForAge(const Kafa& K,const Zemin& base);
std::vector<float> revise(Zemin& z, double age, bool left, const std::vector<float>& oturan, bool alternate);
void fitAge(const Zemin& z, const std::vector<float>& t, std::vector<float>& tablo,
            std::array<double,SUTUN>& kvj, std::array<double,SUTUN>& es, std::vector<double>& sinir);
using Pull = std::array<std::array<std::array<double,2>,SUTUN>,2>;
std::vector<float> kolon(const Kurgu&,const KapakHal&,const Pull* pull=nullptr);
std::vector<float> tekKayma(const Kurgu& k, const KapakHal& h,
                           const std::vector<float>* F=nullptr,const Pull* pull=nullptr);
KapakHal portreHal(V3 centre, bool left);
KapakHal yasHal(KapakHal h,const std::array<double,4>& w,const std::array<double,2>& pay);
std::array<double,2> fitTarget(const std::array<Kurgu,2>& base,std::array<Kurgu,2>& target,int y);
using Obstacle = std::function<double(double,double,double,uint32_t)>;
void gerginZar(std::vector<double>& X,const Topo& T,const std::vector<uint8_t>& ser,
               const std::vector<uint8_t>& satirda,const Obstacle& engel);
void spread(std::vector<double>& X,const Zemin& z,const std::vector<uint32_t>& ozgur,
            const std::vector<double>& cv,std::vector<double>& V,const std::vector<uint8_t>& ser,
            const std::vector<uint8_t>& sat,double age);
void closedFold(std::vector<double>& X,const Zemin& z,const Kurgu& k,
                const std::vector<uint32_t>& ozgur,
                const std::array<std::array<double,2>,SUTUN>& E,double age);
void kapali58(const Zemin& z,Kurgu& k,const std::vector<std::array<double,4>>& muscle);
Pull tissuePull(const Kurgu& k,const std::vector<float>& posed,const std::vector<float>& rest);
KapakHal expressionHal(V3 centre,bool left,double squint,double closed,double raised);
}
