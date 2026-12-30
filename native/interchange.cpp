#include "interchange.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace nobody {
namespace {
using Path = std::filesystem::path;
static_assert(std::endian::native == std::endian::little && sizeof(Vertex)==52);
constexpr uint64_t maxVertices=12000000, maxIndices=72000000;
constexpr uint32_t maxMeshes=4096, maxSide=8192;

void check(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}
Path skinName(Path name) { return name.replace_extension(".skin"); }

template<class T>
void write(std::ofstream& out, const T* data, size_t n) {
    out.write(reinterpret_cast<const char*>(data), std::streamsize(n*sizeof(T)));
}
class Reader {
    std::ifstream input;
    uint64_t left;
public:
    Reader(const Path& path, std::string_view magic) : input(path,std::ios::binary) {
        check(input.is_open(), "Cannot read "+path.string());
        input.exceptions(std::ios::badbit|std::ios::failbit);
        left=std::filesystem::file_size(path);
        char tag[8];
        read(tag,8);
        check(std::string_view(tag,8)==magic, "Wrong signature in "+path.string());
    }
    template<class T> void read(T* values, size_t count) {
        check(count<=left/sizeof(T),"Truncated Nobody data");
        input.read(reinterpret_cast<char*>(values),std::streamsize(count*sizeof(T)));
        left-=count*sizeof(T);
    }
    template<class T> void readArray(std::vector<T>& values, size_t count) {
        check(count<=left/sizeof(T),"Invalid array length");
        values.resize(count);
        read(values.data(),count);
    }
    uint32_t number() { uint32_t result; read(&result,1); return result; }
    void finish() { check(!left, "Trailing data in Nobody file"); }
};
bool validSide(uint32_t side) { return side>0 && side<=maxSide; }
bool hasSkin(const Scene& scene) {
    return std::any_of(scene.begin(),scene.end(),[](auto& m){return m.material==MappedSkin;});
}
}

Mesh headMesh(const Kafa& head, const SkinMap& skin) {
    const size_t n=head.asil.size();
    check(head.konum.size()==n*3 && head.uv.size()==n*2, "Incomplete head");
    const bool mapped = skin.width!=0;
    check(!mapped || skin.specular.size()==n, "Missing skin specular field");
    Mesh mesh{mapped ? MappedSkin : Skin};
    mesh.indices=head.ucgen;
    mesh.vertices.resize(n);
    for(size_t i=0;i<n;++i) {
        Vertex& v=mesh.vertices[i];
        std::copy_n(head.konum.data()+3*i,3,v.position.begin());
        std::copy_n(head.uv.data()+2*i,2,v.uv.begin());
        if (mapped) {
            v.colour={1,1,1};
            v.roughness=1;
            v.specular=skin.specular[i];
        } else {
            v.colour={0.46f,0.46f,0.46f};
        }
    }
    recalculateNormals(mesh, head.asil);
    return mesh;
}

void validateScene(const Scene& scene, const SkinMap& skin) {
    check(!scene.empty() && scene.size()<=maxMeshes,"Invalid number of meshes");
    uint64_t verts=0,indices=0;
    for (size_t j=0; j<scene.size(); ++j) {
        auto& m=scene[j];
        verts+=m.vertices.size(); indices+=m.indices.size();
        check(verts<=maxVertices && indices<=maxIndices,"Scene exceeds engine geometry limits");
        check(m.material<=MappedSkin && !m.vertices.empty() && !m.indices.empty() && m.indices.size()%3==0,
              "Invalid mesh "+std::to_string(j));
        for(auto index:m.indices) if(index>=m.vertices.size())
            throw std::runtime_error("Out of range index in mesh "+std::to_string(j));
        for(size_t i=0; i<m.vertices.size(); ++i) {
            const Vertex& v=m.vertices[i];
            float length2=0;
            bool valid=v.specular>=0 && v.specular<=1 && v.roughness>=0 && v.roughness<=1;
            for(int k=0;k<3;++k) {
                valid &= std::abs(v.position[k])<=10 && v.colour[k]<=1 && v.colour[k]>=0;
                length2+=v.normal[k]*v.normal[k];
            }
            if (!valid || !(length2>0.98f && length2<1.02f) || !std::isfinite(v.uv[0]) || !std::isfinite(v.uv[1]))
                throw std::runtime_error("Invalid mesh "+std::to_string(j)+" vertex "+std::to_string(i)
                    +" normal^2="+std::to_string(length2)+" roughness="+std::to_string(v.roughness)
                    +" F0="+std::to_string(v.specular)+" RGB="+std::to_string(v.colour[0])+","+
                    std::to_string(v.colour[1])+","+std::to_string(v.colour[2]));
        }
    }
    if (hasSkin(scene)) {
        const auto size=size_t(4)*skin.width*skin.height;
        check(validSide(skin.width) && validSide(skin.height) && skin.albedo.size()==size && skin.normal.size()==size,
              "Incomplete skin map");
    }
}

static void writeScene(const Path& path,const Scene& scene,const SkinMap& skin) {
    auto writer=[](const Path& file) {
        std::ofstream out;
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out.open(file,std::ios::binary);
        return out;
    };
    if (hasSkin(scene)) {
        auto out=writer(skinName(path));
        write(out,"NBSKIN01",8);
        write(out,&skin.width,1); write(out,&skin.height,1);
        write(out,skin.albedo.data(),skin.albedo.size());
        write(out,skin.normal.data(),skin.normal.size());
        out.close();
    }
    auto out=writer(path);
    write(out,"NOBODY01",8);
    const uint32_t count=uint32_t(scene.size());
    write(out,&count,1);
    for (auto& m:scene) {
        uint32_t header[]={m.material,uint32_t(m.vertices.size()),uint32_t(m.indices.size())};
        write(out,header,3);
        write(out,m.vertices.data(),m.vertices.size());
        write(out,m.indices.data(),m.indices.size());
    }
    out.close();
}

// Fully write both files before making either of them visible to the renderer.
// If publication fails, restore the previous pair. A kill during the rename
// window leaves a recoverable staging directory and never exposes an old mesh
// with new material data.
void saveScene(const Path& path,const Scene& scene,const SkinMap& skin) {
    namespace fs=std::filesystem;
    validateScene(scene,skin);
    check(path.extension()==".nobody","Output must use .nobody extension");
    if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
    Path dir=path;
    dir += ".writing";
    check(fs::create_directory(dir),"Check an interrupted export in "+dir.string());
    const auto temp=dir/"next.nobody", prev=dir/"old.nobody";
    const auto map=skinName(path);
    const bool mapped=hasSkin(scene);
    bool savedMesh=false, savedMap=false, wroteMap=false;
    try {
        check(!fs::exists(path) || fs::is_regular_file(path),"Destination is not a file");
        check(!mapped || !fs::exists(map) || fs::is_regular_file(map),"Skin destination is not a file");
        writeScene(temp,scene,skin);
        if (fs::exists(path)) { fs::rename(path,prev); savedMesh=true; }
        if (mapped) {
            if (fs::exists(map)) { fs::rename(map,skinName(prev)); savedMap=true; }
            fs::rename(skinName(temp),map);
            wroteMap=true;
        }
        fs::rename(temp,path);
    } catch (...) {
        if (wroteMap) fs::remove(map);
        if (savedMap) fs::rename(skinName(prev),map);
        if (savedMesh) fs::rename(prev,path);
        fs::remove(temp);
        fs::remove(skinName(temp));
        fs::remove(dir);
        throw;
    }
    if (savedMesh) fs::remove(prev);
    if (savedMap) fs::remove(skinName(prev));
    fs::remove(dir);
}
Scene loadScene(const Path& path,SkinMap& skin) {
    Reader in(path,"NOBODY01");
    const auto count=in.number();
    check(count>0 && count<=maxMeshes,"Invalid mesh count");
    Scene scene(count);
    uint64_t verts=0, indices=0;
    for (auto& m:scene) {
        m.material=Material(in.number());
        const auto n=in.number(), k=in.number();
        verts+=n; indices+=k;
        check(verts<=maxVertices && indices<=maxIndices,"Scene exceeds engine geometry limits");
        in.readArray(m.vertices,n);
        in.readArray(m.indices,k);
    }
    in.finish();
    skin={};
    if (hasSkin(scene)) {
        Reader data(skinName(path),"NBSKIN01");
        skin.width=data.number(); skin.height=data.number();
        check(validSide(skin.width) && validSide(skin.height),"Invalid skin map dimensions");
        const size_t size=size_t(4)*skin.width*skin.height;
        data.readArray(skin.albedo,size);
        data.readArray(skin.normal,size);
        data.finish();
    }
    validateScene(scene,skin);
    return scene;
}
}
