#pragma once
#include "common.hpp"
#include <filesystem>
namespace nobody {
void recalculateNormals(Mesh&, const std::vector<uint32_t>& canonical);
Mesh headMesh(const Kafa&, const SkinMap&);
void validateScene(const Scene&,const SkinMap&);
void saveScene(const std::filesystem::path&,const Scene&,const SkinMap&);
Scene loadScene(const std::filesystem::path&,SkinMap&);
}
