#include "skin/extra/grid/grid.hpp"
#include <fstream>

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const auto data = nobody::skin::extra::grid();
    std::ofstream out(argv[1],std::ios::binary);
    out.write(reinterpret_cast<const char*>(data.data()),data.size()*sizeof(uint32_t));
    return out.close(), out.good()?0:1;
}
