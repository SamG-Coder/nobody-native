// Test-only transport for the native lid positions, outer contours and eyes.
#include "eyes/pose/pose.hpp"

#include <bit>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

template<class Array>
static void writeArray(const Array& values) {
    static_assert(std::endian::native == std::endian::little);
    const auto n = static_cast<uint32_t>(values.size());
    std::cout.write(reinterpret_cast<const char*>(&n), sizeof(n));
    std::cout.write(reinterpret_cast<const char*>(values.data()), n * sizeof(typename Array::value_type));
}

int main(int argc, char** argv) try {
    const bool planting = argc == 3 && std::string_view(argv[2]) == "--planting";
    const bool overlay = argc == 8 && std::string_view(argv[2]) == "--overlay";
    if (argc != 2 && !planting && !overlay)
        throw std::invalid_argument("usage: nobody_pose_dump <age> [--planting | --overlay positions.f32 squint closedL closedR raised]");
    const double age = std::stod(argv[1]);
    if (!std::isfinite(age) || age < 8 || age > 90) throw std::invalid_argument("invalid age");
#ifdef _WIN32
    if (_setmode(_fileno(stdout), _O_BINARY) < 0) throw std::runtime_error("binary output failed");
#endif
    auto head = nobody::kafaKur(age);
    if (overlay) {
        if (age != 58) throw std::invalid_argument("tissue overlay requires age 58");
        const auto rest = head;
        std::ifstream data(argv[3], std::ios::binary);
        if (!data.read(reinterpret_cast<char*>(head.konum.data()), head.konum.size() * sizeof(float))
            || data.peek() != std::char_traits<char>::eof())
            throw std::runtime_error("invalid tissue position input");
        nobody::eyes::pose::poseLids(head, rest, std::stod(argv[4]),
            {std::stod(argv[5]), std::stod(argv[6])}, std::stod(argv[7]));
    } else {
        nobody::eyes::pose::poseLids(head, age, planting);
    }
    std::cout.exceptions(std::ios::failbit | std::ios::badbit);
    writeArray(head.konum);
    for (auto side : {"L", "R"}) {
        writeArray(head.egri.at(std::string("kapak_ust_dis_") + side));
        writeArray(head.egri.at(std::string("kapak_alt_dis_") + side));
        if (overlay) writeArray(head.goz.at(side).merkez);
    }
    std::cout.flush();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
