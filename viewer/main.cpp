#include "window.hpp"
#include "interchange.hpp"
#include <windows.h>
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>

namespace nobody::viewer {

Framing::Framing(const Scene& scene) {
    std::array<float,3> low{}, high{};
    low.fill(std::numeric_limits<float>::max());
    high.fill(std::numeric_limits<float>::lowest());
    for (auto& mesh : scene) {
        for (auto& vertex : mesh.vertices) {
            for (int i = 0; i < 3; ++i) {
                low[i] = std::min(low[i], vertex.position[i]);
                high[i] = std::max(high[i], vertex.position[i]);
            }
        }
    }
    for (int i = 0; i < 3; ++i) centre[i] = (low[i] + high[i]) / 2;
    height = high[1] - low[1];
    diameter = std::hypot(high[0] - low[0], high[2] - low[2]);
}

Camera Framing::camera(View view, float aspect) const {
    Camera c;
    if (view == View::Body) {
        c.pitch = 0;
        c.yaw = 12;
        c.target = centre;
        c.floorY = centre[1] - 0.5f*height;
        c.height = 1.13f * std::max(height, diameter / aspect);
        c.distance = std::max(1.5f, 2.5f * c.height);
        c.focus = c.distance;
    } else {
        // src/sayfa/kamera.ts, EVI and ev. The original keeps the head in shot
        // on narrow screens and raises the framing slightly on very wide ones.
        c.height = std::max(c.height, 0.25f / aspect);
        float t = std::clamp((aspect - 1.9f) / 0.4f, 0.0f, 1.0f);
        c.target[1] = std::max(c.target[1] + 0.012f*t*t*(3 - 2*t), -0.36f + c.height/2);
        if (view != View::Portrait) {
            c.yaw = view == View::Front ? 0.0f : 90.0f;
            c.pitch = 0;
            c.focus = c.distance - (view == View::Front ? 0.055f : 0.032f);
        }
    }
    return c;
}

namespace {
constexpr std::string_view help = R"(Nobody | Vulkan studio

  nobody_viewer character.nobody [options]

  --output FILE.png     Render directly to a PNG, without opening a window
  --width N --height N  Resolution in pixels (1280 x 960 by default)
  --samples N           Progressive samples per pixel (128 by default)
  --view NAME           portrait (default), front, profile or body
  --yaw D --pitch D     Camera orbit in degrees
  --target X Y Z        Camera target in metres, relative to the head
  --distance M          Camera distance in metres
  --frame-height M      Visible height at the target in metres
  --focus M             Distance to focal plane in metres
  --aperture M          Lens radius in metres (0 disables depth of field)
  --exposure F          Linear exposure multiplier

  Drag to orbit, right or middle drag to pan. Scroll to zoom at the cursor.
  Arrow keys orbit. + and - zoom. Home resets the initial camera.
  1 portrait   2 front   3 profile   4 body   S save PNG   Esc close
)";

struct Options {
    std::filesystem::path input, output;
    uint32_t width = 1280, height = 960, samples = 128;
    View view = View::Portrait;
    std::optional<float> yaw, pitch, distance, focus, aperture, exposure, frameHeight;
    std::optional<std::array<float,3>> target;

    Camera initialCamera(const Framing& framing) const {
        Camera c = framing.camera(view, float(width)/height);
        if (yaw) c.yaw = *yaw;
        if (pitch) c.pitch = *pitch;
        if (target) c.target = *target;
        if (distance) {
            c.focus = std::max(0.01f, c.focus + (*distance - c.distance));
            c.distance = *distance;
        }
        if (focus) c.focus = *focus;
        if (aperture) c.aperture = *aperture;
        if (exposure) c.exposure = *exposure;
        if (frameHeight) c.height = *frameHeight;
        return c;
    }
};

std::string utf8(std::wstring_view arg) {
    int size = WideCharToMultiByte(CP_UTF8, 0, arg.data(), int(arg.size()), nullptr, 0, nullptr, nullptr);
    std::string text(size,'\0');
    if (size) WideCharToMultiByte(CP_UTF8, 0, arg.data(), int(arg.size()), text.data(), size, nullptr, nullptr);
    return text;
}

template<typename T>
T number(std::wstring_view arg, T low, T high) {
    auto s = utf8(arg);
    T result{};
    auto [end, err] = std::from_chars(s.data(), s.data() + s.size(), result);
    if (err != std::errc{} || end != s.data() + s.size() || !(result >= low && result <= high))
        throw std::invalid_argument("Invalid value '" + s + "', expected " +
                                    std::to_string(low) + " to " + std::to_string(high));
    return result;
}

Options parse(int argc, wchar_t** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::wstring_view arg = argv[i];
        auto next = [&]() -> std::wstring_view {
            if (++i >= argc) throw std::invalid_argument("Missing argument for " + utf8(arg));
            return argv[i];
        };
        if (arg == L"--output") {
            o.output = next();
            if (_wcsicmp(o.output.extension().c_str(), L".png") != 0)
                throw std::invalid_argument("--output requires a .png path");
        } else if (arg == L"--view") {
            auto view = next();
            if (view == L"portrait") o.view = View::Portrait;
            else if (view == L"front") o.view = View::Front;
            else if (view == L"profile") o.view = View::Profile;
            else if (view == L"body") o.view = View::Body;
            else throw std::invalid_argument("Unknown view. Choose portrait, front, profile or body.");
        } else if (arg == L"--width") o.width = number<uint32_t>(next(), 1, 8192);
        else if (arg == L"--height") o.height = number<uint32_t>(next(), 1, 8192);
        else if (arg == L"--samples") o.samples = number<uint32_t>(next(), 1, 65536);
        else if (arg == L"--yaw") o.yaw = number<float>(next(), -360, 360);
        else if (arg == L"--pitch") o.pitch = number<float>(next(), -89.9f, 89.9f);
        else if (arg == L"--distance") o.distance = number<float>(next(), 0.01f, 100);
        else if (arg == L"--frame-height") o.frameHeight = number<float>(next(), 0.001f, 100);
        else if (arg == L"--focus") o.focus = number<float>(next(), 0.001f, 100);
        else if (arg == L"--aperture") o.aperture = number<float>(next(), 0, 0.5f);
        else if (arg == L"--exposure") o.exposure = number<float>(next(), 0.001f, 100);
        else if (arg == L"--target") {
            std::array<float, 3> position;
            for (float& axis : position) axis = number<float>(next(), -100, 100);
            o.target = position;
        } else if (!arg.starts_with(L"-") && o.input.empty()) o.input = arg;
        else throw std::invalid_argument("Unexpected argument '" + utf8(arg) + "'");
    }
    if (o.input.empty()) throw std::invalid_argument("Provide the input .nobody file");
    return o;
}

int run(int argc, wchar_t** argv) {
    if (argc == 1 || std::wstring_view(argv[1]) == L"--help" || std::wstring_view(argv[1]) == L"-h") {
        std::cout << help;
        return argc == 1 ? 2 : 0;
    }
    auto options = parse(argc, argv);
    SkinMap skin;
    auto scene = loadScene(options.input, skin);
    Framing framing(scene);
    auto camera = options.initialCamera(framing);
    Renderer renderer(std::move(scene), std::move(skin));
    if (options.output.empty()) {
        std::cout << help << std::flush;
        showWindow(renderer, framing, camera, options.width, options.height, options.samples);
    } else {
        auto start = std::chrono::steady_clock::now();
        auto pixels = renderer.render(camera, options.width, options.height, 0, options.samples);
        writePng(options.output, options.width, options.height, pixels);
        const std::chrono::duration<double> dt = std::chrono::steady_clock::now() - start;
        std::cout << "Saved " << utf8(options.output.native()) << " " << options.width << " x " << options.height << " at " << options.samples
                  << " samples per pixel in " << dt.count() << " s\n";
    }
    return 0;
}
} // namespace
} // namespace nobody::viewer

int wmain(int argc, wchar_t** argv) {
    try {
        return nobody::viewer::run(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "nobody_viewer: " << e.what() << '\n';
        return 1;
    }
}
