#include "window.hpp"
#include <windows.h>
#include <windowsx.h>
#include <wincodec.h>
#include <wrl/client.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <system_error>

namespace nobody::viewer {
namespace {
using Microsoft::WRL::ComPtr;

void check(HRESULT hr, const char* message) {
    if (FAILED(hr)) throw std::system_error(int(hr), std::system_category(), message);
}

// DIB and the WIC PNG encoder both use BGRA. The renderer reads out RGBA.
void copyPixels(std::span<const uint8_t> rgba, std::vector<uint8_t>& bgra, uint32_t w, uint32_t h) {
    if (rgba.size() != size_t(w)*h*4) throw std::runtime_error("Unexpected Vulkan readback size");
    bgra.resize(rgba.size());
    for (size_t i = 0; i < rgba.size(); i += 4) {
        bgra[i] = rgba[i+2];
        bgra[i+1] = rgba[i+1];
        bgra[i+2] = rgba[i];
        bgra[i+3] = rgba[i+3];
    }
}

void encodePng(const std::filesystem::path& file, uint32_t w, uint32_t h, std::vector<uint8_t>& bgra) {
    if (file.has_parent_path()) std::filesystem::create_directories(file.parent_path());
    check(CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED), "Initialize COM");
    struct Uninitialize { ~Uninitialize() { CoUninitialize(); } } guard;
    ComPtr<IWICImagingFactory> factory;
    check(CoCreateInstance(CLSID_WICImagingFactory, nullptr, CLSCTX_INPROC_SERVER,
                           IID_PPV_ARGS(&factory)), "Create WIC factory");
    ComPtr<IWICStream> stream;
    check(factory->CreateStream(&stream), "Create PNG stream");
    check(stream->InitializeFromFilename(file.c_str(), GENERIC_WRITE), "Open PNG file");
    ComPtr<IWICBitmapEncoder> encoder;
    check(factory->CreateEncoder(GUID_ContainerFormatPng, nullptr, &encoder), "Create PNG encoder");
    check(encoder->Initialize(stream.Get(), WICBitmapEncoderNoCache), "Initialize PNG encoder");
    ComPtr<IWICBitmapFrameEncode> frame;
    check(encoder->CreateNewFrame(&frame, nullptr), "Create PNG frame");
    check(frame->Initialize(nullptr), "Initialize PNG frame");
    check(frame->SetSize(w, h), "Set PNG size");
    WICPixelFormatGUID format = GUID_WICPixelFormat32bppBGRA;
    check(frame->SetPixelFormat(&format), "Set PNG pixel format");
    if (format != GUID_WICPixelFormat32bppBGRA) throw std::runtime_error("WIC does not support BGRA PNG");
    check(frame->WritePixels(h, 4*w, UINT(bgra.size()), bgra.data()), "Write PNG pixels");
    check(frame->Commit(), "Commit PNG frame");
    check(encoder->Commit(), "Commit PNG");
}

// Analytic critical damping from src/sayfa/hesap_kucuk.ts, Yay.git. Snap the
// settled value so tiny residuals cannot restart accumulation indefinitely.
struct Spring {
    double x, goal, speed = 0;
    explicit Spring(double value) : x(value), goal(value) {}
    bool moving() const { return x != goal || speed != 0; }
    double step(double w, double dt) {
        double d = x-goal, j = speed+w*d, e = std::exp(-w*dt);
        x = goal + (d+j*dt)*e;
        speed = (speed-w*j*dt)*e;
        if (std::abs(x-goal)+std::abs(speed)/w < 0.00001) {
            x = goal;
            speed = 0;
        }
        return x;
    }
};

struct CameraArm {
    Camera base, current;
    Spring yaw, pitch, logZoom{0};
    double anchorX{}, anchorY{};

    explicit CameraArm(Camera c) : base(c), current(c), yaw(c.yaw), pitch(c.pitch) {}
    bool moving() const { return yaw.moving() || pitch.moving() || logZoom.moving(); }
    void orbit(double dx, double dy) {
        // Inputs are measured in half viewport heights, as in girdi.ts.
        double sensitivity = 0.385/0.2 * std::sqrt(std::min(1.0, std::exp(logZoom.x))) *
                             180 / std::numbers::pi;
        yaw.goal -= dx*sensitivity;
        pitch.goal = std::clamp(pitch.goal - dy*sensitivity, -89.9, 89.9);
    }
    void zoom(double change, double x = 0, double y = 0) {
        anchorX = x;
        anchorY = y;
        logZoom.goal = std::clamp(logZoom.goal + change, std::log(0.005/base.height),
                                  std::log(std::max(4.0, 4.0/base.height)));
    }
    void translate(double dx, double dy) {
        constexpr double radians = std::numbers::pi/180;
        double a = current.yaw*radians, b = current.pitch*radians;
        // src/sayfa/kamera.ts, bakan(). Right and up vectors in world space.
        current.target[0] += float(dx*std::cos(a) - dy*std::sin(a)*std::sin(b));
        current.target[1] += float(dy*std::cos(b));
        current.target[2] -= float(dx*std::sin(a) + dy*std::cos(a)*std::sin(b));
    }
    void step(double dt, bool dragging) {
        current.yaw = float(yaw.step(dragging ? 34 : 9, dt));
        current.pitch = float(pitch.step(dragging ? 34 : 9, dt));
        if (!logZoom.moving()) return;
        // src/sayfa/kamera.ts, lens and kare. First dolly, then use a longer
        // lens near the face. Keep the point under the cursor on its ray.
        double k = std::exp(logZoom.step(13, dt));
        double u = base.distance*k, pivot = std::min(1.2, double(base.distance));
        double lens = u > pivot ? u : pivot*std::pow(u/pivot, 0.25);
        double h = base.height*k, dh = current.height-h;
        translate(dh*anchorX, dh*anchorY);
        current.height = float(h);
        current.distance = float(lens);
        current.focus = std::max(0.001f, current.distance+(base.focus-base.distance));
        double t = std::clamp((pivot-u)/(pivot*2/3), 0.0, 1.0);
        current.aperture = float(base.aperture*(1-0.35*t*t*(3-2*t))*
                                 std::pow(std::min(1.0,k),1.15)*lens/u);
    }
};

struct Window {
    Renderer& renderer;
    const Framing& framing;
    Camera home;
    CameraArm arm;
    uint32_t limit;
    uint32_t width{}, height{}, imageWidth{}, imageHeight{}, samples{};
    bool minimized{}, pan{}, screenshot{};
    POINT last{};
    std::vector<uint8_t> pixels;
    HWND hwnd{};

    Window(Renderer& renderer, const Framing& framing, Camera c, uint32_t samples)
        : renderer(renderer), framing(framing), home(c), arm(c), limit(samples) {}
    ~Window() { if (hwnd) DestroyWindow(hwnd); }

    void draw() {
        PAINTSTRUCT ps;
        auto dc = BeginPaint(hwnd, &ps);
        RECT area{};
        GetClientRect(hwnd, &area);
        if (pixels.empty()) FillRect(dc, &area, HBRUSH(GetStockObject(BLACK_BRUSH)));
        else {
            BITMAPINFO info{};
            info.bmiHeader.biSize = sizeof(BITMAPINFOHEADER);
            info.bmiHeader.biWidth = LONG(imageWidth);
            info.bmiHeader.biHeight = -LONG(imageHeight);
            info.bmiHeader.biPlanes = 1;
            info.bmiHeader.biBitCount = 32;
            info.bmiHeader.biCompression = BI_RGB;
            StretchDIBits(dc, 0, 0, area.right, area.bottom, 0, 0, imageWidth, imageHeight,
                          pixels.data(), &info, DIB_RGB_COLORS, SRCCOPY);
        }
        EndPaint(hwnd, &ps);
    }

    void key(WPARAM code) {
        switch (code) {
        case VK_ESCAPE: DestroyWindow(hwnd); break;
        case VK_HOME: case '0': arm = CameraArm(home); samples = 0; break;
        case '1': case '2': case '3': case '4': {
            Camera c = framing.camera(View(code - '1'), float(width)/std::max(1u,height));
            c.exposure = home.exposure;
            arm = CameraArm(c);
            samples = 0;
            break;
        }
        case VK_LEFT: arm.orbit(0.09, 0); break;
        case VK_RIGHT: arm.orbit(-0.09, 0); break;
        case VK_UP: arm.orbit(0, -0.06); break;
        case VK_DOWN: arm.orbit(0, 0.06); break;
        case VK_OEM_PLUS: case VK_ADD: arm.zoom(std::log(0.8)); break;
        case VK_OEM_MINUS: case VK_SUBTRACT: arm.zoom(std::log(1.25)); break;
        case 'S': screenshot = true; break;
        }
    }

    LRESULT handle(UINT msg, WPARAM w, LPARAM l) {
        POINT p{GET_X_LPARAM(l), GET_Y_LPARAM(l)};
        switch (msg) {
        case WM_SIZE: {
            minimized = w == SIZE_MINIMIZED || !LOWORD(l) || !HIWORD(l);
            if (minimized) break;
            const double scale = std::min(1.0, 8192.0/std::max(LOWORD(l), HIWORD(l)));
            width = std::max(1u, uint32_t(LOWORD(l)*scale));
            height = std::max(1u, uint32_t(HIWORD(l)*scale));
            samples = 0;
            break;
        }
        case WM_PAINT: draw(); break;
        case WM_ERASEBKGND: return 1;
        case WM_LBUTTONDOWN: case WM_RBUTTONDOWN: case WM_MBUTTONDOWN:
            pan = msg != WM_LBUTTONDOWN;
            last = p;
            SetCapture(hwnd);
            break;
        case WM_LBUTTONUP: case WM_RBUTTONUP: case WM_MBUTTONUP:
            if (GetCapture() == hwnd) ReleaseCapture();
            break;
        case WM_MOUSEMOVE:
            if (GetCapture() == hwnd && height) {
                double dx = double(p.x-last.x)/height, dy = double(last.y-p.y)/height;
                last = p;
                if (pan) arm.translate(-dx*arm.current.height, -dy*arm.current.height);
                else arm.orbit(2*dx, 2*dy);
                samples = 0;
            }
            break;
        case WM_MOUSEWHEEL:
            if (height && ScreenToClient(hwnd, &p)) {
                arm.zoom(std::clamp(-0.22*GET_WHEEL_DELTA_WPARAM(w)/WHEEL_DELTA, -0.5, 0.5),
                         (p.x - width*0.5)/height, (height*0.5 - p.y)/height);
            }
            break;
        case WM_KEYDOWN: key(w); break;
        case WM_DESTROY: PostQuitMessage(0); break;
        case WM_NCDESTROY: {
            HWND h = hwnd;
            hwnd = nullptr;
            return DefWindowProcW(h, msg, w, l);
        }
        default: return DefWindowProcW(hwnd, msg, w, l);
        }
        return 0;
    }

    static LRESULT CALLBACK procedure(HWND h, UINT msg, WPARAM w, LPARAM l) {
        Window* win = reinterpret_cast<Window*>(GetWindowLongPtrW(h, GWLP_USERDATA));
        if (msg == WM_NCCREATE) {
            win = static_cast<Window*>(reinterpret_cast<CREATESTRUCTW*>(l)->lpCreateParams);
            win->hwnd = h;
            SetWindowLongPtrW(h, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(win));
        }
        return win ? win->handle(msg,w,l) : DefWindowProcW(h,msg,w,l);
    }

    void save() {
        SYSTEMTIME t;
        GetLocalTime(&t);
        char name[80];
        std::snprintf(name, sizeof(name), "Nobody-%04u%02u%02u-%02u%02u%02u-%03u.png",
                      t.wYear,t.wMonth,t.wDay,t.wHour,t.wMinute,t.wSecond,t.wMilliseconds);
        try {
            encodePng(name, imageWidth, imageHeight, pixels);
            std::cout << "Saved " << name << " at " << samples << " samples per pixel\n" << std::flush;
        } catch (const std::exception& e) {
            std::cerr << "Screenshot failed: " << e.what() << '\n';
        }
        screenshot = false;
    }

    void loop() {
        using Clock = std::chrono::steady_clock;
        auto previous = Clock::now();
        for (;;) {
            MSG message;
            while (PeekMessageW(&message, nullptr, 0, 0, PM_REMOVE)) {
                if (message.message == WM_QUIT) return;
                TranslateMessage(&message);
                DispatchMessageW(&message);
            }
            if (minimized || !width || !height ||
                (!arm.moving() && samples == limit && !screenshot)) {
                WaitMessage();
                previous = Clock::now() - std::chrono::milliseconds(16);
                continue;
            }
            auto now = Clock::now();
            if (arm.moving()) {
                double dt = std::chrono::duration<double>(now-previous).count();
                arm.step(std::min(dt, 0.1), GetCapture() == hwnd);
                samples = 0;
            }
            previous = now;
            if (samples < limit) {
                auto rgba = renderer.render(arm.current, width, height, samples, 1);
                copyPixels(rgba, pixels, width, height);
                imageWidth = width;
                imageHeight = height;
                ++samples;
                if (samples == 1 || samples % 8 == 0 || samples == limit) {
                    auto title = L"Nobody  |  Vulkan  |  " + std::to_wstring(width) + L" × " +
                                 std::to_wstring(height) + L"  |  " + std::to_wstring(samples) +
                                 L" / " + std::to_wstring(limit) + L" spp";
                    SetWindowTextW(hwnd, title.c_str());
                }
                InvalidateRect(hwnd, nullptr, FALSE);
                UpdateWindow(hwnd);
            }
            if (screenshot) save();
        }
    }
};
} // namespace

void writePng(const std::filesystem::path& file, uint32_t w, uint32_t h, std::span<const uint8_t> rgba) {
    std::vector<uint8_t> bgra;
    copyPixels(rgba, bgra, w, h);
    encodePng(file, w, h, bgra);
}

void showWindow(Renderer& renderer, const Framing& framing, Camera c,
                uint32_t width, uint32_t height, uint32_t samples) {
    SetProcessDPIAware();
    WNDCLASSW wc{};
    wc.lpfnWndProc = Window::procedure;
    wc.hInstance = GetModuleHandleW(nullptr);
    wc.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    wc.lpszClassName = L"NobodyVulkanStudio";
    if (!RegisterClassW(&wc)) throw std::system_error(int(GetLastError()), std::system_category(), "Register window");
    Window window(renderer, framing, c, samples);
    RECT work{};
    SystemParametersInfoW(SPI_GETWORKAREA, 0, &work, 0);
    const double s = std::min({1.0, 0.92*(work.right-work.left)/width, 0.9*(work.bottom-work.top)/height});
    RECT r{0,0,std::max(1L,LONG(width*s)),std::max(1L,LONG(height*s))};
    AdjustWindowRect(&r, WS_OVERLAPPEDWINDOW, FALSE);
    HWND h = CreateWindowExW(0, wc.lpszClassName, L"Nobody  |  Vulkan", WS_OVERLAPPEDWINDOW,
                             CW_USEDEFAULT, CW_USEDEFAULT, r.right-r.left, r.bottom-r.top,
                             nullptr, nullptr, wc.hInstance, &window);
    if (!h) throw std::system_error(int(GetLastError()), std::system_category(), "Create window");
    ShowWindow(h, SW_SHOW);
    UpdateWindow(h);
    window.loop();
}
} // namespace nobody::viewer
