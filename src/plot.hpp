#pragma once
#include "analysis.hpp"

#include <cstdint>

#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

namespace graphium {

struct PlotClip {
    double left, top, right, bottom;
    bool operator==(const PlotClip&) const = default;
};

struct Shape {
    enum class Kind { line, box, dot, text, wedge, polygon } kind;
    double x, y, a, b;
    COLORREF color;
    std::wstring text;
    int font = 13;
    std::vector<Point> path;
    std::optional<COLORREF> fill;
    std::optional<PlotClip> clip;
    float stroke = 1.3f;
    std::uint8_t alpha = 255;
    bool data_mark = false;
};
struct Figure {
    int width, height;
    std::vector<Shape> shapes;
};

Figure draw_graph(const Project&, const Graph&, int width, int height);
Figure draw_layout(const Project&, const Layout&, int width, int height);
Figure animate_figure(const Figure& target, double progress);
void paint_figure(HDC, const Figure&);
void export_svg(const std::filesystem::path&, const Figure&, bool transparent = false);
enum class RasterFormat { png, jpeg, bmp, tiff };
void export_raster(const std::filesystem::path&, const Figure&, RasterFormat, int dpi = 96,
                   double scale = 1., bool transparent = false);
void export_png(const std::filesystem::path&, const Figure&, int dpi = 96, double scale = 1., bool transparent = false);

}
