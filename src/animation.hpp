#pragma once

#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <cstddef>
#include <cstdint>

namespace graphium {

inline constexpr std::uint32_t max_transition_ms = 250;
inline constexpr std::uint32_t nav_transition_ms = 160;
inline constexpr std::uint32_t hover_transition_ms = 120;
inline constexpr std::uint32_t chart_transition_ms = 220;
inline constexpr std::uint32_t table_highlight_ms = 180;
inline constexpr std::uint32_t animation_frame_ms = 16;

double ease_out_cubic(double t);
bool system_animations_enabled();
bool animations_effective(bool app_animations_enabled);
COLORREF blend_color(COLORREF from, COLORREF to, double t);

struct Tween {
    std::uint64_t start_ms = 0;
    std::uint32_t duration_ms = 0;
    double from = 0.0;
    double to = 0.0;
    bool active = false;

    void start(std::uint64_t now_ms, double from_value, double to_value, std::uint32_t requested_ms, bool enabled);
    double progress_at(std::uint64_t now_ms) const;
    double value_at(std::uint64_t now_ms) const;
    bool finished(std::uint64_t now_ms) const;
};

struct AnimationManager {
    Tween nav_indicator;
    Tween hover_tint;
    Tween chart_reveal;
    Tween table_highlight;
    int hover_item = -1;
    std::size_t highlight_row_begin = 0;
    std::size_t highlight_row_end = 0;

    void start_nav(std::uint64_t now_ms, double from_pos, double to_pos, bool enabled);
    void start_hover(std::uint64_t now_ms, double from_t, double to_t, int item_id, bool enabled);
    void start_chart(std::uint64_t now_ms, bool enabled);
    void start_table_highlight(std::uint64_t now_ms, std::size_t row_begin, std::size_t row_end, bool enabled);
    bool any_active(std::uint64_t now_ms) const;
    bool tick(std::uint64_t now_ms);
    void finish_all();
};

}
