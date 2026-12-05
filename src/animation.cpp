#include "animation.hpp"

#include <algorithm>
#include <cmath>

namespace graphium {

double ease_out_cubic(double t) {
    if (!(t > 0.0)) return 0.0;
    if (t >= 1.0) return 1.0;
    const double inv = 1.0 - t;
    return 1.0 - inv * inv * inv;
}

bool system_animations_enabled() {
    BOOL enabled = TRUE;
    if (!SystemParametersInfoW(SPI_GETCLIENTAREAANIMATION, 0, &enabled, 0)) {
        return true;
    }
    return enabled != FALSE;
}

bool animations_effective(bool app_animations_enabled) {
    return app_animations_enabled && system_animations_enabled();
}

COLORREF blend_color(COLORREF from, COLORREF to, double t) {
    const double clamped = !(t > 0.0) ? 0.0 : (t >= 1.0 ? 1.0 : t);
    const auto lerp_channel = [clamped](int a, int b) -> BYTE {
        const double v = static_cast<double>(a) + (static_cast<double>(b) - static_cast<double>(a)) * clamped;
        return static_cast<BYTE>(std::clamp(std::lround(v), 0L, 255L));
    };
    return RGB(
        lerp_channel(GetRValue(from), GetRValue(to)),
        lerp_channel(GetGValue(from), GetGValue(to)),
        lerp_channel(GetBValue(from), GetBValue(to))
    );
}

void Tween::start(std::uint64_t now_ms, double from_value, double to_value, std::uint32_t requested_ms, bool enabled) {
    start_ms = now_ms;
    from = from_value;
    to = to_value;
    duration_ms = enabled ? std::min(requested_ms, max_transition_ms) : 0u;
    active = (duration_ms > 0u) && (from != to);
}

double Tween::progress_at(std::uint64_t now_ms) const {
    if (!active || duration_ms == 0u) return 1.0;
    if (now_ms <= start_ms) return 0.0;
    const std::uint64_t elapsed = now_ms - start_ms;
    if (elapsed >= duration_ms) return 1.0;
    return ease_out_cubic(static_cast<double>(elapsed) / static_cast<double>(duration_ms));
}

double Tween::value_at(std::uint64_t now_ms) const {
    const double progress = progress_at(now_ms);
    if (progress >= 1.0) return to;
    if (progress <= 0.0) return from;
    return std::lerp(from, to, progress);
}

bool Tween::finished(std::uint64_t now_ms) const {
    if (!active || duration_ms == 0u) return true;
    return now_ms >= start_ms && (now_ms - start_ms) >= duration_ms;
}

void AnimationManager::start_nav(std::uint64_t now_ms, double from_pos, double to_pos, bool enabled) {
    nav_indicator.start(now_ms, from_pos, to_pos, nav_transition_ms, enabled);
}

void AnimationManager::start_hover(std::uint64_t now_ms, double from_t, double to_t, int item_id, bool enabled) {
    hover_item = item_id;
    hover_tint.start(now_ms, from_t, to_t, hover_transition_ms, enabled);
}

void AnimationManager::start_chart(std::uint64_t now_ms, bool enabled) {
    chart_reveal.start(now_ms, 0.0, 1.0, chart_transition_ms, enabled);
}

void AnimationManager::start_table_highlight(std::uint64_t now_ms, std::size_t row_begin, std::size_t row_end, bool enabled) {
    highlight_row_begin = row_begin;
    highlight_row_end = row_end;
    if (row_end <= row_begin) {
        table_highlight.start(now_ms, 0.0, 0.0, 0u, false);
        return;
    }
    table_highlight.start(now_ms, 1.0, 0.0, table_highlight_ms, enabled);
}

bool AnimationManager::any_active(std::uint64_t now_ms) const {
    return !nav_indicator.finished(now_ms) ||
           !hover_tint.finished(now_ms) ||
           !chart_reveal.finished(now_ms) ||
           !table_highlight.finished(now_ms);
}

bool AnimationManager::tick(std::uint64_t now_ms) {
    if (nav_indicator.finished(now_ms)) nav_indicator.active = false;
    if (hover_tint.finished(now_ms)) hover_tint.active = false;
    if (chart_reveal.finished(now_ms)) chart_reveal.active = false;
    if (table_highlight.finished(now_ms)) table_highlight.active = false;
    return any_active(now_ms);
}

void AnimationManager::finish_all() {
    nav_indicator.active = false;
    hover_tint.active = false;
    chart_reveal.active = false;
    table_highlight.active = false;
}

}
