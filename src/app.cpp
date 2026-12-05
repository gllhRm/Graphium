#include "plot.hpp"
#include "script.hpp"
#include "equation.hpp"
#include "frequency.hpp"
#include "analysis_extra.hpp"
#include "tutorial.hpp"
#include "presets.hpp"
#include "animation.hpp"

#include <commctrl.h>
#include <commdlg.h>
#include <gdiplus.h>
#include <shellapi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cwchar>
#include <cwctype>
#include <cstdio>
#include <deque>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>

namespace graphium {
namespace {

constexpr COLORREF paper = swiss_paper, rail = swiss_surface;
constexpr COLORREF ink = swiss_ink, muted = swiss_muted;
constexpr COLORREF rule = swiss_rule, accent = swiss_accent;
constexpr COLORREF active_fill = swiss_active_tint;
constexpr wchar_t window_class[] = L"GraphiumDesktop";
constexpr wchar_t dialog_class[] = L"GraphiumEditor";
constexpr wchar_t method_class[] = L"GraphiumMethodPicker";
constexpr wchar_t table_picker_class[] = L"GraphiumTablePicker";
constexpr wchar_t tutorial_browser_class[] = L"GraphiumTutorialBrowser";
constexpr wchar_t tutorial_detail_class[] = L"GraphiumTutorialDetail";
constexpr wchar_t canvas_class[] = L"GraphiumFigure";
enum Pane { Data, Results, Graphs, Layouts };
enum Command {
    new_project = 100, open_project, save, save_as, import_file, example, quit, undo, redo,
    add_table, rename_table, delete_table, add_column, edit_column, delete_column, delete_row,
    exclude_cell, edit_cell, copy_cells, paste_cells, paste_transpose, add_analysis, add_graph, add_layout, edit_item,
    delete_item, export_csv, export_pzfx, export_figure, about, transform_table, edit_transform, execute_script,
    simulate_data, regenerate_data, toggle_comparisons, clean_outliers, duplicate_table, duplicate_family,
    util_transpose, util_sort, util_reverse, util_prune, util_remove_baseline, util_create_series,
    customize_presets, show_tutorials,
    tables_control = 400, records_control, grid_control, cell_control, project_control, panes_control,
    view_data = 500, view_results, view_graphs, view_layouts
};

struct RedrawGuard {
    HWND target = nullptr;
    explicit RedrawGuard(HWND hwnd) : target(hwnd) {
        if (target) SendMessageW(target, WM_SETREDRAW, FALSE, 0);
    }
    ~RedrawGuard() {
        if (target) {
            SendMessageW(target, WM_SETREDRAW, TRUE, 0);
            InvalidateRect(target, nullptr, TRUE);
        }
    }
    RedrawGuard(const RedrawGuard&) = delete;
    RedrawGuard& operator=(const RedrawGuard&) = delete;
};

struct DcGuard {
    HWND target = nullptr;
    HDC dc = nullptr;
    explicit DcGuard(HWND hwnd) : target(hwnd), dc(hwnd ? GetDC(hwnd) : nullptr) {}
    ~DcGuard() {
        if (target && dc) ReleaseDC(target, dc);
    }
    operator HDC() const { return dc; }
    DcGuard(const DcGuard&) = delete;
    DcGuard& operator=(const DcGuard&) = delete;
};

struct ClipboardGuard {
    bool open = false;
    explicit ClipboardGuard(HWND owner) : open(OpenClipboard(owner) != FALSE) {}
    ~ClipboardGuard() {
        if (open) CloseClipboard();
    }
    ClipboardGuard(const ClipboardGuard&) = delete;
    ClipboardGuard& operator=(const ClipboardGuard&) = delete;
};

std::wstring read_window_text(HWND window) {
    const int length = GetWindowTextLengthW(window);
    std::wstring text(length + 1, L'\0');
    const auto written = GetWindowTextW(window, text.data(), length + 1);
    text.resize(written);
    return text;
}

void error(HWND owner, std::string_view text) {
    MessageBoxW(owner, wide(text).c_str(), L"Graphium", MB_OK | MB_ICONERROR);
}

HWND control(HWND parent, const wchar_t* kind, const wchar_t* text, DWORD style, int id, HFONT font,
             DWORD ex = 0) {
    const auto instance = GetModuleHandleW(nullptr);
    const auto menu = reinterpret_cast<HMENU>(static_cast<INT_PTR>(id));
    auto hwnd = CreateWindowExW(ex, kind, text, style | WS_CHILD, 0, 0, 0, 0, parent, menu, instance, nullptr);
    SendMessageW(hwnd, WM_SETFONT, reinterpret_cast<WPARAM>(font), TRUE);
    return hwnd;
}

void fill(HDC dc, RECT bounds, COLORREF color) {
    const auto previous = SetDCBrushColor(dc, color);
    FillRect(dc, &bounds, static_cast<HBRUSH>(GetStockObject(DC_BRUSH)));
    SetDCBrushColor(dc, previous);
}

void outline(HDC dc, RECT bounds, COLORREF color) {
    const auto previous = SetDCBrushColor(dc, color);
    FrameRect(dc, &bounds, static_cast<HBRUSH>(GetStockObject(DC_BRUSH)));
    SetDCBrushColor(dc, previous);
}

void fill_rounded(HDC dc, RECT bounds, COLORREF bg_color, COLORREF border_color, int radius = 6) {
    fill(dc, bounds, paper);
    const auto w = static_cast<float>(bounds.right - bounds.left - 1);
    const auto h = static_cast<float>(bounds.bottom - bounds.top - 1);
    if (w < 4.f || h < 4.f) {
        fill(dc, bounds, bg_color);
        outline(dc, bounds, border_color);
        return;
    }
    const auto d = static_cast<float>(radius * 2);
    const auto x = static_cast<float>(bounds.left);
    const auto y = static_cast<float>(bounds.top);
    Gdiplus::Graphics graphics(dc);
    graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    Gdiplus::GraphicsPath path;
    path.AddArc(x, y, d, d, 180.f, 90.f);
    path.AddArc(x + w - d, y, d, d, 270.f, 90.f);
    path.AddArc(x + w - d, y + h - d, d, d, 0.f, 90.f);
    path.AddArc(x, y + h - d, d, d, 90.f, 90.f);
    path.CloseFigure();
    Gdiplus::SolidBrush brush(Gdiplus::Color(255, GetRValue(bg_color), GetGValue(bg_color), GetBValue(bg_color)));
    Gdiplus::Pen pen(Gdiplus::Color(255, GetRValue(border_color), GetGValue(border_color), GetBValue(border_color)), 1.f);
    graphics.FillPath(&brush, &path);
    graphics.DrawPath(&pen, &path);
}

void enable_rounded_window(HWND hwnd) {
    if (const auto dwm = LoadLibraryW(L"dwmapi.dll")) {
        using Fn = HRESULT(WINAPI*)(HWND, DWORD, const void*, DWORD);
        if (const auto set_attr = reinterpret_cast<Fn>(reinterpret_cast<void*>(GetProcAddress(dwm, "DwmSetWindowAttribute")))) {
            const DWORD pref = 2; // DWMWCP_ROUND
            set_attr(hwnd, 33, &pref, sizeof(pref)); // DWMWA_WINDOW_CORNER_PREFERENCE
        }
        FreeLibrary(dwm);
    }
}

void draw_label(HDC dc, RECT bounds, std::wstring_view label, HFONT font, COLORREF color, unsigned format) {
    const auto previous_font = SelectObject(dc, font);
    const auto previous_color = SetTextColor(dc, color);
    const auto previous_mode = SetBkMode(dc, TRANSPARENT);
    DrawTextW(dc, label.data(), static_cast<int>(label.size()), &bounds,
              DT_SINGLELINE | DT_VCENTER | DT_END_ELLIPSIS | DT_NOPREFIX | format);
    SetBkMode(dc, previous_mode);
    SetTextColor(dc, previous_color);
    SelectObject(dc, previous_font);
}

void draw_action(const DRAWITEMSTRUCT& item, HFONT font, bool primary, int radius = 6) {
    auto bounds = item.rcItem;
    const bool enabled = !(item.itemState & ODS_DISABLED);
    const bool pressed = item.itemState & ODS_SELECTED;
    fill_rounded(item.hDC, bounds, !enabled ? rail : primary ? accent : pressed ? active_fill : paper,
                 enabled && (primary || pressed) ? accent : rule, radius);
    draw_label(item.hDC, bounds, read_window_text(item.hwndItem), font,
               enabled && primary ? paper : enabled ? ink : muted, DT_CENTER);
    if (item.itemState & ODS_FOCUS) {
        InflateRect(&bounds, -4, -4);
        DrawFocusRect(item.hDC, &bounds);
    }
}

void listbox_options(HWND hwnd, const std::vector<std::wstring>& rows) {
    SendMessageW(hwnd, LB_RESETCONTENT, 0, 0);
    for (const auto& row : rows) SendMessageW(hwnd, LB_ADDSTRING, 0, reinterpret_cast<LPARAM>(row.c_str()));
}

std::filesystem::path choose_file(HWND parent, bool save_file, const wchar_t* filter, const wchar_t* extension) {
    std::array<wchar_t, 32768> name{};
    OPENFILENAMEW picker{};
    picker.lStructSize = sizeof(picker);
    picker.hwndOwner = parent;
    picker.lpstrFilter = filter;
    picker.lpstrFile = name.data();
    picker.nMaxFile = static_cast<DWORD>(name.size());
    picker.lpstrDefExt = extension;
    picker.Flags = OFN_EXPLORER | OFN_NOCHANGEDIR | OFN_PATHMUSTEXIST |
                   (save_file ? OFN_OVERWRITEPROMPT : OFN_FILEMUSTEXIST);
    return (save_file ? GetSaveFileNameW(&picker) : GetOpenFileNameW(&picker)) ?
        std::filesystem::path(name.data()) : std::filesystem::path();
}

std::wstring extension(const std::filesystem::path& path) {
    auto suffix = path.extension().wstring();
    std::transform(suffix.begin(), suffix.end(), suffix.begin(), ::towlower);
    return suffix;
}

template<class KeyHandler>
void run_modal(HWND owner, HWND window, HWND initial_focus, const KeyHandler& handle_key) {
    const auto previous_focus = GetFocus();
    EnableWindow(owner, FALSE);
    ShowWindow(window, SW_SHOW);
    if (initial_focus) SetFocus(initial_focus);
    MSG message{};
    while (IsWindow(window)) {
        const auto status = GetMessageW(&message, nullptr, 0, 0);
        if (status <= 0) {
            if (!status) PostQuitMessage(static_cast<int>(message.wParam));
            break;
        }
        if (!handle_key(message) && !IsDialogMessageW(window, &message)) {
            TranslateMessage(&message);
            DispatchMessageW(&message);
        }
    }
    if (IsWindow(window)) DestroyWindow(window);
    EnableWindow(owner, TRUE);
    SetActiveWindow(owner);
    if (IsChild(owner, previous_focus)) SetFocus(previous_focus);
}

std::wstring format_steps_text(const TutorialEntry& entry) {
    std::wstring out;
    for (std::size_t i = 0; i < entry.steps.size(); ++i) {
        if (i > 0) out += L"\r\n";
        out += std::to_wstring(i + 1) + L". " + entry.steps[i];
    }
    return out;
}

struct TutorialDetail {
    HFONT font = nullptr, bold = nullptr;
    const TutorialEntry& entry;
    bool allow_test = true;
    bool load_and_test = false;
    HWND group_lbl = nullptr, title_lbl = nullptr, formula_lbl = nullptr;
    HBRUSH card_brush = nullptr;
};

LRESULT CALLBACK tutorial_detail_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l) {
    if (event == WM_NCCREATE) {
        const auto create = reinterpret_cast<CREATESTRUCTW*>(l);
        SetWindowLongPtrW(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(create->lpCreateParams));
        enable_rounded_window(hwnd);
    }
    auto* detail = reinterpret_cast<TutorialDetail*>(GetWindowLongPtrW(hwnd, GWLP_USERDATA));
    if (!detail) return DefWindowProcW(hwnd, event, w, l);
    if (event == WM_CREATE) {
        detail->card_brush = CreateSolidBrush(rail);
        detail->group_lbl = control(hwnd, L"STATIC", detail->entry.group.c_str(), WS_VISIBLE | SS_LEFT, 0, detail->bold);
        MoveWindow(detail->group_lbl, 24, 18, 532, 22, TRUE);
        detail->title_lbl = control(hwnd, L"STATIC", detail->entry.title.c_str(), WS_VISIBLE | SS_LEFT, 0, detail->bold);
        MoveWindow(detail->title_lbl, 24, 42, 532, 26, TRUE);
        const auto summary = control(hwnd, L"STATIC", detail->entry.summary.c_str(), WS_VISIBLE | SS_LEFT, 0, detail->font);
        MoveWindow(summary, 24, 74, 532, 76, TRUE);
        const auto fhead = control(hwnd, L"STATIC", L"Fórmula / Regra", WS_VISIBLE | SS_LEFT, 0, detail->bold);
        MoveWindow(fhead, 24, 156, 532, 20, TRUE);
        detail->formula_lbl = control(hwnd, L"STATIC", detail->entry.formula.c_str(), WS_VISIBLE | SS_LEFT, 0, detail->font);
        MoveWindow(detail->formula_lbl, 34, 184, 512, 40, TRUE);
        const auto shead = control(hwnd, L"STATIC", L"Passo a passo no Graphium", WS_VISIBLE | SS_LEFT, 0, detail->bold);
        MoveWindow(shead, 24, 238, 532, 20, TRUE);
        const auto steps = control(hwnd, L"STATIC", format_steps_text(detail->entry).c_str(), WS_VISIBLE | SS_LEFT, 0, detail->font);
        MoveWindow(steps, 24, 262, 532, 86, TRUE);
        const auto cancel = control(hwnd, L"BUTTON", L"Voltar", WS_VISIBLE | WS_TABSTOP | BS_OWNERDRAW, IDCANCEL, detail->font);
        MoveWindow(cancel, detail->allow_test ? 276 : 464, 360, 92, 32, TRUE);
        if (detail->allow_test) {
            const auto test_btn = control(hwnd, L"BUTTON", L"Carregar exemplo e testar", WS_VISIBLE | WS_TABSTOP | BS_OWNERDRAW, IDOK, detail->bold);
            MoveWindow(test_btn, 376, 360, 180, 32, TRUE);
        }
        return 0;
    }
    if (event == WM_PAINT) {
        PAINTSTRUCT ps{};
        const auto dc = BeginPaint(hwnd, &ps);
        RECT rc{};
        GetClientRect(hwnd, &rc);
        fill(dc, rc, paper);
        fill_rounded(dc, {24, 178, 556, 230}, rail, rule, 6);
        EndPaint(hwnd, &ps);
        return 0;
    }
    if (event == WM_CTLCOLORSTATIC) {
        const auto dc = reinterpret_cast<HDC>(w);
        const auto child = reinterpret_cast<HWND>(l);
        if (child == detail->formula_lbl) {
            SetTextColor(dc, accent);
            SetBkColor(dc, rail);
            return reinterpret_cast<LRESULT>(detail->card_brush);
        }
        SetTextColor(dc, child == detail->group_lbl ? accent : ink);
        SetBkColor(dc, paper);
        return reinterpret_cast<LRESULT>(GetStockObject(WHITE_BRUSH));
    }
    if (event == WM_DRAWITEM) {
        const auto& item = *reinterpret_cast<DRAWITEMSTRUCT*>(l);
        draw_action(item, item.CtlID == IDOK ? detail->bold : detail->font, item.CtlID == IDOK);
        return TRUE;
    }
    if (event == WM_COMMAND && (LOWORD(w) == IDOK || LOWORD(w) == IDCANCEL)) {
        if (LOWORD(w) == IDOK) detail->load_and_test = true;
        DestroyWindow(hwnd);
        return 0;
    }
    if (event == WM_DESTROY) {
        if (detail->card_brush) { DeleteObject(detail->card_brush); detail->card_brush = nullptr; }
    }
    return DefWindowProcW(hwnd, event, w, l);
}

bool show_tutorial_detail(HWND owner, HFONT font, HFONT bold, const TutorialEntry& entry, bool allow_test = true) {
    TutorialDetail detail{font, bold ? bold : font, entry, allow_test};
    RECT ref{};
    GetWindowRect(owner, &ref);
    constexpr int width = 596, height = 442;
    const auto hwnd = CreateWindowExW(WS_EX_DLGMODALFRAME | WS_EX_CONTROLPARENT, tutorial_detail_class,
        (L"Guia · " + entry.title).c_str(), WS_POPUP | WS_CAPTION | WS_SYSMENU,
        (ref.left + ref.right - width) / 2, (ref.top + ref.bottom - height) / 2,
        width, height, owner, nullptr, GetModuleHandleW(nullptr), &detail);
    if (!hwnd) throw std::runtime_error("Não foi possível abrir o guia contextual.");
    run_modal(owner, hwnd, GetDlgItem(hwnd, allow_test ? IDOK : IDCANCEL), [&](MSG& message) {
        if (message.message != WM_KEYDOWN || (message.wParam != VK_RETURN && message.wParam != VK_ESCAPE)) return false;
        SendMessageW(hwnd, WM_COMMAND, (message.wParam == VK_RETURN && allow_test) ? IDOK : IDCANCEL, 0);
        return true;
    });
    return detail.load_and_test;
}

struct TutorialBrowser {
    HFONT font = nullptr, bold = nullptr;
    HWND cat_combo = nullptr, search = nullptr, list = nullptr, empty = nullptr;
    HWND group_lbl = nullptr, title_lbl = nullptr, summary_lbl = nullptr, formula_lbl = nullptr, steps_lbl = nullptr;
    HWND load_btn = nullptr, test_btn = nullptr;
    HBRUSH card_brush = nullptr;
    std::vector<const TutorialEntry*> matches;
    const TutorialEntry* selected = nullptr;
    bool test_now = false;
};

void update_tutorial_browser_detail(TutorialBrowser& b) {
    const auto sel = SendMessageW(b.list, LB_GETCURSEL, 0, 0);
    const TutorialEntry* entry = (sel >= 0 && static_cast<std::size_t>(sel) < b.matches.size()) ? b.matches[sel] : nullptr;
    if (entry) {
        SetWindowTextW(b.group_lbl, entry->group.c_str());
        SetWindowTextW(b.title_lbl, entry->title.c_str());
        SetWindowTextW(b.summary_lbl, entry->summary.c_str());
        SetWindowTextW(b.formula_lbl, entry->formula.c_str());
        SetWindowTextW(b.steps_lbl, format_steps_text(*entry).c_str());
    } else {
        SetWindowTextW(b.group_lbl, L"");
        SetWindowTextW(b.title_lbl, L"Nenhum guia selecionado");
        SetWindowTextW(b.summary_lbl, L"Ajuste o filtro de categoria ou o termo de busca.");
        SetWindowTextW(b.formula_lbl, L"");
        SetWindowTextW(b.steps_lbl, L"");
    }
    EnableWindow(b.load_btn, entry != nullptr);
    EnableWindow(b.test_btn, entry != nullptr);
}

void filter_tutorial_browser(TutorialBrowser& b) {
    const auto cat_idx = SendMessageW(b.cat_combo, CB_GETCURSEL, 0, 0);
    const auto query = trim(read_window_text(b.search));
    b.matches.clear();
    std::vector<std::wstring> labels;
    for (const auto& entry : all_tutorials()) {
        if (cat_idx > 0 && static_cast<std::uint32_t>(entry.category) != static_cast<std::uint32_t>(cat_idx - 1)) continue;
        const auto match_str = [&](const std::wstring& hay) {
            return FindNLSStringEx(LOCALE_NAME_USER_DEFAULT, FIND_FROMSTART | NORM_IGNORECASE | NORM_IGNORENONSPACE,
                                   hay.c_str(), -1, query.c_str(), -1, nullptr, nullptr, nullptr, 0) >= 0;
        };
        if (!query.empty() && !match_str(entry.title) && !match_str(entry.group) && !match_str(entry.summary)) continue;
        b.matches.push_back(&entry);
        labels.push_back(entry.title);
    }
    listbox_options(b.list, labels);
    if (!labels.empty()) SendMessageW(b.list, LB_SETCURSEL, 0, 0);
    ShowWindow(b.empty, labels.empty() ? SW_SHOW : SW_HIDE);
    update_tutorial_browser_detail(b);
}

LRESULT CALLBACK tutorial_browser_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l) {
    constexpr int cat_id = 830, search_id = 831, list_id = 832, load_id = 833, test_id = 834;
    if (event == WM_NCCREATE) {
        const auto create = reinterpret_cast<CREATESTRUCTW*>(l);
        SetWindowLongPtrW(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(create->lpCreateParams));
        enable_rounded_window(hwnd);
    }
    auto* b = reinterpret_cast<TutorialBrowser*>(GetWindowLongPtrW(hwnd, GWLP_USERDATA));
    if (!b) return DefWindowProcW(hwnd, event, w, l);
    if (event == WM_CREATE) {
        b->card_brush = CreateSolidBrush(rail);
        const auto add = [&](const wchar_t* kind, const wchar_t* text, DWORD flags, int id, int x, int y, int w0, int h0, HFONT f) {
            const auto child = control(hwnd, kind, text, flags | WS_VISIBLE, id, f);
            MoveWindow(child, x, y, w0, h0, TRUE);
            return child;
        };
        add(L"STATIC", L"Categoria", SS_LEFT, 0, 20, 14, 300, 20, b->bold);
        b->cat_combo = add(L"COMBOBOX", L"", WS_TABSTOP | CBS_DROPDOWNLIST | WS_VSCROLL, cat_id, 20, 36, 300, 220, b->font);
        const std::array cats{L"Todas as categorias", L"Análises estatísticas", L"Ajuste de curvas",
            L"Gráficos", L"Transformações", L"Utilitários de dados", L"Tipos de tabela", L"Painéis de gráficos"};
        for (const auto* c : cats) SendMessageW(b->cat_combo, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(c));
        SendMessageW(b->cat_combo, CB_SETCURSEL, 0, 0);
        add(L"STATIC", L"Buscar guia", SS_LEFT, 0, 20, 70, 300, 20, b->bold);
        b->search = add(L"EDIT", L"", WS_BORDER | WS_TABSTOP | ES_AUTOHSCROLL, search_id, 20, 92, 300, 28, b->font);
        SendMessageW(b->search, EM_SETMARGINS, EC_LEFTMARGIN | EC_RIGHTMARGIN, MAKELPARAM(7, 7));
        b->list = add(L"LISTBOX", L"", WS_BORDER | WS_TABSTOP | WS_VSCROLL | LBS_NOTIFY | LBS_NOINTEGRALHEIGHT,
                      list_id, 20, 128, 300, 330, b->font);
        b->empty = add(L"STATIC", L"Nenhum guia encontrado.", SS_LEFT, 0, 30, 140, 280, 24, b->font);

        b->group_lbl = add(L"STATIC", L"", SS_LEFT, 0, 340, 18, 496, 20, b->bold);
        b->title_lbl = add(L"STATIC", L"", SS_LEFT, 0, 340, 42, 496, 28, b->bold);
        b->summary_lbl = add(L"STATIC", L"", SS_LEFT, 0, 340, 76, 496, 84, b->font);
        add(L"STATIC", L"Fórmula / Regra", SS_LEFT, 0, 340, 168, 496, 20, b->bold);
        b->formula_lbl = add(L"STATIC", L"", SS_LEFT, 0, 350, 198, 476, 44, b->font);
        add(L"STATIC", L"Passo a passo no Graphium", SS_LEFT, 0, 340, 260, 496, 20, b->bold);
        b->steps_lbl = add(L"STATIC", L"", SS_LEFT, 0, 340, 284, 496, 174, b->font);

        add(L"BUTTON", L"Fechar", WS_TABSTOP | BS_OWNERDRAW, IDCANCEL, 386, 474, 92, 32, b->font);
        b->load_btn = add(L"BUTTON", L"Carregar dados de exemplo", WS_TABSTOP | BS_OWNERDRAW, load_id, 488, 474, 198, 32, b->font);
        b->test_btn = add(L"BUTTON", L"Testar agora", WS_TABSTOP | BS_OWNERDRAW, test_id, 696, 474, 140, 32, b->bold);
        filter_tutorial_browser(*b);
        return 0;
    }
    if (event == WM_PAINT) {
        PAINTSTRUCT ps{};
        const auto dc = BeginPaint(hwnd, &ps);
        RECT rc{};
        GetClientRect(hwnd, &rc);
        fill(dc, rc, paper);
        fill_rounded(dc, {340, 192, 836, 248}, rail, rule, 6);
        EndPaint(hwnd, &ps);
        return 0;
    }
    if (event == WM_CTLCOLORSTATIC) {
        const auto dc = reinterpret_cast<HDC>(w);
        const auto child = reinterpret_cast<HWND>(l);
        if (child == b->formula_lbl) {
            SetTextColor(dc, accent);
            SetBkColor(dc, rail);
            return reinterpret_cast<LRESULT>(b->card_brush);
        }
        SetTextColor(dc, child == b->group_lbl ? accent : ink);
        SetBkColor(dc, paper);
        return reinterpret_cast<LRESULT>(GetStockObject(WHITE_BRUSH));
    }
    if (event == WM_DRAWITEM) {
        const auto& item = *reinterpret_cast<DRAWITEMSTRUCT*>(l);
        draw_action(item, item.CtlID == test_id ? b->bold : b->font, item.CtlID == test_id);
        return TRUE;
    }
    if (event == WM_COMMAND) {
        if ((LOWORD(w) == cat_id && HIWORD(w) == CBN_SELCHANGE) ||
            (LOWORD(w) == search_id && HIWORD(w) == EN_CHANGE)) {
            filter_tutorial_browser(*b);
            return 0;
        }
        if (LOWORD(w) == list_id && HIWORD(w) == LBN_SELCHANGE) {
            update_tutorial_browser_detail(*b);
            return 0;
        }
        if (LOWORD(w) == load_id || LOWORD(w) == test_id || (LOWORD(w) == list_id && HIWORD(w) == LBN_DBLCLK)) {
            const auto sel = SendMessageW(b->list, LB_GETCURSEL, 0, 0);
            if (sel >= 0 && static_cast<std::size_t>(sel) < b->matches.size()) {
                b->selected = b->matches[sel];
                b->test_now = (LOWORD(w) != load_id);
                DestroyWindow(hwnd);
            }
            return 0;
        }
        if (LOWORD(w) == IDCANCEL) {
            DestroyWindow(hwnd);
            return 0;
        }
    }
    if (event == WM_DESTROY) {
        if (b->card_brush) { DeleteObject(b->card_brush); b->card_brush = nullptr; }
    }
    return DefWindowProcW(hwnd, event, w, l);
}

std::optional<std::pair<const TutorialEntry*, bool>> open_tutorial_browser(HWND owner, HFONT font, HFONT bold) {
    TutorialBrowser browser{font, bold ? bold : font};
    RECT ref{};
    GetWindowRect(owner, &ref);
    constexpr int width = 872, height = 560;
    const auto hwnd = CreateWindowExW(WS_EX_DLGMODALFRAME | WS_EX_CONTROLPARENT, tutorial_browser_class,
        L"Guias interativos do Graphium", WS_POPUP | WS_CAPTION | WS_SYSMENU,
        (ref.left + ref.right - width) / 2, (ref.top + ref.bottom - height) / 2,
        width, height, owner, nullptr, GetModuleHandleW(nullptr), &browser);
    if (!hwnd) throw std::runtime_error("Não foi possível abrir os guias interativos.");
    run_modal(owner, hwnd, browser.search, [&](MSG& message) {
        if (message.message != WM_KEYDOWN) return false;
        if (message.wParam == VK_DOWN && message.hwnd == browser.search && !browser.matches.empty()) {
            SetFocus(browser.list);
            return true;
        }
        if (message.wParam != VK_RETURN && message.wParam != VK_ESCAPE) return false;
        SendMessageW(hwnd, WM_COMMAND, message.wParam == VK_RETURN ? 834 : IDCANCEL, 0);
        return true;
    });
    if (!browser.selected) return std::nullopt;
    return std::pair{browser.selected, browser.test_now};
}

struct Field {
    std::wstring label, value;
    std::vector<std::wstring> options;
    int lines = 1;
};

using TutorialResolver = std::function<std::optional<std::pair<TutorialCategory, std::uint32_t>>(const std::vector<HWND>&)>;

struct Form {
    const std::vector<Field>& fields;
    HFONT font;
    HFONT bold = nullptr;
    std::vector<HWND> inputs;
    std::optional<std::vector<std::wstring>> values;
    std::optional<std::size_t> table_format;
    HWND preview{}, description{}, guide_button{};
    TutorialResolver tutorial_resolver{};
    const TutorialEntry* requested_tutorial = nullptr;
};

void report_row(HWND list, int index, const std::vector<std::wstring>& data);

const TutorialEntry* resolve_form_tutorial(const Form& form) {
    if (!form.tutorial_resolver) return nullptr;
    const auto target = form.tutorial_resolver(form.inputs);
    if (!target) return nullptr;
    return find_tutorial(target->first, target->second);
}

void update_table_preview(Form& form) {
    struct Example {
        const wchar_t* description;
        TextRows rows;
    };
    static const std::array<Example, 8> examples{{
        {L"Relacione cada resposta Y a um valor X, como tempo ou concentração.", {{L"0", L"2,1", L"3,2"}, {L"5", L"3,0", L"4,7"}}},
        {L"Compare amostras em colunas. Cada coluna representa um grupo.", {{L"12", L"16"}, {L"14", L"19"}}},
        {L"Organize dois fatores em linhas e grupos de colunas, com espaço para réplicas.", {{L"Antes", L"5", L"6", L"7", L"8"}, {L"Depois", L"6", L"8", L"11", L"12"}}},
        {L"Registre contagens de combinações entre duas variáveis categóricas.", {{L"Sucesso", L"18", L"24"}, {L"Falha", L"7", L"4"}}},
        {L"Registre o tempo até o evento. Use 1 para evento e 0 para censura.", {{L"4", L"1", L""}, {L"7", L"", L"0"}}},
        {L"Informe a contribuição de cada categoria para um total.", {{L"Fração 1", L"30"}, {L"Fração 2", L"70"}}},
        {L"Registre uma observação por linha e uma variável por coluna.", {{L"8,4", L"21", L"4"}, {L"9,1", L"23", L"6"}}},
        {L"Separe unidades experimentais em subcolunas e suas medições em linhas.", {{L"Medição 1", L"5,1", L"6,2", L"7,1", L"8,3"}, {L"Medição 2", L"5,4", L"6,0", L"7,4", L"8,1"}}}
    }};
    const auto selected = SendMessageW(form.inputs[*form.table_format], CB_GETCURSEL, 0, 0);
    if (selected < 0 || static_cast<std::size_t>(selected) >= examples.size()) return;
    const auto& example = examples[selected];
    const auto schema = new_table(L"", static_cast<TableKind>(selected));
    SetWindowTextW(form.description, example.description);
    ListView_DeleteAllItems(form.preview);
    while (ListView_DeleteColumn(form.preview, 0)) {}
    RECT bounds{};
    GetClientRect(form.preview, &bounds);
    const auto width = static_cast<int>(bounds.right - bounds.left);
    const auto count = static_cast<int>(schema.columns.size());
    for (std::size_t i = 0; i < schema.columns.size(); ++i) {
        LVCOLUMNW column{};
        column.mask = LVCF_TEXT | LVCF_WIDTH;
        column.pszText = const_cast<wchar_t*>(schema.columns[i].name.c_str());
        column.cx = width / count + (static_cast<int>(i) < width % count);
        ListView_InsertColumn(form.preview, static_cast<int>(i), &column);
    }
    for (std::size_t i = 0; i < example.rows.size(); ++i) report_row(form.preview, static_cast<int>(i), example.rows[i]);
}

int extra_field_height(const Field& field) { return (field.lines - 1) * 20; }

LRESULT CALLBACK form_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l) {
    constexpr int guide_id = 840;
    if (event == WM_NCCREATE) {
        const auto create = reinterpret_cast<CREATESTRUCTW*>(l);
        SetWindowLongPtrW(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(create->lpCreateParams));
        enable_rounded_window(hwnd);
    }
    auto* form = reinterpret_cast<Form*>(GetWindowLongPtrW(hwnd, GWLP_USERDATA));
    if (event == WM_CREATE && form) {
        int y = 21;
        for (std::size_t i = 0; i < form->fields.size(); ++i) {
            const auto& field = form->fields[i];
            const auto label = control(hwnd, L"STATIC", field.label.c_str(), WS_VISIBLE | SS_LEFT, 0, form->font);
            MoveWindow(label, 19, y + 3, 135, 29, TRUE);
            HWND input;
            if (field.options.empty()) {
                const DWORD edit_style = field.lines > 1 ?
                    ES_MULTILINE | ES_WANTRETURN | ES_AUTOVSCROLL | WS_VSCROLL : ES_AUTOHSCROLL;
                input = control(hwnd, L"EDIT", field.value.c_str(), WS_VISIBLE | WS_TABSTOP | edit_style,
                                800 + static_cast<int>(i), form->font, WS_EX_CLIENTEDGE);
            } else {
                input = control(hwnd, L"COMBOBOX", L"", WS_VISIBLE | WS_TABSTOP | CBS_DROPDOWNLIST | WS_VSCROLL,
                                800 + static_cast<int>(i), form->font);
                int selected = 0;
                for (std::size_t j = 0; j < field.options.size(); ++j) {
                    SendMessageW(input, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(field.options[j].c_str()));
                    if (field.options[j] == field.value) selected = static_cast<int>(j);
                }
                SendMessageW(input, CB_SETCURSEL, selected, 0);
            }
            MoveWindow(input, 160, y, 310, field.options.empty() ? 27 + extra_field_height(field) : 210, TRUE);
            form->inputs.push_back(input);
            y += 39 + extra_field_height(field);
        }
        if (form->table_format) {
            const auto label = control(hwnd, L"STATIC", L"Prévia do formato · dados de exemplo", WS_VISIBLE, 0, form->font);
            MoveWindow(label, 19, y + 2, 451, 19, TRUE);
            form->description = control(hwnd, L"STATIC", L"", WS_VISIBLE | SS_LEFT, 0, form->font);
            MoveWindow(form->description, 19, y + 24, 451, 38, TRUE);
            form->preview = control(hwnd, WC_LISTVIEWW, L"", WS_VISIBLE | LVS_REPORT | LVS_NOSORTHEADER, 0,
                                    form->font, WS_EX_CLIENTEDGE);
            MoveWindow(form->preview, 19, y + 64, 451, 70, TRUE);
            ListView_SetExtendedListViewStyle(form->preview, LVS_EX_GRIDLINES | LVS_EX_DOUBLEBUFFER);
            update_table_preview(*form);
            y += 143;
        }
        y += 6;
        if (form->tutorial_resolver) {
            form->guide_button = control(hwnd, L"BUTTON", L"? Guia", WS_VISIBLE | WS_TABSTOP | BS_OWNERDRAW,
                                         guide_id, form->font);
            MoveWindow(form->guide_button, 19, y, 86, 30, TRUE);
            EnableWindow(form->guide_button, resolve_form_tutorial(*form) != nullptr);
        }
        const auto cancel = control(hwnd, L"BUTTON", L"Cancelar", WS_VISIBLE | WS_TABSTOP | BS_OWNERDRAW,
                                    IDCANCEL, form->font);
        const auto accept = control(hwnd, L"BUTTON", L"Aplicar", WS_VISIBLE | WS_TABSTOP | BS_OWNERDRAW,
                                    IDOK, form->font);
        MoveWindow(cancel, 268, y, 94, 30, TRUE);
        MoveWindow(accept, 374, y, 96, 30, TRUE);
        return 0;
    }
    if (event == WM_DRAWITEM && form) {
        const auto& item = *reinterpret_cast<DRAWITEMSTRUCT*>(l);
        draw_action(item, form->font, item.CtlID == IDOK);
        return TRUE;
    }
    if (event == WM_CTLCOLORSTATIC) {
        const auto dc = reinterpret_cast<HDC>(w);
        SetTextColor(dc, ink);
        SetBkColor(dc, paper);
        return reinterpret_cast<LRESULT>(GetStockObject(WHITE_BRUSH));
    }
    if (event == WM_COMMAND && form && HIWORD(w) == CBN_SELCHANGE) {
        if (form->preview && form->table_format && reinterpret_cast<HWND>(l) == form->inputs[*form->table_format]) {
            update_table_preview(*form);
        }
        if (form->guide_button && form->tutorial_resolver) {
            EnableWindow(form->guide_button, resolve_form_tutorial(*form) != nullptr);
        }
        return 0;
    }
    if (event == WM_COMMAND && form && LOWORD(w) == guide_id) {
        if (const auto* entry = resolve_form_tutorial(*form)) {
            if (show_tutorial_detail(hwnd, form->font, form->bold ? form->bold : form->font, *entry, true)) {
                form->requested_tutorial = entry;
                form->values.reset();
                DestroyWindow(hwnd);
            }
        }
        return 0;
    }
    if (event == WM_COMMAND && form && (LOWORD(w) == IDOK || LOWORD(w) == IDCANCEL)) {
        if (LOWORD(w) == IDOK) {
            std::vector<std::wstring> results;
            for (auto input : form->inputs) results.push_back(trim(read_window_text(input)));
            form->values = std::move(results);
        }
        DestroyWindow(hwnd);
        return 0;
    }
    return DefWindowProcW(hwnd, event, w, l);
}

std::optional<std::vector<std::wstring>> form(HWND owner, HFONT font, const wchar_t* title,
                                               const std::vector<Field>& fields,
                                               std::optional<std::size_t> table_format = {},
                                               HFONT bold = nullptr,
                                               TutorialResolver tutorial_resolver = {},
                                               const TutorialEntry** requested_tutorial = nullptr) {
    Form context{fields, font, bold};
    context.table_format = table_format;
    context.tutorial_resolver = std::move(tutorial_resolver);
    RECT ref{};
    GetWindowRect(owner, &ref);
    int height = 109;
    if (table_format) height += 143;
    for (const auto& field : fields) height += 39 + extra_field_height(field);
    const auto hwnd = CreateWindowExW(WS_EX_DLGMODALFRAME | WS_EX_CONTROLPARENT, dialog_class, title,
        WS_POPUP | WS_CAPTION | WS_SYSMENU, (ref.left + ref.right - 510) / 2, (ref.top + ref.bottom - height) / 2,
        510, height, owner, nullptr, GetModuleHandleW(nullptr), &context);
    if (!hwnd) throw std::runtime_error("Não foi possível abrir a caixa de diálogo.");
    run_modal(owner, hwnd, context.inputs.empty() ? nullptr : context.inputs.front(), [&](MSG& message) {
        if (message.message != WM_KEYDOWN || (message.wParam != VK_RETURN && message.wParam != VK_ESCAPE)) return false;
        if (message.wParam == VK_RETURN) {
            const auto input = std::find(context.inputs.begin(), context.inputs.end(), message.hwnd);
            if (input != context.inputs.end() && fields[input - context.inputs.begin()].lines > 1) {
                TranslateMessage(&message);
                DispatchMessageW(&message);
                return true;
            }
        }
        SendMessageW(hwnd, WM_COMMAND, message.wParam == VK_RETURN ? IDOK : IDCANCEL, 0);
        return true;
    });
    if (requested_tutorial) *requested_tutorial = context.requested_tutorial;
    return context.values;
}

struct MethodPicker {
    HFONT font;
    HFONT bold = nullptr;
    const std::vector<Method>& methods;
    std::vector<std::wstring> labels;
    std::vector<std::size_t> matches;
    HWND query{}, list{}, empty{}, guide_button{};
    std::optional<Method> selected;
    const TutorialEntry* requested_tutorial = nullptr;
};

const TutorialEntry* current_method_tutorial(const MethodPicker& picker) {
    const auto sel = SendMessageW(picker.list, LB_GETCURSEL, 0, 0);
    if (sel < 0 || static_cast<std::size_t>(sel) >= picker.matches.size()) return nullptr;
    const Method m = picker.methods[picker.matches[sel]];
    return find_tutorial(is_fit(m) ? TutorialCategory::curve_fit : TutorialCategory::analysis,
                         static_cast<std::uint32_t>(m));
}

void filter_methods(HWND window, MethodPicker& picker) {
    const auto search = trim(read_window_text(picker.query));
    std::vector<std::wstring> found;
    picker.matches.clear();
    for (std::size_t i = 0; i < picker.labels.size(); ++i) {
        const auto& label = picker.labels[i];
        if (!search.empty() && FindNLSStringEx(LOCALE_NAME_USER_DEFAULT, FIND_FROMSTART | NORM_IGNORECASE | NORM_IGNORENONSPACE,
                label.c_str(), -1, search.c_str(), -1, nullptr, nullptr, nullptr, 0) < 0) continue;
        picker.matches.push_back(i);
        found.push_back(label);
    }
    listbox_options(picker.list, found);
    if (!found.empty()) SendMessageW(picker.list, LB_SETCURSEL, 0, 0);
    EnableWindow(GetDlgItem(window, IDOK), !found.empty());
    ShowWindow(picker.empty, found.empty() ? SW_SHOW : SW_HIDE);
    if (picker.guide_button) EnableWindow(picker.guide_button, current_method_tutorial(picker) != nullptr);
}

LRESULT CALLBACK method_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l) {
    constexpr int search_field = 780, matches_field = 781, guide_id = 782;
    if (event == WM_NCCREATE) {
        const auto create = reinterpret_cast<CREATESTRUCTW*>(l);
        SetWindowLongPtrW(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(create->lpCreateParams));
        enable_rounded_window(hwnd);
    }
    auto* picker = reinterpret_cast<MethodPicker*>(GetWindowLongPtrW(hwnd, GWLP_USERDATA));
    if (!picker) return DefWindowProcW(hwnd, event, w, l);
    if (event == WM_CREATE) {
        const auto add = [&](const wchar_t* kind, const wchar_t* text, DWORD flags, int id, int x, int y, int width, int height) {
            const auto child = control(hwnd, kind, text, flags | WS_VISIBLE, id, picker->font);
            MoveWindow(child, x, y, width, height, TRUE);
            return child;
        };
        add(L"STATIC", L"Buscar métodos", SS_CENTERIMAGE, 0, 20, 14, 150, 21);
        picker->query = add(L"EDIT", L"", WS_BORDER | WS_TABSTOP | ES_AUTOHSCROLL, search_field, 20, 41, 514, 29);
        SendMessageW(picker->query, EM_SETMARGINS, EC_LEFTMARGIN | EC_RIGHTMARGIN, MAKELPARAM(7, 7));
        picker->list = add(L"LISTBOX", L"", WS_BORDER | WS_TABSTOP | WS_VSCROLL | LBS_NOTIFY | LBS_NOINTEGRALHEIGHT,
                           matches_field, 20, 83, 514, 250);
        picker->empty = add(L"STATIC", L"Nenhum método encontrado.", SS_CENTERIMAGE, 0, 31, 95, 280, 27);
        picker->guide_button = add(L"BUTTON", L"? Guia", WS_TABSTOP | BS_OWNERDRAW, guide_id, 20, 352, 88, 32);
        add(L"BUTTON", L"Cancelar", WS_TABSTOP | BS_OWNERDRAW, IDCANCEL, 317, 352, 99, 32);
        add(L"BUTTON", L"Continuar", WS_TABSTOP | BS_OWNERDRAW, IDOK, 426, 352, 108, 32);
        filter_methods(hwnd, *picker);
        return 0;
    }
    if (event == WM_COMMAND) {
        if (LOWORD(w) == search_field && HIWORD(w) == EN_CHANGE && picker->list) {
            filter_methods(hwnd, *picker);
            return 0;
        }
        if (LOWORD(w) == matches_field && HIWORD(w) == LBN_SELCHANGE && picker->guide_button) {
            EnableWindow(picker->guide_button, current_method_tutorial(*picker) != nullptr);
            return 0;
        }
        if (LOWORD(w) == guide_id) {
            if (const auto* entry = current_method_tutorial(*picker)) {
                if (show_tutorial_detail(hwnd, picker->font, picker->bold ? picker->bold : picker->font, *entry, true)) {
                    picker->requested_tutorial = entry;
                    picker->selected.reset();
                    DestroyWindow(hwnd);
                }
            }
            return 0;
        }
        if (LOWORD(w) == IDOK || (LOWORD(w) == matches_field && HIWORD(w) == LBN_DBLCLK)) {
            const auto selected = SendMessageW(picker->list, LB_GETCURSEL, 0, 0);
            if (selected >= 0 && static_cast<std::size_t>(selected) < picker->matches.size()) {
                picker->selected = picker->methods[picker->matches[selected]];
                DestroyWindow(hwnd);
            }
            return 0;
        }
        if (LOWORD(w) == IDCANCEL) {
            DestroyWindow(hwnd);
            return 0;
        }
    }
    if (event == WM_DRAWITEM) {
        const auto& item = *reinterpret_cast<DRAWITEMSTRUCT*>(l);
        draw_action(item, picker->font, item.CtlID == IDOK);
        return TRUE;
    }
    return DefWindowProcW(hwnd, event, w, l);
}

std::optional<Method> choose_method(HWND owner, HFONT font, HFONT bold, const std::vector<Method>& methods,
                                    const TutorialEntry** requested_tutorial = nullptr) {
    MethodPicker picker{font, bold, methods};
    for (auto method : methods) picker.labels.push_back(method_label(method));
    RECT reference{};
    GetWindowRect(owner, &reference);
    constexpr int width = 572, height = 432;
    const auto window = CreateWindowExW(WS_EX_DLGMODALFRAME | WS_EX_CONTROLPARENT, method_class, L"Nova análise",
        WS_POPUP | WS_CAPTION | WS_SYSMENU, (reference.left + reference.right - width) / 2,
        (reference.top + reference.bottom - height) / 2, width, height, owner, nullptr, GetModuleHandleW(nullptr), &picker);
    if (!window) throw std::runtime_error("Não foi possível abrir o catálogo de análises.");
    run_modal(owner, window, picker.query, [&](MSG& message) {
        if (message.message != WM_KEYDOWN) return false;
        if (message.wParam == VK_DOWN && message.hwnd == picker.query && !picker.matches.empty()) {
            SetFocus(picker.list);
            return true;
        }
        if (message.wParam != VK_RETURN && message.wParam != VK_ESCAPE) return false;
        SendMessageW(window, WM_COMMAND, message.wParam == VK_RETURN ? IDOK : IDCANCEL, 0);
        return true;
    });
    if (requested_tutorial) *requested_tutorial = picker.requested_tutorial;
    return picker.selected;
}

std::vector<std::wstring> table_kinds() {
    std::vector<std::wstring> kinds;
    for (unsigned i = 0; i < 8; ++i) kinds.push_back(table_kind_label(static_cast<TableKind>(i)));
    return kinds;
}

const wchar_t* table_kind_description(TableKind kind) {
    switch (kind) {
    case TableKind::xy:
        return L"Relacione uma variável independente numérica (X) a respostas Y com ou sem réplicas. "
               L"Ideal para regressão linear, curvas dose–resposta, cinética enzimática, decaimento e ajuste de distribuições.";
    case TableKind::column:
        return L"Cada coluna representa um grupo ou tratamento independente (ou medidas pareadas por linha). "
               L"Indicado para testes t, ANOVA de uma via, Kruskal–Wallis, Friedman, ROC e ajustes de valores de p.";
    case TableKind::grouped:
        return L"Organize observações por dois ou três fatores (linhas e grupos com subcolunas de réplicas). "
               L"Use para ANOVA de duas/três vias, medidas repetidas fatoriais e modelos mistos REML.";
    case TableKind::contingency:
        return L"Insira contagens de frequências em linhas e colunas de categorias mutuamente exclusivas. "
               L"Calcula qui-quadrado de independência, teste exato de Fisher, razão de chances e gráficos empilhados.";
    case TableKind::survival:
        return L"Registre o tempo até o evento na coluna X e codifique 1 para evento observado ou 0 para censura nas colunas de grupo. "
               L"Gera curvas de Kaplan–Meier e comparações pelo teste log-rank.";
    case TableKind::parts:
        return L"Informe categorias e valores positivos que compõem um todo (ex.: proporções ou contagens). "
               L"Calcula frações do total, intervalos e exibe gráficos de setores.";
    case TableKind::variables:
        return L"Cada linha é uma observação com múltiplas variáveis em colunas distintas (preditores e resposta). "
               L"Indicado para regressão linear múltipla, correlações, testes de comparação e distribuição.";
    case TableKind::nested:
        return L"Agrupe subcolunas como unidades experimentais aninhadas dentro de cada grupo de tratamento. "
               L"Preserva a hierarquia biológica ao comparar médias entre grupos por teste t ou ANOVA aninhada.";
    }
    return L"";
}

struct TablePicker {
    HFONT font = nullptr, bold = nullptr;
    std::wstring name;
    TableKind kind = TableKind::column;
    HWND edit = nullptr, list = nullptr, preview = nullptr, description = nullptr, guide_button = nullptr;
    bool accepted = false;
    const TutorialEntry* requested_tutorial = nullptr;
};

void draw_table_preview(HDC dc, RECT rc, HFONT font, HFONT bold, TableKind kind) {
    fill(dc, rc, paper);
    outline(dc, rc, rule);
    const int pad = 12;
    const int grid_w = rc.right - rc.left - 2 * pad;
    const int top_h = (rc.bottom - rc.top) / 2 - 14;
    const RECT grid_rc{rc.left + pad, rc.top + pad, rc.left + pad + grid_w, rc.top + pad + top_h};
    fill(dc, {grid_rc.left, grid_rc.top, grid_rc.right, grid_rc.top + 22}, active_fill);

    std::array<std::wstring_view, 3> cols{L"Grupo A", L"Grupo B", L"Grupo C"};
    std::array<std::wstring_view, 3> r1{L"12,4", L"18,1", L"21,5"};
    std::array<std::wstring_view, 3> r2{L"13,0", L"17,6", L"22,8"};
    switch (kind) {
    case TableKind::xy: cols = {L"X", L"Tratado", L"Controle"}; r1 = {L"0,1", L"14,2", L"10,1"}; r2 = {L"1,0", L"48,5", L"11,0"}; break;
    case TableKind::column: cols = {L"Controle", L"Dose 1", L"Dose 2"}; break;
    case TableKind::grouped: cols = {L"Tempo", L"A·1 | A·2", L"B·1 | B·2"}; r1 = {L"0 h", L"4,1 | 4,3", L"4,0 | 4,2"}; r2 = {L"6 h", L"8,7 | 9,1", L"5,2 | 5,0"}; break;
    case TableKind::contingency: cols = {L"Desfecho", L"Placebo", L"Fármaco"}; r1 = {L"Melhora", L"12", L"28"}; r2 = {L"Sem efeito", L"18", L"6"}; break;
    case TableKind::survival: cols = {L"Tempo", L"Grupo A", L"Grupo B"}; r1 = {L"14", L"1", L"0"}; r2 = {L"21", L"1", L"1"}; break;
    case TableKind::parts: cols = {L"Categoria", L"Contagem", L""}; r1 = {L"Tipo I", L"42", L""}; r2 = {L"Tipo II", L"18", L""}; break;
    case TableKind::variables: cols = {L"Resposta", L"Idade", L"Dose"}; r1 = {L"84,2", L"35", L"10"}; r2 = {L"91,0", L"42", L"20"}; break;
    case TableKind::nested: cols = {L"Unid.", L"Ctrl·U1", L"Trat·U1"}; r1 = {L"Rep 1", L"5,4", L"8,9"}; r2 = {L"Rep 2", L"5,1", L"9,2"}; break;
    }
    const int n_cols = kind == TableKind::parts ? 2 : 3;
    const int cw = grid_w / n_cols;
    for (int c = 0; c < n_cols; ++c) {
        const RECT hc{grid_rc.left + c * cw + 4, grid_rc.top, grid_rc.left + (c + 1) * cw - 4, grid_rc.top + 22};
        draw_label(dc, hc, cols[c], bold, accent, DT_LEFT);
        const RECT c1{hc.left, grid_rc.top + 24, hc.right, grid_rc.top + 46};
        const RECT c2{hc.left, grid_rc.top + 46, hc.right, grid_rc.top + 68};
        draw_label(dc, c1, r1[c], font, ink, DT_LEFT);
        draw_label(dc, c2, r2[c], font, ink, DT_LEFT);
    }
    outline(dc, grid_rc, rule);

    const RECT chart_rc{rc.left + pad, grid_rc.bottom + 12, rc.right - pad, rc.bottom - pad};
    fill(dc, chart_rc, rail);
    outline(dc, chart_rc, rule);
    const int cx0 = chart_rc.left + 26, cy0 = chart_rc.bottom - 18;
    const int cx1 = chart_rc.right - 20, cy1 = chart_rc.top + 14;
    const HPEN axis_pen = CreatePen(PS_SOLID, 1, muted);
    const HPEN plot_pen = CreatePen(PS_SOLID, 2, accent);
    const HPEN sec_pen = CreatePen(PS_SOLID, 2, RGB(9, 140, 126));
    const HBRUSH dot_brush = CreateSolidBrush(accent);
    const auto old_pen = SelectObject(dc, axis_pen);
    const auto old_brush = SelectObject(dc, dot_brush);
    MoveToEx(dc, cx0, cy1, nullptr); LineTo(dc, cx0, cy0); LineTo(dc, cx1, cy0);
    SelectObject(dc, plot_pen);
    if (kind == TableKind::xy || kind == TableKind::variables) {
        for (int i = 0; i <= 4; ++i) {
            const int px = cx0 + 18 + i * ((cx1 - cx0 - 30) / 4);
            const int py = cy0 - 10 - (i * i * (cy0 - cy1 - 18)) / 18;
            if (i == 0) MoveToEx(dc, px, py, nullptr); else LineTo(dc, px, py);
            Ellipse(dc, px - 3, py - 3, px + 3, py + 3);
        }
    } else if (kind == TableKind::survival) {
        const std::array<POINT, 6> step{{{cx0, cy1 + 4}, {cx0 + 45, cy1 + 4}, {cx0 + 45, cy1 + 28},
                                         {cx0 + 110, cy1 + 28}, {cx0 + 110, cy0 - 18}, {cx1 - 12, cy0 - 18}}};
        Polyline(dc, step.data(), static_cast<int>(step.size()));
    } else if (kind == TableKind::parts) {
        const int r = std::min(cx1 - cx0, cy0 - cy1) / 2 - 4;
        const int mx = (cx0 + cx1) / 2, my = (cy0 + cy1) / 2;
        Pie(dc, mx - r, my - r, mx + r, my + r, mx, my - r, mx + r, my);
        const HBRUSH sec_brush = CreateSolidBrush(RGB(9, 140, 126));
        SelectObject(dc, sec_brush);
        Pie(dc, mx - r, my - r, mx + r, my + r, mx + r, my, mx, my - r);
        SelectObject(dc, dot_brush);
        DeleteObject(sec_brush);
    } else {
        for (int b = 0; b < 3; ++b) {
            const int bx = cx0 + 24 + b * 60;
            const int bh = 22 + b * 18;
            fill(dc, {bx, cy0 - bh, bx + 22, cy0}, b % 2 == 0 ? accent : RGB(9, 140, 126));
            if (kind == TableKind::grouped || kind == TableKind::contingency) {
                fill(dc, {bx + 25, cy0 - bh + 10, bx + 44, cy0}, RGB(195, 103, 50));
            }
        }
    }
    SelectObject(dc, old_pen);
    SelectObject(dc, old_brush);
    DeleteObject(axis_pen);
    DeleteObject(plot_pen);
    DeleteObject(sec_pen);
    DeleteObject(dot_brush);
}

LRESULT CALLBACK table_picker_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l) {
    constexpr int name_id = 810, kind_id = 811, preview_id = 812, guide_id = 813;
    if (event == WM_NCCREATE) {
        const auto create = reinterpret_cast<CREATESTRUCTW*>(l);
        SetWindowLongPtrW(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(create->lpCreateParams));
        enable_rounded_window(hwnd);
    }
    auto* picker = reinterpret_cast<TablePicker*>(GetWindowLongPtrW(hwnd, GWLP_USERDATA));
    if (!picker) return DefWindowProcW(hwnd, event, w, l);
    if (event == WM_CREATE) {
        const auto add = [&](const wchar_t* kind, const wchar_t* text, DWORD flags, int id, int x, int y, int w0, int h0) {
            const auto child = control(hwnd, kind, text, flags | WS_VISIBLE, id, picker->font);
            MoveWindow(child, x, y, w0, h0, TRUE);
            return child;
        };
        add(L"STATIC", L"Nome da tabela", SS_CENTERIMAGE, 0, 20, 14, 220, 21);
        picker->edit = add(L"EDIT", picker->name.c_str(), WS_BORDER | WS_TABSTOP | ES_AUTOHSCROLL, name_id, 20, 38, 600, 29);
        SendMessageW(picker->edit, EM_SETMARGINS, EC_LEFTMARGIN | EC_RIGHTMARGIN, MAKELPARAM(7, 7));
        add(L"STATIC", L"Família da tabela", SS_CENTERIMAGE, 0, 20, 78, 220, 21);
        picker->list = add(L"LISTBOX", L"", WS_BORDER | WS_TABSTOP | WS_VSCROLL | LBS_NOTIFY | LBS_NOINTEGRALHEIGHT,
                           kind_id, 20, 102, 210, 250);
        for (const auto& label : table_kinds()) {
            SendMessageW(picker->list, LB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label.c_str()));
        }
        SendMessageW(picker->list, LB_SETCURSEL, static_cast<WPARAM>(picker->kind), 0);
        add(L"STATIC", L"Pré-visualização e aplicação científica", SS_CENTERIMAGE, 0, 246, 78, 374, 21);
        picker->preview = add(L"BUTTON", L"", BS_OWNERDRAW, preview_id, 246, 102, 374, 178);
        picker->description = add(L"STATIC", table_kind_description(picker->kind), 0, 0, 246, 288, 374, 66);
        picker->guide_button = add(L"BUTTON", L"? Guia", WS_TABSTOP | BS_OWNERDRAW, guide_id, 20, 368, 88, 32);
        add(L"BUTTON", L"Cancelar", WS_TABSTOP | BS_OWNERDRAW, IDCANCEL, 402, 368, 102, 32);
        add(L"BUTTON", L"Criar tabela", WS_TABSTOP | BS_OWNERDRAW, IDOK, 514, 368, 106, 32);
        return 0;
    }
    if (event == WM_COMMAND) {
        if (LOWORD(w) == kind_id && HIWORD(w) == LBN_SELCHANGE) {
            const auto sel = SendMessageW(picker->list, LB_GETCURSEL, 0, 0);
            if (sel >= 0 && sel < 8) {
                picker->kind = static_cast<TableKind>(sel);
                SetWindowTextW(picker->description, table_kind_description(picker->kind));
                InvalidateRect(picker->preview, nullptr, FALSE);
            }
            return 0;
        }
        if (LOWORD(w) == guide_id) {
            if (const auto* entry = find_tutorial(TutorialCategory::table_kind, static_cast<std::uint32_t>(picker->kind))) {
                if (show_tutorial_detail(hwnd, picker->font, picker->bold, *entry, true)) {
                    picker->requested_tutorial = entry;
                    picker->accepted = false;
                    DestroyWindow(hwnd);
                }
            }
            return 0;
        }
        if (LOWORD(w) == IDOK || (LOWORD(w) == kind_id && HIWORD(w) == LBN_DBLCLK)) {
            picker->name = trim(read_window_text(picker->edit));
            picker->accepted = true;
            DestroyWindow(hwnd);
            return 0;
        }
        if (LOWORD(w) == IDCANCEL) {
            DestroyWindow(hwnd);
            return 0;
        }
    }
    if (event == WM_DRAWITEM) {
        const auto& item = *reinterpret_cast<DRAWITEMSTRUCT*>(l);
        if (item.CtlID == preview_id) {
            draw_table_preview(item.hDC, item.rcItem, picker->font, picker->bold, picker->kind);
        } else {
            draw_action(item, picker->font, item.CtlID == IDOK);
        }
        return TRUE;
    }
    return DefWindowProcW(hwnd, event, w, l);
}

std::optional<std::pair<std::wstring, TableKind>> choose_new_table(HWND owner, HFONT font, HFONT bold,
                                                                   std::wstring default_name,
                                                                   const TutorialEntry** requested_tutorial = nullptr) {
    TablePicker picker{font, bold, std::move(default_name), TableKind::column};
    RECT ref{};
    GetWindowRect(owner, &ref);
    constexpr int width = 656, height = 452;
    const auto window = CreateWindowExW(WS_EX_DLGMODALFRAME | WS_EX_CONTROLPARENT, table_picker_class, L"Nova tabela",
        WS_POPUP | WS_CAPTION | WS_SYSMENU, (ref.left + ref.right - width) / 2,
        (ref.top + ref.bottom - height) / 2, width, height, owner, nullptr, GetModuleHandleW(nullptr), &picker);
    if (!window) throw std::runtime_error("Não foi possível abrir o seletor de tabelas.");
    run_modal(owner, window, picker.list, [&](MSG& msg) {
        if (msg.message != WM_KEYDOWN || (msg.wParam != VK_RETURN && msg.wParam != VK_ESCAPE)) return false;
        SendMessageW(window, WM_COMMAND, msg.wParam == VK_RETURN ? IDOK : IDCANCEL, 0);
        return true;
    });
    if (requested_tutorial) *requested_tutorial = picker.requested_tutorial;
    if (!picker.accepted) return std::nullopt;
    return std::pair{picker.name, picker.kind};
}

template<class Items> std::size_t index_of(const Items& coll, const std::wstring& value) {
    const auto iter = std::find(coll.begin(), coll.end(), value);
    if (iter == coll.end()) throw std::runtime_error("Seleção inválida.");
    return iter - coll.begin();
}

std::vector<std::size_t> indexed(std::wstring text, std::size_t maximum) {
    for (auto& c : text) if (c == L';' || c == L' ') c = L',';
    std::vector<std::size_t> values;
    for (auto row : parse_delimited(text, L',')) for (const auto& token : row) {
        if (trim(token).empty()) continue;
        const auto x = number(token);
        if (!x || *x < 1 || *x > maximum || *x != static_cast<std::size_t>(*x)) {
            throw std::runtime_error("Informe posições inteiras válidas, separadas por vírgula.");
        }
        const auto index = static_cast<std::size_t>(*x) - 1;
        if (std::find(values.begin(), values.end(), index) == values.end()) values.push_back(index);
    }
    return values;
}

std::wstring indices_text(const std::vector<std::size_t>& indices) {
    std::wstring result;
    for (auto i : indices) {
        if (!result.empty()) result += L", ";
        result += std::to_wstring(i + 1);
    }
    return result;
}

void report_row(HWND list, int index, const std::vector<std::wstring>& data) {
    if (data.empty()) return;
    LVITEMW row{};
    row.mask = LVIF_TEXT;
    row.iItem = index;
    row.pszText = const_cast<wchar_t*>(data[0].c_str());
    ListView_InsertItem(list, &row);
    for (std::size_t c = 1; c < data.size(); ++c) {
        ListView_SetItemText(list, index, static_cast<int>(c), const_cast<wchar_t*>(data[c].c_str()));
    }
}

struct App {
    static constexpr UINT_PTR animation_timer_id = 1;

    HWND hwnd{}, table_list{}, record_list{}, report{}, canvas{}, brand{}, project_label{}, table_label{},
         status{}, cell_label{}, cell_edit{}, apply_cell{}, create_record{}, change_record{}, remove_record{}, export_record{},
         comparison_view{}, navigation{}, table_section{}, new_table_button{}, import_button{};
    HFONT font{}, bold{}, large{}, display_font{};
    HBRUSH bg{}, sidebar{};
    HIMAGELIST grid_images{};
    AppPresets presets = load_presets();
    AnimationManager animations;
    bool timer_running = false;
    int nav_hover_target = -1;
    const TutorialEntry* pending_tutorial = nullptr;
    TextRows grid_rows;
    bool outliers_action = false;

    Pane pane = Data;
    Project project = example_project();
    std::filesystem::path path;
    bool dirty = false, refreshing = false, refresh_linked = false;
    std::deque<Project> history, future;
    std::size_t row = 0, col = 0;
    int table_index = 0;
    std::uint32_t record_id = 0;
    std::vector<std::uint32_t> record_ids;
    AnalysisResult result;
    std::optional<Figure> canvas_figure;
    bool show_comparisons = false;

    UiPresetMetrics ui_metrics() const { return ui_preset_metrics(presets.ui); }
    TablePresetMetrics table_metrics() const { return table_preset_metrics(presets.table); }

    Table* table() {
        return table_index >= 0 && static_cast<std::size_t>(table_index) < project.tables.size() ?
               &project.tables[table_index] : nullptr;
    }
    void set_status(const std::wstring& text) { SetWindowTextW(status, text.c_str()); }
    void set_dirty() {
        dirty = true;
        SetWindowTextW(hwnd, (project.name + L" * — Graphium").c_str());
    }
    void checkpoint(bool data_changed = false) {
        history.push_back(project);
        if (history.size() > 25) history.pop_front();
        future.clear();
        refresh_linked = refresh_linked || data_changed;
        set_dirty();
    }
    void require_editable_table() {
        if (table() && table()->transform) throw std::runtime_error("Edite os dados na tabela de origem.");
    }
    void ensure_animation_timer() {
        const auto now = GetTickCount64();
        if (animations.any_active(now)) {
            if (!timer_running && hwnd) {
                SetTimer(hwnd, animation_timer_id, animation_frame_ms, nullptr);
                timer_running = true;
            }
        } else if (timer_running && hwnd) {
            KillTimer(hwnd, animation_timer_id);
            timer_running = false;
        }
    }
    void start_nav_transition(Pane from_pane, Pane to_pane) {
        if (from_pane == to_pane) return;
        const auto now = GetTickCount64();
        const double from_pos = animations.nav_indicator.active
            ? animations.nav_indicator.value_at(now)
            : static_cast<double>(from_pane);
        animations.start_nav(now, from_pos, static_cast<double>(to_pane),
                             animations_effective(presets.animations_enabled));
        ensure_animation_timer();
    }
    void set_nav_hover(int hovered) {
        const auto now = GetTickCount64();
        const double cur_t = animations.hover_tint.active
            ? animations.hover_tint.value_at(now)
            : (nav_hover_target >= 0 ? 1.0 : 0.0);
        nav_hover_target = hovered;
        const bool enabled = animations_effective(presets.animations_enabled);
        if (hovered >= 0) {
            animations.start_hover(now, animations.hover_item == hovered ? cur_t : 0.0, 1.0, hovered, enabled);
        } else if (animations.hover_item >= 0) {
            animations.start_hover(now, cur_t, 0.0, animations.hover_item, enabled);
        }
        ensure_animation_timer();
        if (navigation) InvalidateRect(navigation, nullptr, FALSE);
    }
    void start_chart_animation() {
        animations.start_chart(GetTickCount64(), animations_effective(presets.animations_enabled));
        ensure_animation_timer();
    }
    void start_row_highlight(std::size_t begin_row, std::size_t end_row) {
        if (end_row <= begin_row) return;
        animations.start_table_highlight(GetTickCount64(), begin_row, end_row,
                                         animations_effective(presets.animations_enabled));
        ensure_animation_timer();
        if (report && pane == Data) {
            ListView_RedrawItems(report, static_cast<int>(begin_row), static_cast<int>(end_row - 1));
        }
    }
    void switch_pane(Pane next_pane, std::uint32_t next_record = 0) {
        const auto previous = pane;
        pane = next_pane;
        record_id = next_record;
        start_nav_transition(previous, next_pane);
        if (next_pane == Graphs || next_pane == Layouts) start_chart_animation();
    }
    void apply_table_preset();
    void apply_ui_preset();
    void load_tutorial_entry(const TutorialEntry& entry, bool test_now);
    bool apply_pending_tutorial(bool test_now = true);
    void open_tutorials();
    void configure_presets();
    void generate_clean_outliers_table();
    void utility_transpose();
    void utility_sort();
    void utility_reverse();
    void utility_prune();
    void utility_remove_baseline();
    void utility_create_series();

    void handle(int id);
    void initialize();
    void resize();
    void headers(const std::vector<std::wstring>&, const TextRows* = nullptr);
    void draw_control(const DRAWITEMSTRUCT&) const;
    LRESULT draw_grid(NMLVCUSTOMDRAW&) const;
    void refresh();
    void refresh_table_list();
    void select_record();
    void show_analysis(const Analysis&);
    void set_project(Project next, std::filesystem::path file = {});
    void update_cell();
    void apply();
    void clipboard(bool write, bool transpose = false);
    void configure_table(bool editing);
    void configure_column(bool editing);
    void configure_transform(bool editing);
    void configure_simulation(bool editing);
    void regenerate_current_simulation();
    void configure_analysis(const Analysis* editing);
    void configure_graph(const Graph* editing);
    void configure_layout(const Layout* editing);
    void import_data();
    void execute_batch();
    void export_data();
    bool store(bool save_as_file);
    bool can_leave();
    Figure figure(int width, int height);
};

LRESULT CALLBACK canvas_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l) {
    if (event == WM_ERASEBKGND) return 1;
    if (event == WM_PAINT) {
        const auto* owner = reinterpret_cast<App*>(GetWindowLongPtrW(GetParent(hwnd), GWLP_USERDATA));
        auto* app = const_cast<App*>(owner);
        PAINTSTRUCT paint{};
        const auto dc = BeginPaint(hwnd, &paint);
        RECT size{};
        GetClientRect(hwnd, &size);
        try {
            if (app) {
                auto& cached = app->canvas_figure;
                if (!cached || cached->width != size.right || cached->height != size.bottom) {
                    cached = app->figure(size.right, size.bottom);
                }
                const auto now = GetTickCount64();
                const double progress = app->animations.chart_reveal.active
                    ? app->animations.chart_reveal.progress_at(now)
                    : 1.0;
                if (progress < 1.0) {
                    paint_figure(dc, animate_figure(*cached, progress));
                } else {
                    paint_figure(dc, *cached);
                }
            }
            else FillRect(dc, &size, reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        } catch (...) {
            FillRect(dc, &size, reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        }
        EndPaint(hwnd, &paint);
        return 0;
    }
    return DefWindowProcW(hwnd, event, w, l);
}

LRESULT CALLBACK navigation_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l, UINT_PTR id, DWORD_PTR ref) {
    auto* app = reinterpret_cast<App*>(ref);
    if (event == WM_ERASEBKGND) return 1;
    if (event == WM_MOUSEMOVE && app) {
        TRACKMOUSEEVENT tme{sizeof(tme), TME_LEAVE, hwnd, 0};
        TrackMouseEvent(&tme);
        TCHITTESTINFO hit{};
        hit.pt = {static_cast<LONG>(static_cast<short>(LOWORD(l))),
                  static_cast<LONG>(static_cast<short>(HIWORD(l)))};
        const int hovered = TabCtrl_HitTest(hwnd, &hit);
        if (hovered != app->nav_hover_target) app->set_nav_hover(hovered);
        return 0;
    }
    if (event == WM_MOUSELEAVE && app) {
        if (app->nav_hover_target != -1) app->set_nav_hover(-1);
        return 0;
    }
    if (event == WM_PAINT) {
        PAINTSTRUCT paint{};
        const auto dc = BeginPaint(hwnd, &paint);
        RECT client{};
        GetClientRect(hwnd, &client);
        const int w0 = client.right - client.left;
        const int h0 = client.bottom - client.top;
        HDC target_dc = dc;
        HDC mem_dc = nullptr;
        HBITMAP mem_bmp = nullptr;
        HGDIOBJ old_bmp = nullptr;
        if (w0 > 0 && h0 > 0) {
            mem_dc = CreateCompatibleDC(dc);
            if (mem_dc) {
                mem_bmp = CreateCompatibleBitmap(dc, w0, h0);
                if (mem_bmp) {
                    old_bmp = SelectObject(mem_dc, mem_bmp);
                    target_dc = mem_dc;
                } else {
                    DeleteDC(mem_dc);
                    mem_dc = nullptr;
                }
            }
        }
        fill(target_dc, client, paper);
        const auto count = TabCtrl_GetItemCount(hwnd);
        const auto now = GetTickCount64();
        const int active_tab = TabCtrl_GetCurSel(hwnd);
        const double hover_t = app && app->animations.hover_tint.active
            ? app->animations.hover_tint.value_at(now)
            : (app && app->nav_hover_target >= 0 ? 1.0 : 0.0);
        const int hover_id = app ? app->animations.hover_item : -1;
        std::vector<RECT> tab_rects(static_cast<std::size_t>(std::max(0, count)));
        static const std::array labels{L"Dados", L"Resultados", L"Gráficos", L"Painéis"};
        for (int i = 0; i < count; ++i) {
            RECT bounds{};
            if (!TabCtrl_GetItemRect(hwnd, i, &bounds)) continue;
            tab_rects[i] = bounds;
            if (app) {
                const bool selected = active_tab == i;
                const COLORREF bg_color = selected
                    ? active_fill
                    : (hover_id == i && hover_t > 0.0 ? blend_color(paper, active_fill, hover_t * 0.65) : paper);
                const COLORREF fg_color = selected
                    ? accent
                    : (hover_id == i && hover_t > 0.2 ? blend_color(muted, ink, hover_t) : muted);
                fill(target_dc, bounds, bg_color);
                fill(target_dc, {bounds.left, bounds.bottom - 1, bounds.right, bounds.bottom}, rule);
                if (i < static_cast<int>(labels.size())) {
                    draw_label(target_dc, bounds, labels[i], selected ? app->bold : app->font, fg_color, DT_CENTER);
                }
                if (TabCtrl_GetCurFocus(hwnd) == i && GetFocus() == hwnd) {
                    RECT focus = bounds;
                    InflateRect(&focus, -5, -5);
                    DrawFocusRect(target_dc, &focus);
                }
            }
        }
        if (count > 0 && active_tab >= 0 && active_tab < count) {
            double pos = static_cast<double>(active_tab);
            if (app && app->animations.nav_indicator.active) {
                pos = app->animations.nav_indicator.value_at(now);
            }
            pos = std::clamp(pos, 0.0, static_cast<double>(count - 1));
            const int lo = static_cast<int>(std::floor(pos));
            const int hi = std::min(count - 1, lo + 1);
            const double frac = pos - lo;
            const RECT& rl = tab_rects[lo];
            const RECT& rh = tab_rects[hi];
            const int ind_left = static_cast<int>(std::lround(std::lerp(static_cast<double>(rl.left), static_cast<double>(rh.left), frac)));
            const int ind_right = static_cast<int>(std::lround(std::lerp(static_cast<double>(rl.right), static_cast<double>(rh.right), frac)));
            const int ind_bottom = std::max(rl.bottom, rh.bottom);
            fill(target_dc, {ind_left, ind_bottom - 3, ind_right, ind_bottom}, accent);
        }
        if (mem_dc) {
            BitBlt(dc, 0, 0, w0, h0, mem_dc, 0, 0, SRCCOPY);
            SelectObject(mem_dc, old_bmp);
            DeleteObject(mem_bmp);
            DeleteDC(mem_dc);
        }
        EndPaint(hwnd, &paint);
        return 0;
    }
    if (event == WM_NCDESTROY) RemoveWindowSubclass(hwnd, navigation_proc, id);
    const auto result = DefSubclassProc(hwnd, event, w, l);
    if (event == WM_SETFOCUS || event == WM_KILLFOCUS) InvalidateRect(hwnd, nullptr, FALSE);
    return result;
}

void App::apply_table_preset() {
    if (!report) return;
    const auto tm = table_metrics();
    HIMAGELIST next_img = ImageList_Create(1, tm.grid_row_height, ILC_COLOR, 1, 1);
    if (next_img) {
        ListView_SetImageList(report, next_img, LVSIL_SMALL);
        if (grid_images) ImageList_Destroy(grid_images);
        grid_images = next_img;
    }
    const DWORD grid_flag = tm.vertical_gridlines ? LVS_EX_GRIDLINES : 0u;
    ListView_SetExtendedListViewStyleEx(report, LVS_EX_GRIDLINES, grid_flag);
    InvalidateRect(report, nullptr, TRUE);
}

void App::apply_ui_preset() {
    const auto um = ui_metrics();
    const auto next_font = CreateFontW(-um.font_px, 0, 0, 0, FW_NORMAL, 0, 0, 0, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                                       CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, 0, um.font_face.data());
    const auto next_bold = CreateFontW(-um.font_px, 0, 0, 0, FW_BOLD, 0, 0, 0, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                                       CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, 0, um.font_face.data());
    if (next_font && next_bold) {
        for (HWND child : {project_label, table_list, report, record_list, status, cell_label, cell_edit,
                           apply_cell, create_record, change_record, remove_record, export_record,
                           comparison_view, navigation, new_table_button, import_button}) {
            if (child) SendMessageW(child, WM_SETFONT, reinterpret_cast<WPARAM>(next_font), FALSE);
        }
        if (table_section) SendMessageW(table_section, WM_SETFONT, reinterpret_cast<WPARAM>(next_bold), FALSE);
        if (font) DeleteObject(font);
        if (bold) DeleteObject(bold);
        font = next_font;
        bold = next_bold;
    } else {
        if (next_font) DeleteObject(next_font);
        if (next_bold) DeleteObject(next_bold);
    }
    if (table_list) SendMessageW(table_list, LB_SETITEMHEIGHT, 0, um.sidebar_row_height);
    apply_table_preset();
    resize();
    InvalidateRect(hwnd, nullptr, TRUE);
}

void App::initialize() {
    const auto um = ui_metrics();
    font = CreateFontW(-um.font_px, 0, 0, 0, FW_NORMAL, 0, 0, 0, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                       CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, 0, um.font_face.data());
    bold = CreateFontW(-um.font_px, 0, 0, 0, FW_BOLD, 0, 0, 0, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                       CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, 0, um.font_face.data());
    large = CreateFontW(-24, 0, 0, 0, FW_BOLD, 0, 0, 0, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                        CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, 0, um.font_face.data());
    display_font = CreateFontW(-32, 0, 0, 0, FW_BOLD, 0, 0, 0, DEFAULT_CHARSET, OUT_DEFAULT_PRECIS,
                               CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, 0, um.font_face.data());
    bg = CreateSolidBrush(paper);
    sidebar = CreateSolidBrush(rail);
    brand = control(hwnd, L"STATIC", L"Graphium", WS_VISIBLE, 0, large);
    project_label = control(hwnd, L"STATIC", L"", WS_VISIBLE | SS_ENDELLIPSIS, project_control, font);
    table_section = control(hwnd, L"STATIC", L"Tabelas", WS_VISIBLE | SS_CENTERIMAGE, 0, bold);
    table_label = control(hwnd, L"STATIC", L"", WS_VISIBLE | SS_ENDELLIPSIS, 0, display_font);
    table_list = control(hwnd, L"LISTBOX", L"", WS_VISIBLE | WS_VSCROLL | WS_TABSTOP | LBS_NOTIFY |
                         LBS_NOINTEGRALHEIGHT | LBS_OWNERDRAWFIXED | LBS_HASSTRINGS, tables_control, font);
    SendMessageW(table_list, LB_SETITEMHEIGHT, 0, um.sidebar_row_height);
    report = control(hwnd, WC_LISTVIEWW, L"", WS_TABSTOP | LVS_REPORT | LVS_SHOWSELALWAYS | LVS_SINGLESEL | LVS_OWNERDATA,
                     grid_control, font);
    ListView_SetExtendedListViewStyle(report, LVS_EX_FULLROWSELECT | LVS_EX_DOUBLEBUFFER | LVS_EX_GRIDLINES);
    ListView_SetBkColor(report, paper);
    ListView_SetTextBkColor(report, paper);
    apply_table_preset();
    canvas = control(hwnd, canvas_class, L"", 0, 0, font);
    record_list = control(hwnd, L"COMBOBOX", L"", WS_TABSTOP | CBS_DROPDOWNLIST | WS_VSCROLL, records_control, font);
    status = control(hwnd, L"STATIC", L"", WS_VISIBLE | SS_ENDELLIPSIS, 0, font);
    cell_label = control(hwnd, L"STATIC", L"Célula", WS_VISIBLE | SS_ENDELLIPSIS, 0, font);
    cell_edit = control(hwnd, L"EDIT", L"", WS_VISIBLE | WS_TABSTOP | ES_AUTOHSCROLL | WS_BORDER, cell_control, font);
    SendMessageW(cell_edit, EM_SETMARGINS, EC_LEFTMARGIN | EC_RIGHTMARGIN, MAKELPARAM(8, 8));
    const auto button = [&](const wchar_t* label, int id, DWORD visibility = 0) {
        return control(hwnd, L"BUTTON", label, WS_TABSTOP | BS_OWNERDRAW | visibility, id, font);
    };
    new_table_button = button(L"Nova tabela", add_table, WS_VISIBLE);
    import_button = button(L"Importar", import_file, WS_VISIBLE);
    apply_cell = button(L"Aplicar célula", edit_cell, WS_VISIBLE);
    create_record = button(L"Nova análise", add_analysis);
    change_record = button(L"Propriedades", edit_item);
    remove_record = button(L"Excluir", delete_item);
    export_record = button(L"Exportar", export_figure);
    comparison_view = button(L"Comparações", toggle_comparisons);
    navigation = control(hwnd, WC_TABCONTROLW, L"", WS_VISIBLE | WS_TABSTOP | TCS_FIXEDWIDTH | TCS_OWNERDRAWFIXED,
                         panes_control, font);
    SetWindowSubclass(navigation, navigation_proc, 1, reinterpret_cast<DWORD_PTR>(this));
    TabCtrl_SetItemSize(navigation, 112, 35);
    const std::array labels{L"Dados", L"Resultados", L"Gráficos", L"Painéis"};
    for (int i = 0; i < 4; ++i) {
        TCITEMW tab{};
        tab.mask = TCIF_TEXT;
        tab.pszText = const_cast<wchar_t*>(labels[i]);
        TabCtrl_InsertItem(navigation, i, &tab);
    }
    TabCtrl_SetCurSel(navigation, Data);
    const auto root = CreateMenu();
    const auto file = CreatePopupMenu(), edit = CreatePopupMenu(), data = CreatePopupMenu(),
               analyses_menu = CreatePopupMenu(), view_menu = CreatePopupMenu(), help_menu = CreatePopupMenu();
    const auto add = [](HMENU menu, int command, const wchar_t* text) { AppendMenuW(menu, MF_STRING, command, text); };
    add(file, new_project, L"Novo projeto\tCtrl+N"); add(file, open_project, L"Abrir projeto…\tCtrl+O");
    add(file, save, L"Salvar\tCtrl+S"); add(file, save_as, L"Salvar como…"); add(file, import_file, L"Importar dados…\tCtrl+I");
    add(file, export_pzfx, L"Exportar projeto XML (.pzfx)…");
    add(file, execute_script, L"Executar script de lote (.pzc)…");
    add(file, example, L"Abrir exemplo"); add(file, quit, L"Sair");
    add(edit, undo, L"Desfazer\tCtrl+Z"); add(edit, redo, L"Refazer\tCtrl+Y");
    add(edit, copy_cells, L"Copiar seleção\tCtrl+C"); add(edit, paste_cells, L"Colar células\tCtrl+V");
    add(edit, paste_transpose, L"Colar transposto");
    add(data, add_table, L"Nova tabela…"); add(data, rename_table, L"Propriedades da tabela…");
    add(data, duplicate_table, L"Duplicar tabela"); add(data, duplicate_family, L"Duplicar tabela e vínculos");
    add(data, delete_table, L"Excluir tabela"); add(data, add_column, L"Nova coluna…");
    add(data, edit_column, L"Propriedades da coluna…"); add(data, delete_column, L"Excluir coluna");
    add(data, delete_row, L"Excluir linha"); add(data, exclude_cell, L"Incluir ou excluir célula dos cálculos");
    AppendMenuW(data, MF_SEPARATOR, 0, nullptr);
    add(data, transform_table, L"Transformar ou normalizar…");
    add(data, edit_transform, L"Editar transformação…");
    add(data, simulate_data, L"Simular valores de Y…");
    AppendMenuW(data, MF_SEPARATOR, 0, nullptr);
    add(data, util_transpose, L"Transpor tabela…");
    add(data, util_sort, L"Ordenar linhas…");
    add(data, util_reverse, L"Inverter ordem das linhas");
    add(data, util_prune, L"Podar/reduzir linhas…");
    add(data, util_remove_baseline, L"Remover linha de base…");
    add(data, util_create_series, L"Criar série X…");
    AppendMenuW(data, MF_SEPARATOR, 0, nullptr);
    add(data, export_csv, L"Exportar dados ou resultado…");
    add(analyses_menu, add_analysis, L"Nova análise…");
    add(analyses_menu, clean_outliers, L"Gerar tabela limpa (sem outliers)");
    add(analyses_menu, add_graph, L"Novo gráfico…");
    add(analyses_menu, regenerate_data, L"Regenerar simulação");
    add(analyses_menu, add_layout, L"Novo painel…"); add(analyses_menu, export_figure, L"Exportar figura…");
    add(view_menu, view_data, L"Dados");
    add(view_menu, view_results, L"Resultados");
    add(view_menu, view_graphs, L"Gráficos");
    add(view_menu, view_layouts, L"Painéis");
    AppendMenuW(view_menu, MF_SEPARATOR, 0, nullptr);
    add(view_menu, customize_presets, L"Personalizar predefinições…");
    add(help_menu, show_tutorials, L"Guias interativos…\tF1");
    AppendMenuW(help_menu, MF_SEPARATOR, 0, nullptr);
    add(help_menu, about, L"Sobre");
    AppendMenuW(root, MF_POPUP, reinterpret_cast<UINT_PTR>(file), L"Arquivo");
    AppendMenuW(root, MF_POPUP, reinterpret_cast<UINT_PTR>(edit), L"Editar");
    AppendMenuW(root, MF_POPUP, reinterpret_cast<UINT_PTR>(data), L"Tabela");
    AppendMenuW(root, MF_POPUP, reinterpret_cast<UINT_PTR>(analyses_menu), L"Análises e figuras");
    AppendMenuW(root, MF_POPUP, reinterpret_cast<UINT_PTR>(view_menu), L"Visualização");
    AppendMenuW(root, MF_POPUP, reinterpret_cast<UINT_PTR>(help_menu), L"Ajuda");
    SetMenu(hwnd, root);
    refresh_table_list();
    refresh();
}

void App::resize() {
    RECT area{};
    GetClientRect(hwnd, &area);
    const LONG rw = ui_metrics().rail_width;
    const LONG left = rw + 24, right = area.right - 24, body = right - left;
    if (body <= 10) return;
    const auto mv = [](HWND h, int x, int y, int a, int b) { MoveWindow(h, x, y, std::max(1, a), std::max(1, b), TRUE); };
    mv(brand, 18, 22, rw - 36, 31);
    mv(project_label, 18, 58, rw - 36, 24);
    const int btn_gap = 8;
    const int side_inner = rw - 36;
    const int btn1_w = (side_inner - btn_gap) * 56 / 100;
    const int btn2_w = side_inner - btn_gap - btn1_w;
    mv(new_table_button, 18, 98, btn1_w, 31);
    mv(import_button, 18 + btn1_w + btn_gap, 98, btn2_w, 31);
    mv(table_section, 18, 153, rw - 36, 25);
    mv(table_list, 8, 186, rw - 16, area.bottom - 208);
    mv(table_label, left, 23, body, 49);
    mv(navigation, left, 81, 456, 39);
    const int comp_w = outliers_action ? std::min<int>(240, std::max<int>(141, body - 468)) : 141;
    mv(comparison_view, right - comp_w, 82, comp_w, 33);
    mv(cell_label, left, 139, 157, 25);
    mv(cell_edit, left + 165, 134, body - 293, 32);
    mv(apply_cell, right - 120, 134, 120, 32);
    mv(record_list, left, 135, body - 397, 250);
    mv(create_record, right - 389, 134, 111, 32);
    mv(change_record, right - 270, 134, 108, 32);
    mv(remove_record, right - 154, 134, 65, 32);
    mv(export_record, right - 81, 134, 81, 32);
    mv(report, left, 180, body, area.bottom - 221);
    mv(canvas, left, 180, body, area.bottom - 221);
    mv(status, left, area.bottom - 30, body, 21);
    InvalidateRect(hwnd, nullptr, TRUE);
}

void App::headers(const std::vector<std::wstring>& labels, const TextRows* rows) {
    ListView_SetItemCountEx(report, 0, LVSICF_NOINVALIDATEALL);
    while (ListView_DeleteColumn(report, 0)) {}
    const auto* data = pane == Data ? table() : nullptr;
    DcGuard dc(report);
    const auto previous_font = SelectObject(dc, font);
    const auto measured = [&](std::wstring_view text) {
        SIZE extent{};
        GetTextExtentPoint32W(dc, text.data(), static_cast<int>(text.size()), &extent);
        return static_cast<int>(extent.cx);
    };
    for (std::size_t i = 0; i < labels.size(); ++i) {
        bool numeric = i != 0 && (!data || data->columns[i - 1].role != Role::label);
        auto width = measured(labels[i]);
        const auto account = [&](std::wstring_view text) {
            if (text.empty() || text == L"—") return;
            width = std::max(width, measured(text));
            if (numeric && !number(text)) numeric = false;
        };
        if (data && i) {
            for (std::size_t r = 0; r < std::min<std::size_t>(data->rows.size(), 64); ++r) account(data->at(r, i - 1).text);
        }
        if (rows) {
            for (std::size_t r = 0; r < std::min<std::size_t>(rows->size(), 128); ++r) {
                if (i < (*rows)[r].size()) account((*rows)[r][i]);
            }
        }
        LVCOLUMNW col{};
        col.mask = LVCF_TEXT | LVCF_WIDTH | LVCF_SUBITEM | LVCF_FMT;
        col.fmt = numeric ? LVCFMT_RIGHT : LVCFMT_LEFT;
        const auto minimum = data ? 100 : i == 0 ? 152 : numeric ? 96 : 102;
        col.cx = data && i == 0 ? 52 : std::clamp(width + 25, minimum, 270);
        col.pszText = const_cast<wchar_t*>(labels[i].c_str());
        col.iSubItem = static_cast<int>(i);
        ListView_InsertColumn(report, static_cast<int>(i), &col);
    }
    SelectObject(dc, previous_font);
}

void App::draw_control(const DRAWITEMSTRUCT& item) const {
    auto bounds = item.rcItem;
    const int radius = ui_metrics().corner_radius;
    if (item.hwndItem == table_list) {
        fill(item.hDC, bounds, rail);
        if (item.itemID >= project.tables.size()) return;
        const bool selected = item.itemState & ODS_SELECTED;
        if (selected) {
            auto pill = bounds;
            InflateRect(&pill, -2, -2);
            fill_rounded(item.hDC, pill, active_fill, active_fill, radius);
            fill(item.hDC, {pill.left, pill.top + 4, pill.left + 3, pill.bottom - 4}, accent);
        }
        auto label = bounds;
        label.left += 11;
        label.right -= 5;
        draw_label(item.hDC, label, project.tables[item.itemID].name, selected ? bold : font,
                   selected ? accent : ink, DT_LEFT);
        if (item.itemState & ODS_FOCUS) {
            InflateRect(&bounds, -3, -2);
            DrawFocusRect(item.hDC, &bounds);
        }
        return;
    }
    if (item.hwndItem == navigation) {
        const std::array labels{L"Dados", L"Resultados", L"Gráficos", L"Painéis"};
        if (item.itemID >= labels.size()) return;
        const bool selected = TabCtrl_GetCurSel(navigation) == static_cast<int>(item.itemID);
        fill(item.hDC, bounds, selected ? active_fill : paper);
        fill(item.hDC, {bounds.left, bounds.bottom - (selected ? 3 : 1), bounds.right, bounds.bottom},
             selected ? accent : rule);
        draw_label(item.hDC, bounds, labels[item.itemID], selected ? bold : font, selected ? accent : muted, DT_CENTER);
        if ((item.itemState & ODS_FOCUS) && GetFocus() == navigation) {
            InflateRect(&bounds, -5, -5);
            DrawFocusRect(item.hDC, &bounds);
        }
        return;
    }
    const bool primary = item.hwndItem == new_table_button || item.hwndItem == apply_cell || item.hwndItem == create_record;
    draw_action(item, primary ? bold : font, primary, radius);
}

LRESULT App::draw_grid(NMLVCUSTOMDRAW& item) const {
    const auto stage = item.nmcd.dwDrawStage;
    if (stage == CDDS_PREPAINT) return CDRF_NOTIFYITEMDRAW;
    if (stage == CDDS_ITEMPREPAINT) return CDRF_NOTIFYSUBITEMDRAW | CDRF_NOTIFYPOSTPAINT;
    const auto index = item.nmcd.dwItemSpec;
    const auto tm = table_metrics();
    if (stage == (CDDS_ITEMPREPAINT | CDDS_SUBITEM)) {
        item.clrText = pane == Data && item.iSubItem == 0 ? muted : tm.ink;
        COLORREF row_bg = tm.zebra ? (index % 2 == 0 ? tm.paper : tm.odd_row) : tm.paper;
        if (pane == Data && animations.table_highlight.active &&
            index >= animations.highlight_row_begin && index < animations.highlight_row_end) {
            const double t = animations.table_highlight.value_at(GetTickCount64());
            row_bg = blend_color(row_bg, tm.active_tint, t);
        }
        item.clrTextBk = row_bg;
        if (pane == Data && index == row && item.iSubItem == static_cast<int>(col + 1)) {
            item.clrText = tm.accent;
            item.clrTextBk = tm.active_tint;
        }
    }
    if (stage == CDDS_ITEMPOSTPAINT) {
        if (!tm.vertical_gridlines && tm.horizontal_gridlines) {
            const RECT r = item.nmcd.rc;
            fill(item.nmcd.hdc, {r.left, r.bottom - 1, r.right, r.bottom}, tm.rule);
        }
        if (pane == Data && index == row) {
            RECT cell{};
            if (ListView_GetSubItemRect(report, static_cast<int>(row), static_cast<int>(col + 1), LVIR_BOUNDS, &cell)) {
                outline(item.nmcd.hdc, cell, tm.accent);
            }
        }
    }
    return CDRF_DODEFAULT;
}

void App::refresh_table_list() {
    SetWindowTextW(project_label, project.name.c_str());
    std::vector<std::wstring> names;
    for (const auto& t : project.tables) names.push_back(t.name);
    listbox_options(table_list, names);
    if (project.tables.empty()) table_index = -1;
    else if (table_index < 0 || table_index >= static_cast<int>(project.tables.size())) table_index = 0;
    SendMessageW(table_list, LB_SETCURSEL, table_index, 0);
}

void App::refresh() {
    canvas_figure.reset();
    refreshing = true;
    struct RefreshReset {
        bool& flag;
        ~RefreshReset() { flag = false; }
    } reset_guard{refreshing};
    if (refresh_linked) {
        project.refresh_transforms();
        refresh_linked = false;
    }
    const auto current = table();
    SetWindowTextW(table_label, pane == Layouts ? L"Painéis do projeto" : current ? current->name.c_str() : L"Projeto vazio");
    SetWindowTextW(hwnd, (project.name + (dirty ? L" * — Graphium" : L" — Graphium")).c_str());
    for (auto h : {cell_label, cell_edit, apply_cell}) ShowWindow(h, pane == Data && current ? SW_SHOW : SW_HIDE);
    if (current) {
        SendMessageW(cell_edit, EM_SETREADONLY, current->transform.has_value(), 0);
        EnableWindow(apply_cell, !current->transform);
    }
    for (auto h : {record_list, create_record, change_record, remove_record, export_record}) {
        ShowWindow(h, pane != Data ? SW_SHOW : SW_HIDE);
    }
    if (pane != Results) {
        outliers_action = false;
        ShowWindow(comparison_view, SW_HIDE);
    }
    ShowWindow(report, pane == Data || pane == Results ? SW_SHOW : SW_HIDE);
    ShowWindow(canvas, pane == Graphs || pane == Layouts ? SW_SHOW : SW_HIDE);
    TabCtrl_SetCurSel(navigation, pane);
    InvalidateRect(navigation, nullptr, FALSE);
    {
        RedrawGuard redraw(report);
        if (pane == Data) {
            grid_rows.clear();
            std::vector<std::wstring> labels{L"#"};
            if (current) for (const auto& c : current->columns) {
                labels.push_back((c.role == Role::x ? L"X · " :
                                  c.role == Role::auxiliary ? L"· " : L"") + c.name);
            }
            headers(labels);
            if (current) {
                const std::size_t total_rows = std::max<std::size_t>(14, current->rows.size() + 3);
                ListView_SetItemCountEx(report, static_cast<int>(total_rows), LVSICF_NOINVALIDATEALL);
                const int count = ListView_GetItemCount(report);
                if (count > 0) {
                    row = std::min(row, static_cast<std::size_t>(count - 1));
                    ListView_SetItemState(report, static_cast<int>(row), LVIS_SELECTED | LVIS_FOCUSED, LVIS_SELECTED | LVIS_FOCUSED);
                    ListView_EnsureVisible(report, static_cast<int>(row), FALSE);
                }
                update_cell();
            } else {
                ListView_SetItemCountEx(report, 0, LVSICF_NOINVALIDATEALL);
                set_status(L"Use Tabela → Nova tabela, ou Arquivo → Importar dados.");
            }
        } else {
            SendMessageW(record_list, CB_RESETCONTENT, 0, 0);
            record_ids.clear();
            const auto append = [&](std::uint32_t id, const std::wstring& title) {
                record_ids.push_back(id);
                SendMessageW(record_list, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(title.c_str()));
            };
            if (pane == Results && current) for (const auto& a : project.analyses) if (a.table == current->id) append(a.id, a.title);
            if (pane == Graphs && current) for (const auto& g : project.graphs) if (g.table == current->id) append(g.id, g.title);
            if (pane == Layouts) for (const auto& l : project.layouts) append(l.id, l.title);
            const auto found = std::find(record_ids.begin(), record_ids.end(), record_id);
            if (found == record_ids.end()) record_id = record_ids.empty() ? 0 : record_ids.front();
            if (record_id) SendMessageW(record_list, CB_SETCURSEL,
                std::find(record_ids.begin(), record_ids.end(), record_id) - record_ids.begin(), 0);
            EnableWindow(change_record, record_id != 0);
            EnableWindow(remove_record, record_id != 0);
            EnableWindow(export_record, record_id != 0);
            EnableWindow(create_record, current || pane == Layouts);
            SetWindowLongPtrW(create_record, GWLP_ID, pane == Results ? add_analysis : pane == Graphs ? add_graph : add_layout);
            SetWindowTextW(create_record, pane == Results ? L"Nova análise" : pane == Graphs ? L"Novo gráfico" : L"Novo painel");
            SetWindowLongPtrW(export_record, GWLP_ID, pane == Results ? export_csv : export_figure);
            select_record();
        }
    }
    InvalidateRect(canvas, nullptr, TRUE);
}

void App::select_record() {
    canvas_figure.reset();
    result = {};
    grid_rows.clear();
    show_comparisons = false;
    outliers_action = false;
    ShowWindow(comparison_view, SW_HIDE);
    if (pane == Results) {
        if (const auto* analysis = project.find_analysis(record_id)) {
            try {
                result = analyze(*table(), *analysis);
                show_analysis(*analysis);
            } catch (const std::exception& e) {
                headers({L"Resultado"});
                set_status(wide(e.what()));
            }
        } else {
            headers({L"Resultados"});
            set_status(L"Escolha Nova análise para calcular os resultados da tabela.");
        }
    } else {
        set_status(pane == Graphs ? L"Propriedades do gráfico e exportação para PNG ou SVG." :
                                    L"Combine gráficos em uma figura com até quatro colunas.");
        InvalidateRect(canvas, nullptr, TRUE);
    }
}

void App::show_analysis(const Analysis& analysis) {
    RedrawGuard redraw(report);
    const bool is_outliers = analysis.method == static_cast<unsigned>(Method::identify_outliers);
    outliers_action = is_outliers && !result.comparisons;
    const bool show_btn = result.comparisons.has_value() || outliers_action;
    ShowWindow(comparison_view, show_btn ? SW_SHOW : SW_HIDE);
    SetWindowLongPtrW(comparison_view, GWLP_ID, outliers_action ? clean_outliers : toggle_comparisons);
    if (outliers_action) {
        SetWindowTextW(comparison_view, L"Gerar tabela limpa (sem outliers)");
    } else {
        const auto target = result.comparisons && !result.comparisons->action_label.empty() ?
                            result.comparisons->action_label.c_str() : L"Comparações";
        SetWindowTextW(comparison_view, show_comparisons ? L"Resultado completo" : target);
    }
    resize();
    const auto* comparisons = show_comparisons && result.comparisons ? &*result.comparisons : nullptr;
    const auto& rows = comparisons ? comparisons->rows : result.rows;
    grid_rows = rows;
    headers(comparisons ? comparisons->headings : result.headings, &grid_rows);
    ListView_SetItemCountEx(report, static_cast<int>(grid_rows.size()), LVSICF_NOINVALIDATEALL);
    if (!grid_rows.empty()) ListView_EnsureVisible(report, 0, FALSE);
    const auto& note = comparisons ? comparisons->note : result.note;
    set_status(note.empty() ? method_label(static_cast<Method>(analysis.method)) : note);
}

void App::set_project(Project next, std::filesystem::path file) {
    project = std::move(next);
    path = std::move(file);
    dirty = false;
    refresh_linked = false;
    record_id = 0;
    table_index = 0;
    row = col = 0;
    switch_pane(Data, 0);
    history.clear();
    future.clear();
    refresh_table_list();
    refresh();
}

void App::update_cell() {
    const auto* t = table();
    if (!t || t->columns.empty()) return;
    col = std::min(col, t->columns.size() - 1);
    const auto& item = t->at(row, col);
    SetWindowTextW(cell_edit, item.text.c_str());
    SetWindowTextW(cell_label, (L"Linha " + std::to_wstring(row + 1) + L" · " + t->columns[col].name).c_str());
    auto detail = table_kind_label(t->kind) + L" · " + std::to_wstring(t->rows.size()) + L" linhas";
    if (item.excluded) detail += L" · célula excluída da análise";
    if (!t->transform_status.empty()) detail += L" · " + t->transform_status;
    if (!t->notes.empty()) detail += L" · " + t->notes;
    set_status(detail);
}

void App::apply() {
    auto* t = table();
    if (!t || pane != Data) return;
    auto value = read_window_text(cell_edit);
    if (value == t->at(row, col).text) return;
    require_editable_table();
    checkpoint(true);
    auto& cell = t->edit(row, col);
    cell.text = std::move(value);
    if (cell.text.empty()) cell.excluded = false;
    refresh();
    start_row_highlight(row, row + 1);
}

void App::clipboard(bool write, bool transpose) {
    if (pane != Data || !table()) return;
    if (!write) require_editable_table();
    ClipboardGuard clip(hwnd);
    if (!clip.open) throw std::runtime_error("A área de transferência está ocupada.");
    if (write) {
        const auto selected = table()->at(row, col).text;
        const auto size = (selected.size() + 1) * sizeof(wchar_t);
        const auto memory = GlobalAlloc(GMEM_MOVEABLE, size);
        if (memory) {
            if (auto ptr = GlobalLock(memory)) {
                memcpy(ptr, selected.c_str(), size);
                GlobalUnlock(memory);
                EmptyClipboard();
                if (!SetClipboardData(CF_UNICODETEXT, memory)) GlobalFree(memory);
            } else GlobalFree(memory);
        }
        return;
    }
    std::wstring paste;
    if (const auto memory = GetClipboardData(CF_UNICODETEXT)) {
        if (const auto contents = static_cast<const wchar_t*>(GlobalLock(memory))) {
            paste = contents;
            GlobalUnlock(memory);
        }
    }
    if (paste.empty()) return;
    const auto rows = parse_delimited(paste, L'\t');
    std::size_t columns = 0;
    for (const auto& line : rows) columns = std::max(columns, line.size());
    const std::size_t write_rows = transpose ? columns : rows.size();
    const std::size_t write_cols = transpose ? rows.size() : columns;
    if (write_cols == 0 || write_rows == 0) return;
    auto* t = table();
    if (write_cols > 4096 || col > 4096 - write_cols ||
        write_rows > 2'000'000 || row > 2'000'000 - write_rows) {
        throw std::runtime_error("Seleção grande demais.");
    }
    const std::size_t total_cols = std::max(t->columns.size(), write_cols + col);
    const std::size_t total_rows = std::max(t->rows.size(), write_rows + row);
    if (total_cols > 4096 || total_rows > 2'000'000 / std::max<std::size_t>(1, total_cols)) {
        throw std::runtime_error("Seleção grande demais.");
    }
    checkpoint(true);
    while (t->columns.size() < col + write_cols) t->add_column({L"Coluna " + std::to_wstring(t->columns.size() + 1)});
    for (std::size_t r = 0; r < rows.size(); ++r) for (std::size_t c = 0; c < rows[r].size(); ++c) {
        const std::size_t dst_r = row + (transpose ? c : r);
        const std::size_t dst_c = col + (transpose ? r : c);
        t->edit(dst_r, dst_c) = {rows[r][c], false};
    }
    refresh();
    start_row_highlight(row, std::min(row + write_rows, row + 50));
}

void App::load_tutorial_entry(const TutorialEntry& entry, bool test_now) {
    checkpoint(false);
    const auto tables_before = project.tables.size();
    const std::uint32_t created_id = entry.load_sample(project);
    const auto select_table_by_id = [&](std::uint32_t tid) {
        for (std::size_t i = 0; i < project.tables.size(); ++i) {
            if (project.tables[i].id == tid) {
                table_index = static_cast<int>(i);
                return true;
            }
        }
        return false;
    };
    row = col = 0;
    Pane target_pane = Data;
    std::uint32_t target_record = 0;
    if (entry.category == TutorialCategory::analysis || entry.category == TutorialCategory::curve_fit) {
        if (const auto* a = project.find_analysis(created_id)) {
            select_table_by_id(a->table);
            target_record = created_id;
            target_pane = test_now ? Results : Data;
        }
    } else if (entry.category == TutorialCategory::plot) {
        if (const auto* g = project.find_graph(created_id)) {
            select_table_by_id(g->table);
            target_record = created_id;
            target_pane = test_now ? Graphs : Data;
        }
    } else if (entry.category == TutorialCategory::layout) {
        if (project.tables.size() > tables_before) table_index = static_cast<int>(tables_before);
        target_record = created_id;
        target_pane = test_now ? Layouts : Data;
    } else {
        select_table_by_id(created_id);
        target_pane = Data;
    }
    switch_pane(target_pane, target_record);
    refresh_table_list();
    refresh();
    if (pane == Data && table()) {
        start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
    }
    set_status(L"Guia carregado · " + entry.title);
}

bool App::apply_pending_tutorial(bool test_now) {
    if (!pending_tutorial) return false;
    const auto* entry = pending_tutorial;
    pending_tutorial = nullptr;
    load_tutorial_entry(*entry, test_now);
    return true;
}

void App::open_tutorials() {
    const auto chosen = open_tutorial_browser(hwnd, font, bold);
    if (!chosen) return;
    load_tutorial_entry(*chosen->first, chosen->second);
}

void App::configure_presets() {
    const auto ui_list = all_ui_presets();
    const auto graph_list = all_graph_presets();
    const auto table_list_presets = all_table_presets();
    std::vector<std::wstring> ui_labels, graph_labels, table_labels;
    for (auto u : ui_list) ui_labels.push_back(ui_preset_label(u));
    for (auto g : graph_list) graph_labels.push_back(graph_preset_label(g));
    for (auto t : table_list_presets) table_labels.push_back(table_preset_label(t));
    const std::vector<std::wstring> anim_opts{L"Ativadas (≤ 250 ms)", L"Desativadas"};
    const auto values = form(hwnd, font, L"Personalizar predefinições",
        {{L"Interface (UI)", ui_preset_label(presets.ui), ui_labels},
         {L"Gráfico padrão", graph_preset_label(presets.default_graph), graph_labels},
         {L"Estilo da tabela", table_preset_label(presets.table), table_labels},
         {L"Animações rápidas", anim_opts[presets.animations_enabled ? 0 : 1], anim_opts}},
        std::nullopt, bold);
    if (!values) return;
    presets.ui = ui_list.at(index_of(ui_labels, values->at(0)));
    presets.default_graph = graph_list.at(index_of(graph_labels, values->at(1)));
    presets.table = table_list_presets.at(index_of(table_labels, values->at(2)));
    presets.animations_enabled = (values->at(3) == anim_opts[0]);
    if (!presets.animations_enabled) animations.finish_all();
    save_presets(presets);
    apply_ui_preset();
    refresh();
    set_status(L"Predefinições aplicadas e salvas · " + ui_preset_label(presets.ui));
}

void App::generate_clean_outliers_table() {
    const auto* t = table();
    if (!t) return;
    const Analysis* target = nullptr;
    if (pane == Results && record_id) {
        const auto* a = project.find_analysis(record_id);
        if (a && a->table == t->id && a->method == static_cast<unsigned>(Method::identify_outliers)) target = a;
    }
    if (!target) {
        for (const auto& a : project.analyses) {
            if (a.table == t->id && a.method == static_cast<unsigned>(Method::identify_outliers)) {
                target = &a;
                break;
            }
        }
    }
    if (!target) throw std::runtime_error("Execute uma análise de Identificação de outliers nesta tabela primeiro.");
    Table cleaned = create_cleaned_table_without_outliers(*t, *target);
    checkpoint(false);
    cleaned.id = project.id();
    project.tables.push_back(std::move(cleaned));
    table_index = static_cast<int>(project.tables.size() - 1);
    row = col = 0;
    switch_pane(Data, 0);
    refresh_table_list();
    refresh();
    if (table()) start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
    set_status(L"Tabela limpa gerada · outliers marcados como excluídos.");
}

void App::utility_transpose() {
    const auto* t = table();
    if (!t) return;
    pending_tutorial = nullptr;
    const auto values = form(hwnd, font, L"Transpor tabela",
        {{L"Nome da nova tabela", t->name + L" · transposta"}},
        std::nullopt, bold,
        [](const std::vector<HWND>&) { return std::pair{TutorialCategory::utility, static_cast<std::uint32_t>(UtilityId::transpose)}; },
        &pending_tutorial);
    if (!values) { apply_pending_tutorial(true); return; }
    auto created = transpose_table(*t, values->at(0));
    checkpoint(false);
    created.id = project.id();
    project.tables.push_back(std::move(created));
    table_index = static_cast<int>(project.tables.size() - 1);
    row = col = 0;
    switch_pane(Data, 0);
    refresh_table_list();
    refresh();
    if (table()) start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
    set_status(L"Tabela transposta criada.");
}

void App::utility_sort() {
    auto* t = table();
    if (!t || t->columns.empty()) return;
    require_editable_table();
    pending_tutorial = nullptr;
    std::vector<std::wstring> col_names;
    for (std::size_t i = 0; i < t->columns.size(); ++i) {
        col_names.push_back(std::to_wstring(i + 1) + L". " + t->columns[i].name);
    }
    const std::size_t initial_col = std::min(col, t->columns.size() - 1);
    const std::vector<std::wstring> directions{L"Crescente", L"Decrescente"};
    const auto values = form(hwnd, font, L"Ordenar linhas",
        {{L"Coluna-chave", col_names[initial_col], col_names}, {L"Ordem", directions[0], directions}},
        std::nullopt, bold,
        [](const std::vector<HWND>&) { return std::pair{TutorialCategory::utility, static_cast<std::uint32_t>(UtilityId::sort_rows)}; },
        &pending_tutorial);
    if (!values) { apply_pending_tutorial(true); return; }
    const auto sort_col = index_of(col_names, values->at(0));
    const bool ascending = (values->at(1) == directions[0]);
    checkpoint(true);
    sort_table_rows(*t, sort_col, ascending);
    switch_pane(Data, 0);
    refresh();
    start_row_highlight(0, std::min<std::size_t>(t->rows.size(), 50));
    set_status(L"Linhas ordenadas por " + t->columns[sort_col].name + L".");
}

void App::utility_reverse() {
    auto* t = table();
    if (!t) return;
    require_editable_table();
    checkpoint(true);
    reverse_table_rows(*t);
    switch_pane(Data, 0);
    refresh();
    start_row_highlight(0, std::min<std::size_t>(t->rows.size(), 50));
    set_status(L"Ordem das linhas invertida.");
}

void App::utility_prune() {
    const auto* t = table();
    if (!t) return;
    pending_tutorial = nullptr;
    const std::vector<std::wstring> modes{L"Manter 1 a cada k linhas", L"Média por blocos de k linhas"};
    const auto values = form(hwnd, font, L"Podar / reduzir linhas",
        {{L"Nome da nova tabela", t->name + L" · reduzida"},
         {L"Passo (k ≥ 2)", L"2"},
         {L"Método", modes[0], modes}},
        std::nullopt, bold,
        [](const std::vector<HWND>&) { return std::pair{TutorialCategory::utility, static_cast<std::uint32_t>(UtilityId::prune_rows)}; },
        &pending_tutorial);
    if (!values) { apply_pending_tutorial(true); return; }
    const auto step = number(values->at(1));
    if (!step || *step < 2. || *step > 2'000'000. || std::trunc(*step) != *step) {
        throw std::runtime_error("Informe um passo inteiro maior ou igual a 2.");
    }
    auto created = prune_table_rows(*t, static_cast<std::size_t>(*step), values->at(2) == modes[1], values->at(0));
    checkpoint(false);
    created.id = project.id();
    project.tables.push_back(std::move(created));
    table_index = static_cast<int>(project.tables.size() - 1);
    row = col = 0;
    switch_pane(Data, 0);
    refresh_table_list();
    refresh();
    if (table()) start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
    set_status(L"Tabela reduzida criada.");
}

void App::utility_remove_baseline() {
    const auto* t = table();
    if (!t || t->columns.empty()) return;
    pending_tutorial = nullptr;
    std::vector<std::wstring> col_names;
    for (std::size_t i = 0; i < t->columns.size(); ++i) {
        col_names.push_back(std::to_wstring(i + 1) + L". " + t->columns[i].name);
    }
    const std::vector<std::wstring> modes{
        L"Subtrair (Y − base)", L"Dividir (Y / base)", L"Diferença percentual (100·(Y − base)/base)"};
    const auto values = form(hwnd, font, L"Remover linha de base",
        {{L"Nome da nova tabela", t->name + L" · sem linha de base"},
         {L"Coluna de referência", col_names[0], col_names},
         {L"Operação", modes[0], modes}},
        std::nullopt, bold,
        [](const std::vector<HWND>&) { return std::pair{TutorialCategory::utility, static_cast<std::uint32_t>(UtilityId::remove_baseline)}; },
        &pending_tutorial);
    if (!values) { apply_pending_tutorial(true); return; }
    const auto base_col = index_of(col_names, values->at(1));
    const int mode = static_cast<int>(index_of(modes, values->at(2)));
    auto created = remove_baseline_table(*t, base_col, mode, values->at(0));
    checkpoint(false);
    created.id = project.id();
    project.tables.push_back(std::move(created));
    table_index = static_cast<int>(project.tables.size() - 1);
    row = col = 0;
    switch_pane(Data, 0);
    refresh_table_list();
    refresh();
    if (table()) start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
    set_status(L"Tabela sem linha de base criada.");
}

void App::utility_create_series() {
    pending_tutorial = nullptr;
    const std::vector<std::wstring> scales{L"Linear", L"Logarítmica (base 10)"};
    const auto values = form(hwnd, font, L"Criar série X",
        {{L"Nome da tabela", L"Série X · " + std::to_wstring(project.tables.size() + 1)},
         {L"Início", L"0"},
         {L"Fim", L"100"},
         {L"Quantidade de pontos", L"11"},
         {L"Espaçamento", scales[0], scales}},
        std::nullopt, bold,
        [](const std::vector<HWND>&) { return std::pair{TutorialCategory::utility, static_cast<std::uint32_t>(UtilityId::create_series)}; },
        &pending_tutorial);
    if (!values) { apply_pending_tutorial(true); return; }
    const auto start_val = number(values->at(1));
    const auto end_val = number(values->at(2));
    const auto count_val = number(values->at(3));
    if (!start_val || !end_val || !count_val || *count_val < 2. || *count_val > 2'000'000. || std::trunc(*count_val) != *count_val) {
        throw std::runtime_error("Informe limites finitos e uma quantidade inteira de pontos (2 a 2.000.000).");
    }
    auto created = create_series_table(values->at(0), *start_val, *end_val,
                                       static_cast<std::size_t>(*count_val), values->at(4) == scales[1]);
    checkpoint(false);
    created.id = project.id();
    project.tables.push_back(std::move(created));
    table_index = static_cast<int>(project.tables.size() - 1);
    row = col = 0;
    switch_pane(Data, 0);
    refresh_table_list();
    refresh();
    if (table()) start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
    set_status(L"Série X criada.");
}

void App::configure_table(bool editing) {
    if (editing && !table()) return;
    pending_tutorial = nullptr;
    if (editing) {
        const auto values = form(hwnd, font, L"Propriedades da tabela",
            {{L"Nome", table()->name}, {L"Notas", table()->notes}});
        if (!values) return;
        if (values->at(0).empty()) throw std::runtime_error("Informe um nome de tabela.");
        checkpoint(true);
        table()->name = values->at(0);
        table()->notes = values->at(1);
    } else {
        const auto picked = choose_new_table(hwnd, font, bold, L"Tabela " + std::to_wstring(project.tables.size() + 1),
                                             &pending_tutorial);
        if (!picked) { apply_pending_tutorial(true); return; }
        if (picked->first.empty()) throw std::runtime_error("Informe um nome de tabela.");
        checkpoint(false);
        auto created = new_table(picked->first, picked->second);
        created.id = project.id();
        project.tables.push_back(std::move(created));
        table_index = static_cast<int>(project.tables.size() - 1);
        row = col = 0;
        switch_pane(Data, 0);
    }
    refresh_table_list();
    refresh();
}

void App::configure_column(bool editing) {
    auto* t = table();
    if (!t) return;
    require_editable_table();
    const auto column = editing ? t->columns.at(col) : Column{L"Coluna " + std::to_wstring(t->columns.size() + 1)};
    const std::vector<std::wstring> roles{L"Valor", L"X / tempo", L"Rótulo", L"Dado auxiliar"};
    const auto inputs = form(hwnd, font, L"Coluna", {{L"Nome", column.name},
        {L"Função", roles.at(static_cast<unsigned>(column.role)), roles}, {L"Grupo de réplicas", column.group}});
    if (!inputs) return;
    if (inputs->at(0).empty()) throw std::runtime_error("Informe um nome de coluna.");
    Column value{inputs->at(0), static_cast<Role>(index_of(roles, inputs->at(1))), inputs->at(2)};
    checkpoint(true);
    if (editing) t->columns[col] = std::move(value);
    else { t->add_column(std::move(value)); col = t->columns.size() - 1; }
    switch_pane(Data, 0);
    refresh();
}

void App::configure_transform(bool editing) {
    auto* current = table();
    if (!current) return;
    if (editing && !current->transform) throw std::runtime_error("Selecione uma tabela que tenha uma transformação.");
    if (editing && current->transform->operation == TransformOperation::gaussian_noise) {
        configure_simulation(true);
        return;
    }
    pending_tutorial = nullptr;
    const auto* source = editing ? project.find_table(current->transform->source) : current;
    if (!source) throw std::runtime_error("A tabela de origem não está disponível.");
    auto specification = editing ? *current->transform : TableTransform{source->id};
    std::vector<TransformOperation> op_values;
    std::vector<std::wstring> operations;
    for (unsigned i = 0; i <= static_cast<unsigned>(TransformOperation::cumulative_sum); ++i) {
        const auto op = static_cast<TransformOperation>(i);
        if (op == TransformOperation::gaussian_noise) continue;
        op_values.push_back(op);
        operations.push_back(transform_label(op));
    }
    std::vector<std::wstring> targets{L"Valores (Y)", L"Coluna X", L"X e valores (Y)"};
    if (!source->role_column(Role::x) && !editing) targets.resize(1);
    const auto proposal = editing ? current->name : source->name + L" · transformação";
    const auto options = form(hwnd, font, editing ? L"Editar transformação" : L"Transformar dados",
        {{L"Nome do resultado", proposal}, {L"Operação", transform_label(specification.operation), operations},
         {L"Aplicar a", targets.at(static_cast<unsigned>(specification.target)), targets}},
        std::nullopt, bold,
        [&](const std::vector<HWND>& inputs) -> std::optional<std::pair<TutorialCategory, std::uint32_t>> {
            if (inputs.size() < 2) return std::nullopt;
            const auto sel = SendMessageW(inputs[1], CB_GETCURSEL, 0, 0);
            if (sel < 0 || static_cast<std::size_t>(sel) >= op_values.size()) return std::nullopt;
            return std::pair{TutorialCategory::transform, static_cast<std::uint32_t>(op_values[sel])};
        },
        &pending_tutorial);
    if (!options) { apply_pending_tutorial(true); return; }
    if (options->front().empty()) throw std::runtime_error("Informe um nome para o resultado.");
    const auto prior_operation = specification.operation;
    specification.operation = op_values.at(index_of(operations, options->at(1)));
    specification.target = static_cast<TransformTarget>(index_of(targets, options->at(2)));
    if (specification.operation != prior_operation) specification.parameter = 1;
    const auto parameter = transform_parameter_label(specification.operation);
    bool chart = false;
    if (!parameter.empty() || !editing) {
        std::vector<Field> settings;
        if (!parameter.empty()) settings.push_back({parameter, number_text(specification.parameter, 17)});
        if (!editing) settings.push_back({L"Criar gráfico", L"Não", {L"Não", L"Sim"}});
        const auto details = form(hwnd, font, L"Opções da transformação", settings, std::nullopt, bold,
            [&](const std::vector<HWND>&) {
                return std::pair{TutorialCategory::transform, static_cast<std::uint32_t>(specification.operation)};
            },
            &pending_tutorial);
        if (!details) { apply_pending_tutorial(true); return; }
        if (!parameter.empty()) {
            const auto input = number(details->front());
            if (!input) throw std::runtime_error("Informe um parâmetro numérico.");
            specification.parameter = *input;
        }
        chart = !editing && details->back() == L"Sim";
    }
    validate_transform(specification);
    Table destination = editing ? *current : Table{};
    destination.name = options->front();
    destination.transform = specification;
    calculate_transform(destination, *source);
    checkpoint(editing);
    if (editing) {
        *current = std::move(destination);
    } else {
        destination.id = project.id();
        if (chart) {
            Graph g{project.id(), destination.id, destination.name, compatible_plots(destination.kind).front()};
            apply_graph_preset(g, presets.default_graph);
            project.graphs.push_back(std::move(g));
        }
        project.tables.push_back(std::move(destination));
        table_index = static_cast<int>(project.tables.size() - 1);
        row = col = 0;
    }
    switch_pane(Data, 0);
    refresh_table_list();
    refresh();
    if (table()) start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
}

void App::configure_simulation(bool editing) {
    auto* current = table();
    if (!current) return;
    if (editing && (!current->transform || current->transform->operation != TransformOperation::gaussian_noise)) {
        throw std::runtime_error("Selecione os dados de uma simulação existente.");
    }
    pending_tutorial = nullptr;
    const auto title = editing ? current->name : current->name + L" · simulação";
    const auto sd = editing ? current->transform->parameter : 1.;
    const auto seed = editing ? current->transform->seed : 1u;
    const auto options = form(hwnd, font, L"Simulação de valores de Y",
        {{L"Nome", title}, {L"Desvio padrão", number_text(sd, 17)}, {L"Semente", std::to_wstring(seed)}},
        std::nullopt, bold,
        [](const std::vector<HWND>&) {
            return std::pair{TutorialCategory::analysis, static_cast<std::uint32_t>(Method::simulation)};
        },
        &pending_tutorial);
    if (!options) { apply_pending_tutorial(true); return; }
    const auto deviation = number(options->at(1)), random_seed = number(options->at(2));
    if (options->front().empty() || !deviation || *deviation < 0 || !random_seed || *random_seed < 0 ||
        *random_seed > std::numeric_limits<std::uint32_t>::max() || std::floor(*random_seed) != *random_seed) {
        throw std::runtime_error("Informe um nome, um desvio padrão não negativo e uma semente inteira de 0 a 4294967295.");
    }
    const auto selected_seed = static_cast<std::uint32_t>(*random_seed);
    if (!editing && current->value_columns().empty()) throw std::runtime_error("Selecione uma origem com colunas de valor.");
    checkpoint(editing);
    if (editing) {
        current->name = options->front();
        current->transform->parameter = *deviation;
        current->transform->seed = selected_seed;
        for (auto& record : project.analyses) {
            if (record.table == current->id && record.method == static_cast<unsigned>(Method::simulation)) {
                record.title = current->name;
            }
        }
    } else {
        record_id = add_simulation(project, current->id, options->front(), *deviation, selected_seed);
        table_index = static_cast<int>(project.tables.size() - 1);
        row = col = 0;
        switch_pane(Results, record_id);
    }
    refresh_table_list();
    refresh();
}

void App::regenerate_current_simulation() {
    const auto* current = table();
    if (!current) return;
    const auto record = std::find_if(project.analyses.begin(), project.analyses.end(), [&](const auto& a) {
        return a.table == current->id && a.method == static_cast<unsigned>(Method::simulation) &&
               (pane != Results || record_id == a.id);
    });
    if (record == project.analyses.end()) throw std::runtime_error("Selecione os dados ou o resultado de uma simulação.");
    checkpoint();
    regenerate_simulation(project, record->id);
    refresh();
}

std::optional<ComparisonOptions> configure_comparisons(HWND hwnd, HFONT font, Method method, ComparisonOptions options) {
    using S = ComparisonScope;
    using P = ComparisonPairs;
    using T = ComparisonTest;
    const bool factorial = method == Method::two_way || method == Method::three_way;
    const bool unequal = method == Method::welch_anova || method == Method::brown_forsythe_anova;
    const bool ranks = method == Method::kruskal_wallis || method == Method::friedman;
    const std::vector<std::wstring> scope_labels{L"Médias dos grupos", L"Médias das linhas",
        L"Grupos dentro de cada linha", L"Linhas dentro de cada grupo", L"Médias das células"};
    const std::vector<std::wstring> pair_labels{L"Todos os pares", L"Cada grupo com o controle", L"Pares selecionados"};
    const std::vector<std::wstring> family_labels{L"Uma família por linha ou grupo", L"Uma família para todos os pares"};
    std::vector<Field> design_fields;
    if (factorial) {
        auto choices = scope_labels;
        if (method == Method::three_way) choices = {scope_labels[1], scope_labels[4]};
        if (std::find(choices.begin(), choices.end(), scope_labels.at(static_cast<unsigned>(options.scope))) == choices.end()) {
            options.scope = S::cells;
        }
        design_fields.push_back({L"Comparar", scope_labels.at(static_cast<unsigned>(options.scope)), std::move(choices)});
    }
    design_fields.push_back({L"Pares", pair_labels.at(static_cast<unsigned>(options.pairs)), pair_labels});
    const auto design = form(hwnd, font, ranks ? L"Comparações de postos" : L"Comparações após ANOVA", design_fields);
    if (!design) return std::nullopt;
    if (factorial) options.scope = static_cast<S>(index_of(scope_labels, design->front()));
    options.pairs = static_cast<P>(index_of(pair_labels, design->back()));
    const bool simple_effects = options.scope == S::groups_in_rows || options.scope == S::rows_in_groups;
    if (simple_effects) {
        const auto family = form(hwnd, font, L"Família de comparações",
            {{L"Agrupamento", family_labels[!options.separate], family_labels}});
        if (!family) return std::nullopt;
        options.separate = family->front() == family_labels.front();
    } else {
        options.separate = true;
    }
    std::vector<T> tests;
    if (ranks) {
        tests = {T::dunn, T::dunn_unadjusted};
    } else {
        if (options.separate) {
            if (options.pairs == P::all) {
                if (unequal) {
                    tests.push_back(T::games_howell);
                } else {
                    tests.push_back(T::tukey);
                    tests.push_back(T::newman_keuls);
                }
            }
            if (!unequal && options.pairs == P::control) tests.push_back(T::dunnett);
        }
        if (unequal && options.pairs == P::all) {
            tests.push_back(T::tamhane_t2);
            tests.push_back(T::dunnett_t3);
        }
        tests.insert(tests.end(), {T::bonferroni, T::sidak, T::holm_sidak, T::fisher_lsd});
    }
    tests.insert(tests.end(), {T::benjamini_krieger_yekutieli, T::benjamini_hochberg, T::benjamini_yekutieli});
    std::vector<std::wstring> names;
    for (auto test : tests) names.push_back(comparison_test_label(test));
    if (std::find(tests.begin(), tests.end(), options.test) == tests.end()) options.test = tests.front();
    std::vector<Field> fields{{L"Teste", comparison_test_label(options.test), names},
                              {L"α ou FDR (fração)", number_text(options.alpha, 17)}};
    if (options.pairs == P::control) fields.push_back({L"Posição do controle", std::to_wstring(options.control + 1)});
    if (options.pairs == P::selected) {
        std::wstring display;
        for (const auto& [a, b] : options.selected) {
            if (!display.empty()) display += L", ";
            display += std::to_wstring(a + 1) + L"-" + std::to_wstring(b + 1);
        }
        fields.push_back({L"Pares (1-2, 1-3)", std::move(display)});
    }
    const auto settings = form(hwnd, font, L"Teste de comparações múltiplas", fields);
    if (!settings) return std::nullopt;
    options.test = tests[index_of(names, settings->front())];
    const auto alpha = number(settings->at(1));
    if (!alpha || !(*alpha > 0. && *alpha < 1.)) throw std::runtime_error("Informe uma fração maior que zero e menor que um.");
    options.alpha = *alpha;
    const auto position = [](std::wstring_view input) {
        const auto parsed = number(input);
        if (!parsed || *parsed < 1. || *parsed > 2'000'000. || std::trunc(*parsed) != *parsed) {
            throw std::runtime_error("Informe posições inteiras positivas de médias ou do controle.");
        }
        return static_cast<std::size_t>(*parsed) - 1;
    };
    if (options.pairs == P::control) options.control = position(settings->at(2));
    options.selected.clear();
    if (options.pairs == P::selected) {
        for (const auto& row : parse_delimited(settings->at(2), L',')) for (const auto& token : row) {
            if (trim(token).empty()) continue;
            const std::wstring_view pair(token);
            const auto dash = pair.find(L'-');
            if (dash == pair.npos) throw std::runtime_error("Separe as duas posições de cada par com um hífen.");
            options.selected.push_back({position(pair.substr(0, dash)), position(pair.substr(dash + 1))});
        }
    }
    return options;
}

struct FrequencySelection {
    FrequencyOptions options;
    bool create_graph = false;
};

std::optional<FrequencySelection> configure_frequency(HWND hwnd, HFONT font, const Table& table,
                                                      const Analysis& analysis, const Analysis* editing) {
    FrequencySelection selected{editing && editing->frequency ? *editing->frequency : FrequencyOptions{}};
    auto& options = selected.options;
    const std::vector<std::wstring> modes{L"Classes automáticas", L"Classes definidas",
        L"Acumulada em classes automáticas", L"Acumulada em classes definidas", L"Acumulada exata"};
    const std::vector<std::wstring> scales{L"Contagem", L"Fração", L"Percentual"};
    const std::vector<std::wstring> replicate_modes{L"Contar cada réplica", L"Contar a média das réplicas"};
    const std::vector<std::wstring> yes_no{L"Sim", L"Não"};
    const auto mode = options.binning == FrequencyBinning::exact ? 4u : (options.cumulative ? 2u : 0u) +
                      (options.binning == FrequencyBinning::fixed ? 1u : 0u);
    const auto groups = series_groups(table, analysis.columns);
    const bool has_replicates = std::any_of(groups.begin(), groups.end(), [](const auto& group) { return group.second.size() > 1; });
    const auto as_text = [](const std::optional<double>& value) { return value ? number_text(*value, 17) : L""; };
    std::vector<Field> fields{{L"Distribuição", modes.at(mode), modes}, {L"Frequência", scales.at(static_cast<unsigned>(options.scale)), scales},
                              {L"Valor máximo", as_text(options.maximum)}};
    if (has_replicates) fields.push_back({L"Réplicas", replicate_modes[options.replicate_means], replicate_modes});
    if (!editing) fields.push_back({L"Criar gráfico", yes_no.front(), yes_no});
    const auto values = form(hwnd, font, L"Distribuição de frequências", fields);
    if (!values) return std::nullopt;
    const auto parse_optional = [](std::wstring_view text) -> std::optional<double> {
        if (text.empty()) return std::nullopt;
        const auto value = number(text);
        if (!value) throw std::runtime_error("Informe um valor numérico ou deixe o limite opcional em branco.");
        return value;
    };
    const auto choice = index_of(modes, values->at(0));
    options.binning = choice == 4u ? FrequencyBinning::exact : choice % 2u ? FrequencyBinning::fixed : FrequencyBinning::automatic;
    options.cumulative = choice >= 2u;
    options.scale = static_cast<FrequencyScale>(index_of(scales, values->at(1)));
    options.maximum = parse_optional(values->at(2));
    options.replicate_means = has_replicates && values->at(3) == replicate_modes[1];
    selected.create_graph = !editing && values->back() == yes_no.front();
    if (options.binning == FrequencyBinning::fixed) {
        const auto class_values = form(hwnd, font, L"Classes da distribuição",
            {{L"Largura", number_text(options.width, 17)}, {L"Primeiro centro", number_text(options.first_center, 17)},
             {L"Último centro", as_text(options.last_center)}});
        if (!class_values) return std::nullopt;
        const auto width = number(class_values->at(0)), first = number(class_values->at(1));
        if (!width || !first) throw std::runtime_error("Informe a largura e o centro da primeira classe.");
        options.width = *width;
        options.first_center = *first;
        options.last_center = parse_optional(class_values->at(2));
    } else {
        options.last_center.reset();
    }
    validate_frequency_options(options);
    return selected;
}

void App::configure_analysis(const Analysis* editing) {
    const auto* t = table();
    if (!t) return;
    if (editing && editing->method == static_cast<unsigned>(Method::simulation)) {
        configure_simulation(true);
        return;
    }
    pending_tutorial = nullptr;
    const auto methods = compatible_methods(t->kind);
    auto selected = editing ? static_cast<Method>(editing->method) : methods.front();
    if (!editing) {
        const auto choose = choose_method(hwnd, font, bold, methods, &pending_tutorial);
        if (!choose) { apply_pending_tutorial(true); return; }
        selected = *choose;
    }
    auto columns = t->value_columns();
    if (editing) columns = editing->columns;
    else columns.resize(default_column_count(selected, columns.size()));
    const auto column_label = selected == Method::p_values ? L"Coluna de p" :
                              selected == Method::multiple_linear ? L"Resposta, preditores" :
                              selected == Method::roc ? L"Negativa, positiva" :
                              (selected == Method::binomial_test || selected == Method::parts_goodness_of_fit) ? L"Coluna(s) (posições)" :
                              L"Colunas (posições)";
    std::vector<Field> fields{{L"Título", editing ? editing->title : method_label(selected)},
                              {column_label, indices_text(columns)}};

    std::optional<std::size_t> poly_idx, ref_idx, rep_idx, norm_idx, outlier_idx, binom_idx, corr_idx,
                               deming_idx, spline_idx, sdi_idx, cmp_idx, p_idx;

    const bool polynomial = is_polynomial_fit(selected);
    const std::vector<std::wstring> centering{L"X original", L"X centrado na média"};
    if (polynomial) {
        poly_idx = fields.size();
        fields.push_back({L"Base dos coeficientes", centering[editing && editing->parameter == 1.], centering});
    }

    const bool reference = selected == Method::one_sample || selected == Method::wilcoxon_one_sample;
    if (reference) {
        ref_idx = fields.size();
        fields.push_back({selected == Method::one_sample ? L"Média de referência" : L"Mediana de referência",
                          editing ? number_text(editing->parameter) : L"0"});
    }

    const bool factorial_anova = selected == Method::repeated_three_way;
    const bool factorial_repeats = factorial_anova || selected == Method::mixed_three_way;
    const std::vector<std::wstring> repeated_factors{L"A · linhas", L"B · primeiro fator dos grupos", L"A e B",
        L"C · segundo fator dos grupos", L"A e C", L"B e C", L"A, B e C"};
    const std::vector<std::wstring> sphericity{L"Assumir esfericidade", L"Geisser–Greenhouse"};
    const std::vector<std::wstring> incomplete_data{L"Usar apenas sujeitos completos", L"Ajustar modelo misto"};
    if (factorial_repeats) {
        rep_idx = fields.size();
        const auto saved = editing ? static_cast<unsigned>(editing->parameter) : 25u;
        const auto mask = saved & 7u;
        fields.push_back({L"Fatores repetidos", repeated_factors.at(mask ? mask - 1 : 0), repeated_factors});
        fields.push_back({L"Esfericidade", sphericity[(saved & 8u) != 0], sphericity});
        if (factorial_anova) {
            fields.push_back({L"Dados incompletos", incomplete_data[(saved & 16u) != 0], incomplete_data});
        }
    }

    const std::vector<std::wstring> normality_modes{L"Normalidade (escala original)", L"Lognormalidade (ln Y)"};
    if (selected == Method::normality_tests) {
        norm_idx = fields.size();
        fields.push_back({L"Escala da análise", normality_modes[editing && editing->parameter == 1.0 ? 1 : 0], normality_modes});
    }

    const std::vector<std::wstring> outlier_modes{
        L"ROUT (Q = 1%)", L"ROUT (Q = 0,1%)", L"ROUT (Q = 5%)", L"Grubbs (α = 0,05)", L"Grubbs iterativo (α = 0,05)"};
    const std::array<double, 5> outlier_params{1.0, 0.1, 5.0, -1.0, -2.0};
    if (selected == Method::identify_outliers) {
        outlier_idx = fields.size();
        std::size_t mode_i = 0;
        if (editing) {
            const double p = editing->parameter;
            if (p <= -1.5) mode_i = 4;
            else if (p < 0.) mode_i = 3;
            else if (std::abs(p - 0.1) < 1e-6) mode_i = 1;
            else if (std::abs(p - 5.0) < 1e-6) mode_i = 2;
        }
        fields.push_back({L"Método de detecção", outlier_modes[mode_i], outlier_modes});
    }

    if (selected == Method::binomial_test) {
        binom_idx = fields.size();
        const double p0 = (editing && editing->parameter > 0. && editing->parameter < 1.) ? editing->parameter : 0.5;
        fields.push_back({L"Proporção esperada (p0)", number_text(p0, 17)});
    }

    const std::vector<std::wstring> corr_modes{L"Pearson (r)", L"Spearman (ρ)"};
    if (selected == Method::correlation_matrix) {
        corr_idx = fields.size();
        fields.push_back({L"Correlação", corr_modes[editing && editing->parameter == 1.0 ? 1 : 0], corr_modes});
    }

    if (selected == Method::deming_regression) {
        deming_idx = fields.size();
        const double lam = (editing && editing->parameter > 0.) ? editing->parameter : 1.0;
        fields.push_back({L"Razão de variâncias λ (σx²/σy²)", number_text(lam, 17)});
    }

    const std::vector<std::wstring> spline_modes{
        L"Spline cúbica natural", L"Spline de Akima", L"LOWESS (suavização local)"};
    if (selected == Method::fit_spline_lowess) {
        spline_idx = fields.size();
        const int idx = editing ? std::clamp(static_cast<int>(std::llround(editing->parameter)), 0, 2) : 0;
        fields.push_back({L"Modelo de curva", spline_modes[idx], spline_modes});
    }

    const std::vector<std::wstring> sdi_modes{
        L"Suavização Savitzky–Golay", L"Primeira derivada (dY/dX)",
        L"Segunda derivada (d²Y/dX²)", L"Integral acumulada (∫Y dX)"};
    if (selected == Method::smooth_differentiate_integrate) {
        sdi_idx = fields.size();
        const int idx = editing ? std::clamp(static_cast<int>(std::llround(editing->parameter)), 0, 3) : 0;
        fields.push_back({L"Operação", sdi_modes[idx], sdi_modes});
    }

    const bool p_values = selected == Method::p_values;
    const bool supports_comparisons = !p_values && supports_multiple_comparisons(selected);
    const std::vector<std::wstring> comparison_choices{L"Sem comparações", L"Configurar comparações"};
    if (supports_comparisons) {
        cmp_idx = fields.size();
        fields.push_back({L"Comparações", comparison_choices[editing && editing->comparisons.has_value()], comparison_choices});
    }
    using T = ComparisonTest;
    const std::array p_tests{T::benjamini_krieger_yekutieli, T::benjamini_hochberg, T::benjamini_yekutieli,
                             T::holm_sidak, T::bonferroni, T::sidak};
    std::vector<std::wstring> p_options;
    if (p_values) {
        p_idx = fields.size();
        for (auto test : p_tests) p_options.push_back(comparison_test_label(test));
        const auto previous = editing && editing->comparisons ? *editing->comparisons : ComparisonOptions{p_tests.front()};
        fields.push_back({L"Método de ajuste", comparison_test_label(previous.test), p_options});
        fields.push_back({L"α ou FDR (fração)", number_text(previous.alpha, 17)});
    }
    const auto shareable = nonlinear_parameter_labels(selected);
    const bool custom = selected == Method::custom_curve;
    const auto share_start = fields.size();
    const std::wstring separate = L"Por série", together = L"Compartilhado entre séries", fixed = L"Fixo";
    for (std::size_t i = 0; i < shareable.size(); ++i) {
        const bool shared = editing && (editing->shared_parameters & (1u << i));
        const bool force_comp_i = (selected == Method::competitive_inhibition && i == 3);
        const bool constrained = force_comp_i || (editing && editing->fixed_parameters[i]);
        fields.push_back({shareable[i], constrained ? fixed : shared ? together : separate,
                          force_comp_i ? std::vector<std::wstring>{fixed} : std::vector<std::wstring>{separate, together, fixed}});
    }
    std::vector<std::wstring> weights;
    const std::vector<std::wstring> equation_types{L"Explícita (Y = f(X))", L"Implícita (Y = f(X, Y))",
                                                   L"Diferencial (Y' = f(X, Y))"};
    if (custom || !shareable.empty()) {
        for (unsigned i = 0; i <= static_cast<unsigned>(FitWeighting::inverse_sd_squared); ++i) {
            weights.push_back(fit_weighting_label(static_cast<FitWeighting>(i)));
        }
        if (custom) {
            const auto* previous = editing && editing->equation ? &*editing->equation : nullptr;
            fields.push_back({L"Tipo de equação", equation_types.at(previous ? static_cast<unsigned>(previous->type) : 0),
                              equation_types});
            fields.push_back({L"Equação", previous ? previous->definition : L"Y = C + A*EXP(-k*X)", {}, 5});
        }
        fields.push_back({L"Ponderação", weights.at(editing ? static_cast<unsigned>(editing->weighting) : 0), weights});
    }
    const auto values = form(hwnd, font, L"Configurar análise", fields, std::nullopt, bold,
        [selected](const std::vector<HWND>&) {
            return std::pair{is_fit(selected) ? TutorialCategory::curve_fit : TutorialCategory::analysis,
                             static_cast<std::uint32_t>(selected)};
        },
        &pending_tutorial);
    if (!values) { apply_pending_tutorial(true); return; }

    std::optional<double> parameter = 0.;
    if (ref_idx) parameter = number(values->at(*ref_idx));
    if (poly_idx) parameter = static_cast<double>(index_of(centering, values->at(*poly_idx)));
    if (rep_idx) {
        parameter = static_cast<double>((index_of(repeated_factors, values->at(*rep_idx)) + 1) |
                                        (values->at(*rep_idx + 1) == sphericity[1] ? 8u : 0u) |
                                        (factorial_anova && values->at(*rep_idx + 2) == incomplete_data[1] ? 16u : 0u));
    }
    if (norm_idx) parameter = static_cast<double>(index_of(normality_modes, values->at(*norm_idx)));
    if (outlier_idx) parameter = outlier_params.at(index_of(outlier_modes, values->at(*outlier_idx)));
    if (binom_idx) {
        const auto p0 = number(values->at(*binom_idx));
        if (!p0 || !(*p0 > 0. && *p0 < 1.)) throw std::runtime_error("Informe uma proporção esperada p0 estritamente entre 0 e 1.");
        parameter = *p0;
    }
    if (corr_idx) parameter = static_cast<double>(index_of(corr_modes, values->at(*corr_idx)));
    if (deming_idx) {
        const auto lam = number(values->at(*deming_idx));
        if (!lam || !std::isfinite(*lam) || *lam <= 0.) throw std::runtime_error("Informe uma razão de variâncias λ positiva.");
        parameter = *lam;
    }
    if (spline_idx) parameter = static_cast<double>(index_of(spline_modes, values->at(*spline_idx)));
    if (sdi_idx) parameter = static_cast<double>(index_of(sdi_modes, values->at(*sdi_idx)));

    if (!parameter || values->front().empty()) throw std::runtime_error("Informe um título e, quando exibida, uma referência numérica.");
    Analysis item{editing ? editing->id : 0, t->id, values->front(), static_cast<unsigned>(selected),
                  indexed(values->at(1), t->columns.size()), *parameter};
    bool create_histogram = false;
    if (selected == Method::frequency_distribution) {
        const auto distribution = configure_frequency(hwnd, font, *t, item, editing);
        if (!distribution) return;
        item.frequency = distribution->options;
        create_histogram = distribution->create_graph;
    }
    if (p_idx) {
        auto& options = item.comparisons.emplace();
        options.test = p_tests[index_of(p_options, values->at(*p_idx))];
        const auto alpha = number(values->at(*p_idx + 1));
        if (!alpha || !(*alpha > 0. && *alpha < 1.)) throw std::runtime_error("Informe uma fração maior que zero e menor que um.");
        options.alpha = *alpha;
    }
    if (cmp_idx && values->at(*cmp_idx) == comparison_choices[1]) {
        ComparisonOptions options;
        if (selected == Method::welch_anova || selected == Method::brown_forsythe_anova) {
            options.test = ComparisonTest::games_howell;
        }
        if (editing && editing->comparisons) options = *editing->comparisons;
        item.comparisons = configure_comparisons(hwnd, font, selected, std::move(options));
        if (!item.comparisons) return;
    }
    if (!weights.empty()) item.weighting = static_cast<FitWeighting>(index_of(weights, values->back()));
    std::vector<std::size_t> fixed_indices;
    std::vector<Field> constants;
    for (std::size_t i = 0; i < shareable.size(); ++i) {
        if (values->at(share_start + i) == together) item.shared_parameters |= 1u << i;
        if (values->at(share_start + i) == fixed) {
            fixed_indices.push_back(i);
            std::wstring initial_const;
            if (editing && editing->fixed_parameters[i]) initial_const = number_text(*editing->fixed_parameters[i], 17);
            else if (selected == Method::competitive_inhibition && i == 3) initial_const = L"1";
            constants.push_back({shareable[i], std::move(initial_const)});
        }
    }
    if (custom) {
        auto& equation = item.equation.emplace();
        equation.type = static_cast<EquationType>(index_of(equation_types, values->at(values->size() - 3)));
        equation.definition = values->at(values->size() - 2);
        const Equation parsed(equation.definition, equation.type);
        if (parsed.parameters().empty()) throw std::runtime_error("A equação deve incluir pelo menos um parâmetro.");
        if (equation.type == EquationType::differential) {
            const auto previous = editing && editing->equation ? editing->equation->x0 : 0.;
            const auto origin = form(hwnd, font, L"Condição inicial", {{L"X0 para Y[0]", number_text(previous, 17)}});
            if (!origin) return;
            const auto x0 = number(origin->front());
            if (!x0) throw std::runtime_error("Informe o X0 da condição inicial.");
            equation.x0 = *x0;
        }
        const std::vector<std::wstring> modes{separate, together, fixed};
        const std::vector<std::wstring> bases{L"Valor direto", L"× X mínimo", L"× X máximo", L"× ponto médio de X",
            L"× amplitude de X", L"× Y mínimo", L"× Y máximo", L"× ponto médio de Y", L"× amplitude de Y", L"× média de Y"};
        for (const auto& name : parsed.parameters()) {
            EquationParameter previous{name};
            if (editing && editing->equation) {
                for (const auto& setting : editing->equation->parameters) {
                    if (equation_identifier(setting.name) == equation_identifier(name)) previous = setting;
                }
            }
            const auto dialog = L"Parâmetro " + name;
            const auto settings = form(hwnd, font, dialog.c_str(),
                {{L"Valor inicial ou fixo", number_text(previous.initial, 17)},
                 {L"Regra para iniciar", bases.at(static_cast<unsigned>(previous.basis)), bases},
                 {L"Modo", modes.at(static_cast<unsigned>(previous.mode)), modes},
                 {L"Mínimo opcional", previous.lower ? number_text(*previous.lower, 17) : L""},
                 {L"Máximo opcional", previous.upper ? number_text(*previous.upper, 17) : L""}});
            if (!settings) return;
            const auto initial = number(settings->at(0));
            const auto bound = [&](std::size_t i) {
                if (settings->at(i).empty()) return std::optional<double>{};
                const auto parsed_bound = number(settings->at(i));
                if (!parsed_bound) throw std::runtime_error("Informe um número para cada limite preenchido.");
                return parsed_bound;
            };
            if (!initial) throw std::runtime_error("Informe um valor numérico para iniciar o ajuste.");
            equation.parameters.push_back({name, *initial, static_cast<StartBasis>(index_of(bases, settings->at(1))),
                static_cast<ParameterMode>(index_of(modes, settings->at(2))), bound(3), bound(4)});
        }
    }
    if (!constants.empty()) {
        const auto selected_constants = form(hwnd, font, L"Valores fixos", constants);
        if (!selected_constants) return;
        for (std::size_t j = 0; j < constants.size(); ++j) {
            const auto value = number(selected_constants->at(j));
            if (!value) throw std::runtime_error("Preencha os parâmetros fixos com valores numéricos.");
            item.fixed_parameters[fixed_indices[j]] = *value;
        }
    }
    if (selected == Method::competitive_inhibition && !item.fixed_parameters[3]) {
        item.fixed_parameters[3] = 1.0;
    }
    analyze(*t, item);
    checkpoint();
    if (!editing) {
        item.id = project.id();
        project.analyses.push_back(item);
        if (create_histogram) {
            Graph histogram{project.id(), item.table, item.title, PlotKind::histogram};
            apply_graph_preset(histogram, presets.default_graph);
            histogram.fit = item.id;
            histogram.error = ErrorBars::none;
            project.graphs.push_back(std::move(histogram));
        }
    } else for (auto& a : project.analyses) if (a.id == item.id) a = item;
    switch_pane(Results, item.id);
    refresh();
}

void App::configure_graph(const Graph* editing) {
    const auto* t = table();
    if (!t) return;
    pending_tutorial = nullptr;
    const auto kinds = compatible_plots(t->kind);
    std::vector<std::wstring> labels;
    for (auto kind : kinds) labels.push_back(plot_kind_label(kind));
    Graph g = editing ? *editing : Graph{0, t->id, t->name, kinds.front()};
    if (!editing) apply_graph_preset(g, presets.default_graph);
    if (!editing && pane == Results) {
        const auto* analysis = project.find_analysis(record_id);
        if (analysis && analysis->table == t->id) {
            const auto method = static_cast<Method>(analysis->method);
            const auto specialized = std::find_if(kinds.begin(), kinds.end(), [&](auto kind) { return linked_plot_method(kind) == method; });
            if (specialized != kinds.end()) {
                g.kind = *specialized;
                g.title = analysis->title;
                g.fit = analysis->id;
            } else if (is_fit(method)) {
                g.kind = PlotKind::scatter;
                g.title = analysis->title;
                g.fit = analysis->id;
            }
        }
    }
    const std::vector<std::wstring> scale{L"Linear", L"Log X", L"Log Y", L"Log X e Y"};
    const std::vector<std::wstring> err{L"Nenhuma", L"DP", L"EPM"};
    const std::vector<std::wstring> yes_no{L"Sim", L"Não"};
    std::vector<std::wstring> fits{L"Sem análise vinculada"};
    std::vector<std::uint32_t> ids{0};
    for (const auto& a : project.analyses) {
        const auto m = static_cast<Method>(a.method);
        if (a.table == t->id && (is_fit(m) || std::any_of(kinds.begin(), kinds.end(),
                [&](auto kind) { return linked_plot_method(kind) == m; }))) {
            ids.push_back(a.id);
            fits.push_back(std::to_wstring(ids.size() - 1) + L". " + a.title);
        }
    }
    const auto fit = std::find(ids.begin(), ids.end(), g.fit);
    const std::vector<std::wstring> bands{L"Oculta", L"Confiança da média (95%)", L"Predição de observação (95%)"};
    const std::vector<std::wstring> palettes{L"Clássica", L"Okabe–Ito (daltônicos)", L"Monocromática", L"Pastel"};
    const auto preset_values = all_graph_presets();
    std::vector<std::wstring> preset_labels;
    for (auto p : preset_values) preset_labels.push_back(graph_preset_label(p));
    const auto initial_preset = g.preset;
    const auto initial_palette = g.palette;
    const auto initial_grid = g.grid;
    const auto initial_legend = g.legend;
    const auto bound_text = [](const std::optional<AxisRange>& range, std::optional<double> AxisRange::* field) {
        return range && (*range).*field ? number_text(*((*range).*field), 17) : std::wstring();
    };
    const auto data = form(hwnd, font, L"Propriedades do gráfico",
        {{L"Título", g.title}, {L"Tipo de gráfico", plot_kind_label(g.kind), labels}, {L"Eixo X", g.xlabel},
         {L"Eixo Y", g.ylabel}, {L"Escalas", scale[(g.log_x ? 1 : 0) + (g.log_y ? 2 : 0)], scale},
         {L"Barras de erro", err[static_cast<unsigned>(g.error)], err},
         {L"Legenda", g.legend ? L"Sim" : L"Não", yes_no},
         {L"Análise vinculada", fit == ids.end() ? fits.front() : fits[fit - ids.begin()], fits},
         {L"X mínimo", bound_text(g.x_range, &AxisRange::lower)}, {L"X máximo", bound_text(g.x_range, &AxisRange::upper)},
         {L"Intervalo em X", bound_text(g.x_range, &AxisRange::interval)},
         {L"Y mínimo", bound_text(g.y_range, &AxisRange::lower)}, {L"Y máximo", bound_text(g.y_range, &AxisRange::upper)},
         {L"Intervalo em Y", bound_text(g.y_range, &AxisRange::interval)},
         {L"Faixa da regressão", bands.at(static_cast<unsigned>(g.band)), bands},
         {L"Paleta de cores", palettes.at(static_cast<unsigned>(g.palette)), palettes},
         {L"Linhas de grade", g.grid ? L"Sim" : L"Não", yes_no},
         {L"Predefinição visual", graph_preset_label(g.preset), preset_labels}},
        std::nullopt, bold,
        [&](const std::vector<HWND>& inputs) -> std::optional<std::pair<TutorialCategory, std::uint32_t>> {
            if (inputs.size() < 2) return std::nullopt;
            const auto sel = SendMessageW(inputs[1], CB_GETCURSEL, 0, 0);
            if (sel < 0 || static_cast<std::size_t>(sel) >= kinds.size()) return std::nullopt;
            return std::pair{TutorialCategory::plot, static_cast<std::uint32_t>(kinds[sel])};
        },
        &pending_tutorial);
    if (!data) { apply_pending_tutorial(true); return; }
    if (data->front().empty()) throw std::runtime_error("Informe um título.");
    g.title = data->at(0);
    g.kind = kinds.at(index_of(labels, data->at(1)));
    g.xlabel = data->at(2);
    g.ylabel = data->at(3);
    const auto axes = index_of(scale, data->at(4));
    g.log_x = (axes & 1) != 0;
    g.log_y = (axes & 2) != 0;
    g.error = static_cast<ErrorBars>(index_of(err, data->at(5)));
    const bool chosen_legend = data->at(6) == L"Sim";
    g.fit = ids.at(index_of(fits, data->at(7)));
    const auto read_range = [&](std::size_t first, bool log) -> std::optional<AxisRange> {
        const auto read = [&](std::size_t position) {
            const auto& text = data->at(position);
            const auto value = number(text);
            if (!text.empty() && !value) throw std::runtime_error("Informe um número ou deixe o campo vazio para usar o valor automático.");
            return value;
        };
        const AxisRange range{read(first), read(first + 1), read(first + 2)};
        if (!valid_axis_range(range, log)) {
            throw std::runtime_error("Use limites crescentes e intervalo positivo. Na escala logarítmica, os limites devem ser positivos.");
        }
        if (!range.lower && !range.upper && !range.interval) return {};
        return range;
    };
    g.x_range = read_range(8, g.log_x);
    g.y_range = read_range(11, g.log_y);
    g.band = static_cast<CurveBand>(index_of(bands, data->at(14)));
    const auto chosen_palette = static_cast<ColorScheme>(index_of(palettes, data->at(15)));
    const bool chosen_grid = data->at(16) == L"Sim";
    const auto chosen_preset = preset_values.at(index_of(preset_labels, data->at(17)));
    if (chosen_preset != initial_preset) {
        apply_graph_preset(g, chosen_preset);
        if (chosen_legend != initial_legend) g.legend = chosen_legend;
        if (chosen_palette != initial_palette) g.palette = chosen_palette;
        if (chosen_grid != initial_grid) g.grid = chosen_grid;
    } else {
        g.legend = chosen_legend;
        g.palette = chosen_palette;
        g.grid = chosen_grid;
    }
    const auto* linked = project.find_analysis(g.fit);
    const auto method = linked ? static_cast<Method>(linked->method) : Method::describe;
    if (g.band != CurveBand::none && (!is_polynomial_fit(method) ||
            (g.kind != PlotKind::scatter && g.kind != PlotKind::line))) {
        throw std::runtime_error("Para exibir uma faixa, vincule uma regressão linear ou polinomial a um gráfico XY.");
    }
    if (const auto expected = linked_plot_method(g.kind)) {
        if (((g.kind != PlotKind::histogram && g.kind != PlotKind::qq_plot) || linked) && method != *expected) {
            throw std::runtime_error("Vincule uma análise do mesmo tipo ao gráfico.");
        }
    } else if (linked && (!is_fit(method) || (g.kind != PlotKind::scatter && g.kind != PlotKind::line))) {
        throw std::runtime_error("Escolha um tipo de gráfico compatível com a análise vinculada.");
    }
    if (g.kind == PlotKind::boxplot) {
        const std::vector<std::wstring> whiskers{L"Mínimo e máximo", L"Tukey (1,5 IQR)", L"Percentis 10 e 90",
            L"Percentis 5 e 95", L"Percentis 2,5 e 97,5", L"Percentis 1 e 99", L"Mínimo e máximo com todos os pontos"};
        const auto options = form(hwnd, font, L"Opções do diagrama de caixa",
            {{L"Bigodes", whiskers.at(static_cast<unsigned>(g.whiskers)), whiskers},
             {L"Marcar a média", g.box_mean ? yes_no.front() : yes_no.back(), yes_no}});
        if (!options) return;
        g.whiskers = static_cast<Whiskers>(index_of(whiskers, options->at(0)));
        g.box_mean = options->at(1) == yes_no.front();
    }
    if (g.kind == PlotKind::violin) {
        const std::vector<std::wstring> smoothing{L"Leve", L"Média", L"Forte"};
        const std::vector<std::wstring> markers{L"Oculta", L"Contínua", L"Tracejada", L"Pontilhada"};
        const auto options = form(hwnd, font, L"Opções do diagrama de violino",
            {{L"Suavização", smoothing.at(static_cast<unsigned>(g.violin.smoothing)), smoothing},
             {L"Linha da mediana", markers.at(static_cast<unsigned>(g.violin.median)), markers},
             {L"Linhas dos quartis", markers.at(static_cast<unsigned>(g.violin.quartiles)), markers},
             {L"Preencher o violino", yes_no[!g.violin.filled], yes_no},
             {L"Pontos individuais", yes_no[!g.violin.points], yes_no}});
        if (!options) return;
        g.violin.smoothing = static_cast<ViolinSmoothing>(index_of(smoothing, options->at(0)));
        g.violin.median = static_cast<ViolinLine>(index_of(markers, options->at(1)));
        g.violin.quartiles = static_cast<ViolinLine>(index_of(markers, options->at(2)));
        g.violin.filled = options->at(3) == yes_no.front();
        g.violin.points = options->at(4) == yes_no.front();
    }
    checkpoint();
    if (!editing) { g.id = project.id(); project.graphs.push_back(g); }
    else for (auto& existing : project.graphs) if (existing.id == g.id) existing = g;
    switch_pane(Graphs, g.id);
    start_chart_animation();
    refresh();
}

void App::configure_layout(const Layout* editing) {
    if (project.graphs.empty()) throw std::runtime_error("Crie um gráfico antes de montar o painel.");
    pending_tutorial = nullptr;
    Layout p = editing ? *editing : Layout{0, L"Painel " + std::to_wstring(project.layouts.size() + 1)};
    std::vector<std::size_t> selected;
    std::wstring lookup;
    for (std::size_t i = 0; i < project.graphs.size(); ++i) {
        const auto& graph = project.graphs[i];
        if (!editing || std::find(p.graphs.begin(), p.graphs.end(), graph.id) != p.graphs.end()) selected.push_back(i);
        if (!lookup.empty()) lookup += L" / ";
        lookup += std::to_wstring(i + 1) + L" " + graph.title;
    }
    const auto values = form(hwnd, font, L"Propriedades do painel",
        {{L"Título", p.title}, {L"Colunas", std::to_wstring(p.columns), {L"1", L"2", L"3", L"4"}},
         {L"Gráficos (posições)", indices_text(selected)}, {L"Lista de gráficos", lookup}},
        std::nullopt, bold,
        [](const std::vector<HWND>&) { return std::pair{TutorialCategory::layout, 0u}; },
        &pending_tutorial);
    if (!values) { apply_pending_tutorial(true); return; }
    if (values->front().empty()) throw std::runtime_error("Informe um título.");
    p.title = values->front();
    const auto cols_val = number(values->at(1));
    if (!cols_val || *cols_val < 1. || *cols_val > 4. || std::trunc(*cols_val) != *cols_val) {
        throw std::runtime_error("Escolha entre 1 e 4 colunas para o painel.");
    }
    p.columns = static_cast<std::uint32_t>(*cols_val);
    p.graphs.clear();
    for (auto index : indexed(values->at(2), project.graphs.size())) p.graphs.push_back(project.graphs[index].id);
    checkpoint();
    if (!editing) { p.id = project.id(); project.layouts.push_back(p); }
    else for (auto& existing : project.layouts) if (existing.id == p.id) existing = p;
    switch_pane(Layouts, p.id);
    start_chart_animation();
    refresh();
}

void App::import_data() {
    const auto file = choose_file(hwnd, false,
        L"Tabelas de dados\0*.csv;*.tsv;*.txt;*.xml;*.pzfx;*.pzf;*.pzt\0Todos os arquivos\0*.*\0\0", L"");
    if (file.empty()) return;
    std::vector<Table> imported;
    const auto suffix = extension(file);
    if (suffix == L".xml" || suffix == L".pzfx" || suffix == L".pzt" || suffix == L".pzf") imported = import_prism(file);
    else {
        const auto kinds = table_kinds();
        const std::vector<std::wstring> delimiters{L"Automático", L"Tabulação", L"Ponto e vírgula", L"Vírgula"};
        const auto options = form(hwnd, font, L"Importar tabela",
            {{L"Nome", file.stem().wstring()}, {L"Formato", L"Colunas", kinds},
             {L"Separador", delimiters.front(), delimiters}, {L"Tem cabeçalho", L"Sim", {L"Sim", L"Não"}}}, 1);
        if (!options) return;
        const std::array<wchar_t, 4> marks{0, L'\t', L';', L','};
        imported.push_back(import_delimited(file, options->front(), static_cast<TableKind>(index_of(kinds, options->at(1))),
            options->at(3) == L"Sim", marks[index_of(delimiters, options->at(2))]));
    }
    checkpoint();
    table_index = static_cast<int>(project.tables.size());
    for (auto& t : imported) { t.id = project.id(); project.tables.push_back(std::move(t)); }
    row = col = 0;
    switch_pane(Data, 0);
    refresh_table_list();
    refresh();
    if (table()) start_row_highlight(0, std::min<std::size_t>(table()->rows.size(), 50));
    set_status(std::to_wstring(imported.size()) + L" tabela(s) importada(s) · " + file.filename().wstring());
}

void App::execute_batch() {
    const auto file = choose_file(hwnd, false, L"Script de lote (.pzc)\0*.pzc\0Texto\0*.txt\0\0", L"pzc");
    if (file.empty()) return;
    auto batch = run_script(project, file, path);
    write_script_files(batch);
    if (batch.output) write_script_output(*batch.output);
    if (batch.active_project) {
        if (can_leave()) {
            const bool native = extension(batch.active_file) == L".graphium";
            set_project(std::move(*batch.active_project), native ? batch.active_file : std::filesystem::path());
            if (!batch.active_saved || !native) set_dirty();
        }
    } else if (batch.project_open && batch.project_changed) {
        checkpoint();
        project = std::move(batch.project);
        refresh_table_list();
        refresh();
    }
    auto message = batch.simulations ? std::to_wstring(batch.simulations) +
        (batch.simulations == 1 ? L" simulação regenerada" : L" simulações regeneradas") :
        std::to_wstring(batch.imports) + (batch.imports == 1 ? L" arquivo importado" : L" arquivos importados");
    if (batch.exports) message += L" · " + std::to_wstring(batch.exports) + (batch.exports == 1 ? L" exportação" : L" exportações");
    if (const auto saved = std::ranges::count_if(batch.files, [](const auto& item) {
            return std::holds_alternative<Project>(item.content);
        })) {
        message += L" · " + std::to_wstring(saved) + (saved == 1 ? L" projeto salvo" : L" projetos salvos");
    }
    if (batch.output) message += L" · Saída: " + batch.output->file.wstring();
    set_status(message);
}

void App::export_data() {
    TextRows rows;
    if (pane == Results && !result.headings.empty()) {
        const auto* comparisons = show_comparisons && result.comparisons ? &*result.comparisons : nullptr;
        rows.push_back(comparisons ? comparisons->headings : result.headings);
        const auto& entries = comparisons ? comparisons->rows : result.rows;
        rows.insert(rows.end(), entries.begin(), entries.end());
    } else if (const auto* t = table()) {
        rows.emplace_back();
        for (const auto& c : t->columns) rows.front().push_back(c.name);
        for (const auto& source : t->rows) {
            auto& target = rows.emplace_back();
            for (const auto& cell : source) target.push_back(cell.text);
        }
    }
    if (rows.empty()) return;
    const auto file = choose_file(hwnd, true, L"CSV\0*.csv\0TSV\0*.tsv\0\0", L"csv");
    if (file.empty()) return;
    write_text(file, utf8(format_delimited(rows, extension(file) == L".tsv" ? L'\t' : L',')), true);
    set_status(L"Exportado · " + file.filename().wstring());
}

bool App::store(bool save_as_file) {
    auto target = path;
    if (target.empty() || save_as_file) {
        target = choose_file(hwnd, true, L"Projeto Graphium\0*.graphium\0\0", L"graphium");
        if (target.empty()) return false;
    }
    save_project(target, project);
    path = target;
    dirty = false;
    SetWindowTextW(hwnd, (project.name + L" — Graphium").c_str());
    set_status(L"Projeto salvo · " + path.filename().wstring());
    return true;
}

bool App::can_leave() {
    if (!dirty) return true;
    const auto response = MessageBoxW(hwnd, L"Salvar as alterações do projeto atual?", L"Graphium",
                                      MB_YESNOCANCEL | MB_ICONQUESTION);
    return response == IDNO || (response == IDYES && store(false));
}

Figure App::figure(int width, int height) {
    if (pane == Graphs) {
        if (const auto* graph = project.find_graph(record_id)) return draw_graph(project, *graph, width, height);
    } else if (pane == Layouts) {
        for (const auto& layout : project.layouts) if (layout.id == record_id) return draw_layout(project, layout, width, height);
    }
    return {width, height, {{Shape::Kind::text, 30, 28, 0, 0, muted,
        pane == Graphs ? L"Crie um gráfico vinculado à tabela." : L"Crie um painel com os gráficos do projeto.", 16}}};
}

void App::handle(int id) {
    const auto confirm = [&](const wchar_t* message) {
        return MessageBoxW(hwnd, message, L"Graphium", MB_YESNO | MB_ICONQUESTION | MB_DEFBUTTON2) == IDYES;
    };
    switch (id) {
    case Command::new_project: if (can_leave()) set_project(Project{}); break;
    case Command::example: if (can_leave()) set_project(example_project()); break;
    case Command::open_project:
        if (can_leave()) {
            const auto file = choose_file(hwnd, false, L"Projeto Graphium\0*.graphium\0\0", L"graphium");
            if (!file.empty()) set_project(load_project(file), file);
        }
        break;
    case Command::save: store(false); break;
    case Command::save_as: store(true); break;
    case Command::quit: SendMessageW(hwnd, WM_CLOSE, 0, 0); break;
    case Command::import_file: import_data(); break;
    case Command::execute_script: execute_batch(); break;
    case Command::undo:
    case Command::redo: {
        auto& from = id == Command::undo ? history : future;
        auto& to = id == Command::undo ? future : history;
        if (!from.empty()) {
            to.push_back(std::move(project));
            project = std::move(from.back());
            from.pop_back();
            set_dirty();
            refresh_table_list();
            refresh();
        }
        break;
    }
    case Command::add_table: configure_table(false); break;
    case Command::rename_table: configure_table(true); break;
    case Command::duplicate_table:
    case Command::duplicate_family:
        if (table()) {
            const auto source = table()->id;
            checkpoint();
            const auto copied = project.duplicate_table(source, id == Command::duplicate_family, L"Cópia de ");
            table_index = static_cast<int>(project.find_table(copied) - project.tables.data());
            row = col = 0;
            switch_pane(Data, 0);
            refresh_table_list();
            refresh();
        }
        break;
    case Command::transform_table: configure_transform(false); break;
    case Command::edit_transform: configure_transform(true); break;
    case Command::simulate_data: configure_simulation(false); break;
    case Command::regenerate_data: regenerate_current_simulation(); break;
    case Command::util_transpose: utility_transpose(); break;
    case Command::util_sort: utility_sort(); break;
    case Command::util_reverse: utility_reverse(); break;
    case Command::util_prune: utility_prune(); break;
    case Command::util_remove_baseline: utility_remove_baseline(); break;
    case Command::util_create_series: utility_create_series(); break;
    case Command::clean_outliers: generate_clean_outliers_table(); break;
    case Command::customize_presets: configure_presets(); break;
    case Command::show_tutorials: open_tutorials(); break;
    case Command::add_column: configure_column(false); break;
    case Command::edit_column: configure_column(true); break;
    case Command::delete_table:
        if (table() && confirm(L"Excluir a tabela, as transformações derivadas e os resultados e gráficos vinculados?")) {
            checkpoint();
            project.remove_table(table()->id);
            table_index = 0;
            refresh_table_list(); refresh();
        }
        break;
    case Command::delete_column:
        require_editable_table();
        if (table() && table()->columns.size() > 1 && confirm(L"Excluir a coluna e as análises que a usam?")) {
            checkpoint();
            project.remove_column(*table(), col);
            refresh();
        }
        break;
    case Command::delete_row:
        require_editable_table();
        if (table() && row < table()->rows.size() && confirm(L"Excluir a linha selecionada?")) {
            checkpoint(true); table()->rows.erase(table()->rows.begin() + row); refresh();
        }
        break;
    case Command::exclude_cell:
        require_editable_table();
        if (table() && !table()->at(row, col).text.empty()) {
            checkpoint(true); auto& cell = table()->edit(row, col); cell.excluded = !cell.excluded; refresh();
            start_row_highlight(row, row + 1);
        }
        break;
    case Command::edit_cell: apply(); break;
    case Command::copy_cells: clipboard(true, false); break;
    case Command::paste_cells: clipboard(false, false); break;
    case Command::paste_transpose: clipboard(false, true); break;
    case Command::add_analysis: configure_analysis(nullptr); break;
    case Command::add_graph: configure_graph(nullptr); break;
    case Command::add_layout: configure_layout(nullptr); break;
    case Command::edit_item:
        if (!record_id) break;
        if (pane == Results) configure_analysis(project.find_analysis(record_id));
        if (pane == Graphs) configure_graph(project.find_graph(record_id));
        if (pane == Layouts) for (const auto& l : project.layouts) if (l.id == record_id) { configure_layout(&l); break; }
        break;
    case Command::delete_item:
        if (!record_id || !confirm(L"Excluir o item selecionado?")) break;
        checkpoint();
        if (pane == Results) project.remove_analysis(record_id);
        if (pane == Graphs) project.remove_graph(record_id);
        if (pane == Layouts) std::erase_if(project.layouts, [&](const auto& l) { return l.id == record_id; });
        refresh();
        break;
    case Command::export_csv: export_data(); break;
    case Command::export_pzfx: {
        const auto target = choose_file(hwnd, true, L"XML científico (.pzfx)\0*.pzfx\0\0", L"pzfx");
        if (!target.empty()) {
            export_prism_xml(target, project);
            set_status(L"Projeto exportado para XML (.pzfx) · " + target.filename().wstring());
        }
        break;
    }
    case Command::toggle_comparisons:
        if (pane == Results && result.comparisons) if (const auto* analysis = project.find_analysis(record_id)) {
            show_comparisons = !show_comparisons;
            show_analysis(*analysis);
        }
        break;
    case Command::export_figure:
        if ((pane == Graphs || pane == Layouts) && record_id) {
            const auto file = choose_file(hwnd, true,
                L"PNG\0*.png\0SVG\0*.svg\0JPEG\0*.jpg;*.jpeg\0BMP\0*.bmp\0TIFF\0*.tif;*.tiff\0\0", L"png");
            if (!file.empty()) {
                const auto f = figure(1200, 760);
                const auto suffix = extension(file);
                if (suffix == L".svg") export_svg(file, f);
                else if (suffix == L".bmp") export_raster(file, f, RasterFormat::bmp);
                else if (suffix == L".jpg" || suffix == L".jpeg") export_raster(file, f, RasterFormat::jpeg);
                else if (suffix == L".tif" || suffix == L".tiff") export_raster(file, f, RasterFormat::tiff);
                else if (suffix == L".png") export_png(file, f);
                else throw std::runtime_error("Escolha uma extensão PNG, SVG, JPEG, BMP ou TIFF.");
                set_status(L"Figura exportada · " + file.filename().wstring());
            }
        }
        break;
    case Command::about:
        MessageBoxW(hwnd, L"Graphium 1.2.1\nAnálise de dados e figuras científicas\nImplementação nativa em C++20.",
                    L"Sobre Graphium", MB_OK | MB_ICONINFORMATION);
        break;
    case view_data: case view_results: case view_graphs: case view_layouts:
        switch_pane(static_cast<Pane>(id - view_data), 0);
        refresh();
        break;
    }
}

LRESULT CALLBACK main_proc(HWND hwnd, UINT event, WPARAM w, LPARAM l) {
    if (event == WM_NCCREATE) {
        const auto data = reinterpret_cast<CREATESTRUCTW*>(l)->lpCreateParams;
        auto* app = static_cast<App*>(data);
        app->hwnd = hwnd;
        SetWindowLongPtrW(hwnd, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(app));
        enable_rounded_window(hwnd);
    }
    auto* app = reinterpret_cast<App*>(GetWindowLongPtrW(hwnd, GWLP_USERDATA));
    if (!app) return DefWindowProcW(hwnd, event, w, l);
    try {
        switch (event) {
        case WM_CREATE: app->initialize(); return 0;
        case WM_SIZE: if (app->brand) app->resize(); return 0;
        case WM_GETMINMAXINFO:
            reinterpret_cast<MINMAXINFO*>(l)->ptMinTrackSize = {890, 560};
            return 0;
        case WM_TIMER:
            if (w == App::animation_timer_id) {
                const auto now = GetTickCount64();
                const bool nav_was = app->animations.nav_indicator.active;
                const bool hov_was = app->animations.hover_tint.active;
                const bool chart_was = app->animations.chart_reveal.active;
                const bool tbl_was = app->animations.table_highlight.active;
                const bool still = app->animations.tick(now);
                if (nav_was || hov_was) InvalidateRect(app->navigation, nullptr, FALSE);
                if (chart_was && (app->pane == Graphs || app->pane == Layouts)) InvalidateRect(app->canvas, nullptr, FALSE);
                if (tbl_was && app->pane == Data && app->animations.highlight_row_end > app->animations.highlight_row_begin) {
                    const int item_count = ListView_GetItemCount(app->report);
                    if (item_count > 0) {
                        const int first = std::clamp(static_cast<int>(app->animations.highlight_row_begin), 0, item_count - 1);
                        const int last = std::clamp(static_cast<int>(app->animations.highlight_row_end - 1), 0, item_count - 1);
                        if (first <= last) ListView_RedrawItems(app->report, first, last);
                    }
                }
                if (!still && app->timer_running) {
                    KillTimer(hwnd, App::animation_timer_id);
                    app->timer_running = false;
                }
                return 0;
            }
            break;
        case WM_ERASEBKGND: {
            RECT area{};
            GetClientRect(hwnd, &area);
            const auto dc = reinterpret_cast<HDC>(w);
            const LONG rw = app->ui_metrics().rail_width;
            FillRect(dc, &area, app->bg);
            const RECT rail_area{0, 0, rw, area.bottom};
            FillRect(dc, &rail_area, app->sidebar);
            fill(dc, {rw - 1, 0, rw, area.bottom}, rule);
            fill(dc, {18, 142, rw - 18, 143}, rule);
            fill(dc, {rw + 24, 119, area.right - 24, 120}, rule);
            fill(dc, {rw + 24, area.bottom - 37, area.right - 24, area.bottom - 36}, rule);
            outline(dc, {rw + 23, 179, area.right - 23, area.bottom - 40}, rule);
            return 1;
        }
        case WM_DRAWITEM: {
            const auto* item = reinterpret_cast<DRAWITEMSTRUCT*>(l);
            if (item && (item->CtlType == ODT_BUTTON || item->hwndItem == app->table_list || item->hwndItem == app->navigation)) {
                app->draw_control(*item);
                return TRUE;
            }
            break;
        }
        case WM_CTLCOLORSTATIC:
        case WM_CTLCOLORLISTBOX: {
            const auto child = reinterpret_cast<HWND>(l);
            const auto dc = reinterpret_cast<HDC>(w);
            const bool side = child == app->brand || child == app->project_label || child == app->table_list ||
                              child == app->table_section;
            SetTextColor(dc, child == app->brand ? accent : child == app->table_label || child == app->table_section ? ink : muted);
            SetBkColor(dc, side ? rail : paper);
            return reinterpret_cast<LRESULT>(side ? app->sidebar : app->bg);
        }
        case WM_COMMAND:
            if (LOWORD(w) == tables_control && HIWORD(w) == LBN_SELCHANGE) {
                app->table_index = static_cast<int>(SendMessageW(app->table_list, LB_GETCURSEL, 0, 0));
                app->row = app->col = 0;
                app->record_id = 0;
                if (app->pane == Layouts) app->switch_pane(Data, 0);
                if (app->pane == Graphs) app->start_chart_animation();
                app->refresh();
            } else if (LOWORD(w) == records_control && HIWORD(w) == CBN_SELCHANGE) {
                const auto i = SendMessageW(app->record_list, CB_GETCURSEL, 0, 0);
                if (i >= 0 && static_cast<std::size_t>(i) < app->record_ids.size()) {
                    app->record_id = app->record_ids[i];
                    if (app->pane == Graphs || app->pane == Layouts) app->start_chart_animation();
                    app->select_record();
                }
            } else if (LOWORD(w) != cell_control) app->handle(LOWORD(w));
            return 0;
        case WM_NOTIFY: {
            const auto header = reinterpret_cast<NMHDR*>(l);
            if (header->hwndFrom == app->navigation && header->code == TCN_SELCHANGE) {
                const auto tab = TabCtrl_GetCurSel(app->navigation);
                if (tab >= Data && tab <= Layouts) app->handle(view_data + tab);
                return 0;
            }
            if (header->hwndFrom == app->report && header->code == LVN_GETDISPINFOW) {
                auto* disp = reinterpret_cast<NMLVDISPINFOW*>(l);
                if ((disp->item.mask & LVIF_TEXT) && disp->item.pszText && disp->item.cchTextMax > 0 &&
                    disp->item.iItem >= 0 && disp->item.iSubItem >= 0) {
                    std::wstring value;
                    const auto r = static_cast<std::size_t>(disp->item.iItem);
                    const auto c = static_cast<std::size_t>(disp->item.iSubItem);
                    if (app->pane == Data) {
                        if (const auto* t = app->table()) {
                            if (c == 0) value = std::to_wstring(r + 1);
                            else if (c - 1 < t->columns.size()) {
                                const auto& cell = t->at(r, c - 1);
                                value = (cell.excluded ? L"× " : L"") + cell.text;
                            }
                        }
                    } else if (app->pane == Results) {
                        if (r < app->grid_rows.size() && c < app->grid_rows[r].size()) {
                            value = app->grid_rows[r][c];
                        }
                    }
                    const std::size_t cap = static_cast<std::size_t>(disp->item.cchTextMax - 1);
                    const std::size_t n = std::min(value.size(), cap);
                    if (n > 0) std::wmemcpy(disp->item.pszText, value.data(), n);
                    disp->item.pszText[n] = L'\0';
                }
                return 0;
            }
            if (header->hwndFrom == app->report && header->code == NM_CUSTOMDRAW) {
                return app->draw_grid(*reinterpret_cast<NMLVCUSTOMDRAW*>(l));
            }
            if (app->pane != Data || app->refreshing || header->hwndFrom != app->report) break;
            if (header->code == NM_CLICK || header->code == NM_DBLCLK) {
                const auto selected = reinterpret_cast<NMITEMACTIVATE*>(l);
                if (selected->iItem >= 0) {
                    app->row = selected->iItem;
                    if (selected->iSubItem > 0) app->col = selected->iSubItem - 1;
                    app->update_cell();
                    ListView_RedrawItems(app->report, selected->iItem, selected->iItem);
                    if (header->code == NM_DBLCLK) {
                        SetFocus(app->cell_edit);
                        SendMessageW(app->cell_edit, EM_SETSEL, 0, -1);
                    }
                }
            } else if (header->code == LVN_ITEMCHANGED) {
                const auto change = reinterpret_cast<NMLISTVIEW*>(l);
                if (change->iItem >= 0 && (change->uNewState & LVIS_SELECTED) && !(change->uOldState & LVIS_SELECTED)) {
                    app->row = change->iItem;
                    app->update_cell();
                }
            }
            break;
        }
        case WM_CLOSE: if (app->can_leave()) DestroyWindow(hwnd); return 0;
        case WM_DESTROY:
            if (app->timer_running) {
                KillTimer(hwnd, App::animation_timer_id);
                app->timer_running = false;
            }
            for (auto* f : {&app->font, &app->bold, &app->large, &app->display_font}) {
                if (*f) { DeleteObject(*f); *f = nullptr; }
            }
            for (auto* b : {&app->bg, &app->sidebar}) {
                if (*b) { DeleteObject(*b); *b = nullptr; }
            }
            if (app->grid_images) {
                ImageList_Destroy(app->grid_images);
                app->grid_images = nullptr;
            }
            PostQuitMessage(0);
            return 0;
        }
    } catch (const std::exception& e) {
        app->refreshing = false;
        error(hwnd, e.what());
        return 0;
    }
    return DefWindowProcW(hwnd, event, w, l);
}

void register_class(HINSTANCE instance, WNDPROC wndproc, const wchar_t* name, HBRUSH color) {
    WNDCLASSEXW cls{};
    cls.cbSize = sizeof(cls);
    cls.lpfnWndProc = wndproc;
    cls.hInstance = instance;
    cls.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    const auto app_icon = LoadIconW(instance, MAKEINTRESOURCEW(1));
    cls.hIcon = app_icon ? app_icon : LoadIconW(nullptr, IDI_APPLICATION);
    cls.hIconSm = cls.hIcon;
    cls.hbrBackground = color;
    cls.lpszClassName = name;
    if (!RegisterClassExW(&cls)) throw std::runtime_error("Não foi possível registrar a janela.");
}

int start(HINSTANCE instance, int show, const wchar_t* cli) {
    if (const auto user32 = GetModuleHandleW(L"user32.dll")) {
        using DpiFn = BOOL(WINAPI*)(HANDLE);
        if (const auto set_dpi = reinterpret_cast<DpiFn>(reinterpret_cast<void*>(GetProcAddress(user32, "SetProcessDpiAwarenessContext")))) {
            set_dpi(reinterpret_cast<HANDLE>(-4)); // DPI_AWARENESS_CONTEXT_PER_MONITOR_AWARE_V2
        }
    }
    CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED);
    std::vector<std::wstring> arguments;
    if (cli && *cli) {
        int count = 0;
        if (auto argv = CommandLineToArgvW(GetCommandLineW(), &count)) {
            for (int i = 1; i < count; ++i) arguments.emplace_back(argv[i]);
            LocalFree(argv);
        }
    }
    if (!arguments.empty() && arguments[0] == L"--script") {
        if (AttachConsole(ATTACH_PARENT_PROCESS)) {
            std::FILE* dummy = nullptr;
            freopen_s(&dummy, "CONOUT$", "w", stdout);
            freopen_s(&dummy, "CONOUT$", "w", stderr);
        }
        int status = 0;
        Gdiplus::GdiplusStartupInput graphics;
        ULONG_PTR graphics_token = 0;
        try {
            if (arguments.size() < 2 || arguments.size() > 4) {
                throw std::runtime_error("Uso: Graphium.exe --script roteiro.pzc [modelo.graphium [saida.graphium]]");
            }
            if (Gdiplus::GdiplusStartup(&graphics_token, &graphics, nullptr) != Gdiplus::Ok) {
                throw std::runtime_error("Não foi possível iniciar o GDI+ para exportar figuras.");
            }
            std::optional<Project> model;
            std::filesystem::path project_file;
            if (arguments.size() >= 3) {
                project_file = arguments[2];
                model = load_project(project_file);
            }
            const auto result = run_script(std::move(model), arguments[1], project_file);
            if (result.unsaved_table && arguments.size() != 4) {
                throw std::runtime_error("Informe um projeto de saída ou use Save para gravar a tabela produzida pelo roteiro.");
            }
            if (result.active_project && !result.active_saved) {
                throw std::runtime_error("O roteiro terminou com alterações não salvas em um projeto aberto por Open. Use Save.");
            }
            write_script_files(result);
            if (arguments.size() == 4) write_script_project(result, arguments[1], project_file, arguments[3]);
            if (result.output) write_script_output(*result.output);
        } catch (const std::exception& error) {
            std::fputs(error.what(), stderr);
            std::fputc('\n', stderr);
            status = 1;
        }
        if (graphics_token) Gdiplus::GdiplusShutdown(graphics_token);
        CoUninitialize();
        return status;
    }
    Gdiplus::GdiplusStartupInput startup;
    ULONG_PTR gdiplus = 0;
    if (Gdiplus::GdiplusStartup(&gdiplus, &startup, nullptr) != Gdiplus::Ok) {
        CoUninitialize();
        return 1;
    }
    INITCOMMONCONTROLSEX controls{sizeof(controls), ICC_LISTVIEW_CLASSES | ICC_STANDARD_CLASSES | ICC_TAB_CLASSES};
    InitCommonControlsEx(&controls);
    int exit_code = 0;
    try {
        register_class(instance, main_proc, window_class, nullptr);
        register_class(instance, canvas_proc, canvas_class, nullptr);
        register_class(instance, form_proc, dialog_class, reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        register_class(instance, method_proc, method_class, reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        register_class(instance, table_picker_proc, table_picker_class, reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        register_class(instance, tutorial_browser_proc, tutorial_browser_class,
                       reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        register_class(instance, tutorial_detail_proc, tutorial_detail_class, reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        App app;
        const auto hwnd = CreateWindowExW(0, window_class, L"Graphium", WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
            CW_USEDEFAULT, CW_USEDEFAULT, 1220, 815, nullptr, nullptr, instance, &app);
        if (!hwnd) throw std::runtime_error("Não foi possível abrir a janela.");
        if (!arguments.empty()) {
            const std::filesystem::path file(arguments.front());
            try { app.set_project(load_project(file), file); }
            catch (const std::exception& e) { error(hwnd, e.what()); }
        }
        ShowWindow(hwnd, show);
        UpdateWindow(hwnd);
        ACCEL shortcuts[] = {
            {FVIRTKEY | FCONTROL, 'N', new_project}, {FVIRTKEY | FCONTROL, 'O', open_project},
            {FVIRTKEY | FCONTROL, 'S', save}, {FVIRTKEY | FCONTROL, 'I', import_file},
            {FVIRTKEY | FCONTROL, 'Z', undo}, {FVIRTKEY | FCONTROL, 'Y', redo},
            {FVIRTKEY | FCONTROL, 'C', copy_cells}, {FVIRTKEY | FCONTROL, 'V', paste_cells},
            {FVIRTKEY, VK_F1, show_tutorials}
        };
        const auto accelerators = CreateAcceleratorTableW(shortcuts, std::size(shortcuts));
        MSG msg{};
        while (GetMessageW(&msg, nullptr, 0, 0) > 0) {
            if (msg.message == WM_KEYDOWN && msg.hwnd == app.cell_edit && msg.wParam == VK_RETURN) {
                SendMessageW(hwnd, WM_COMMAND, edit_cell, 0);
            } else if (msg.hwnd == app.cell_edit && msg.message == WM_KEYDOWN && GetKeyState(VK_CONTROL) < 0 &&
                (msg.wParam == 'C' || msg.wParam == 'V' || msg.wParam == 'Z')) {
                TranslateMessage(&msg);
                DispatchMessageW(&msg);
            } else if (msg.hwnd == app.report && app.pane == Data && msg.message == WM_KEYDOWN &&
                       (msg.wParam == VK_LEFT || msg.wParam == VK_RIGHT) && app.table()) {
                const auto count = app.table()->columns.size();
                if (msg.wParam == VK_LEFT && app.col > 0) --app.col;
                if (msg.wParam == VK_RIGHT && app.col + 1 < count) ++app.col;
                app.update_cell();
                RECT cell{}, grid{};
                GetClientRect(app.report, &grid);
                if (ListView_GetSubItemRect(app.report, static_cast<int>(app.row), static_cast<int>(app.col + 1),
                                           LVIR_BOUNDS, &cell)) {
                    if (cell.left < 0) ListView_Scroll(app.report, cell.left, 0);
                    else if (cell.right > grid.right) ListView_Scroll(app.report, cell.right - grid.right, 0);
                }
                ListView_RedrawItems(app.report, static_cast<int>(app.row), static_cast<int>(app.row));
            } else if (msg.message == WM_KEYDOWN && msg.wParam == VK_TAB && IsDialogMessageW(hwnd, &msg)) {
                continue;
            } else if (!TranslateAcceleratorW(hwnd, accelerators, &msg)) {
                TranslateMessage(&msg);
                DispatchMessageW(&msg);
            }
        }
        DestroyAcceleratorTable(accelerators);
        exit_code = static_cast<int>(msg.wParam);
    } catch (const std::exception& e) {
        error(nullptr, e.what());
        exit_code = 1;
    }
    Gdiplus::GdiplusShutdown(gdiplus);
    CoUninitialize();
    return exit_code;
}

}
}

int WINAPI wWinMain(HINSTANCE instance, HINSTANCE, wchar_t* cli, int show) {
    return graphium::start(instance, show, cli);
}
