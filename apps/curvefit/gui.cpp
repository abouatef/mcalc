// curvefit-gui: click points on a graph and see the polynomial through them.
//
//   curvefit-gui [points.csv]
//
// Left click on the graph adds a point, dragging a point moves it, right click on a point
// deletes it. Mouse wheel zooms, dragging empty space pans, double click fits the view.
#include "curvefit.hpp"

#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <implot.h>

#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using curvefit::Point;

enum Mode { THROUGH_ALL, BEST_FIT, LINE, TYPED };

// Highest degree the box accepts. Past about 20 the curve swings wildly between points and the
// fit starts to lose accuracy, but the number of points is what really limits it.
constexpr int max_degree = 30;

struct App {
    // Example to start from. Not symmetric around x = 0, so each degree from 0 to 5 gives a
    // visibly different curve (with x = -6, -3, 0, 3, 6 the best cubic had no x^3 term).
    std::vector<Point> pts{{-6, -4}, {-4, 2}, {-1.5, 3}, {1, 0.5}, {3.5, 2.5}, {6, 1}};
    std::vector<std::vector<Point>> undo;
    int mode = THROUGH_ALL;
    int degree = 2;
    char typed[256] = "0.1 0 -2 1"; // highest power first
    char path[512] = "points.csv";
    bool show_coords = false;
    bool fit_view = false;
    std::string message;
    bool message_is_error = false;

    // Mouse press inside the plot, to tell a click (add a point) from a drag (pan).
    bool pressed_in_plot = false;
    ImVec2 press_pos{};
    bool dragging_point = false;

    void remember() {
        undo.push_back(pts);
        if (undo.size() > 200) undo.erase(undo.begin());
    }
    void say(const std::string& m, bool error = false) { message = m, message_is_error = error; }
};

// Coefficients typed highest power first ("1 -3 2" is x^2 - 3x + 2); returned lowest first.
bool parse_typed(const char* text, std::vector<double>& coeffs) {
    std::istringstream is(text);
    std::vector<double> c;
    for (std::string w; is >> w;) {
        for (char& ch : w)
            if (ch == ',') ch = ' ';
        std::istringstream ws(w);
        double v;
        while (ws >> v) c.push_back(v);
        if (!ws.eof()) return false;
    }
    if (c.empty()) return false;
    coeffs.assign(c.rbegin(), c.rend());
    return true;
}

void load(App& app, const char* path) {
    std::ifstream f(path);
    if (!f) return app.say(std::string("cannot open ") + path, true);
    try {
        auto p = curvefit::read_points(f);
        app.remember();
        app.pts = std::move(p);
        app.fit_view = true;
        app.say("loaded " + std::to_string(app.pts.size()) + " points from " + path);
    } catch (const std::exception& e) {
        app.say(std::string(path) + ": " + e.what(), true);
    }
}

void save(App& app, const char* path) {
    std::ofstream f(path);
    if (!f) return app.say(std::string("cannot write ") + path, true);
    curvefit::write_points(f, app.pts);
    app.say("saved " + std::to_string(app.pts.size()) + " points to " + path);
}

void controls(App& app, const std::vector<double>& coeffs, const curvefit::Fit* fit, const std::string& problem) {
    ImGui::TextWrapped("Click the graph to add a point. Drag a point to move it, right-click it to delete it. "
                       "Wheel: zoom. Drag empty space: pan. Double-click: fit the view.");
    ImGui::Separator();
    ImGui::RadioButton("Through every point", &app.mode, THROUGH_ALL);
    ImGui::RadioButton("Best fit of degree", &app.mode, BEST_FIT);
    if (app.mode == BEST_FIT) {
        ImGui::SameLine();
        ImGui::SetNextItemWidth(-1);
        // A typed number with -/+ buttons. Not capped at points - 1: if there are too few points,
        // the fit says so in plain words, and the chosen degree is kept when points are deleted.
        ImGui::InputInt("##degree", &app.degree);
        app.degree = std::clamp(app.degree, 0, max_degree);
    }
    ImGui::RadioButton("Best straight line", &app.mode, LINE);
    ImGui::RadioButton("Plot a polynomial I type", &app.mode, TYPED);
    if (app.mode == TYPED) {
        ImGui::SetNextItemWidth(-1);
        ImGui::InputText("##typed", app.typed, sizeof app.typed);
        ImGui::TextDisabled("coefficients, highest power first");
    }
    ImGui::Separator();

    if (!problem.empty()) {
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.45f, 0.4f, 1));
        ImGui::TextWrapped("%s", problem.c_str());
        ImGui::PopStyleColor();
    } else {
        const std::string eq = curvefit::equation(coeffs, 6);
        ImGui::PushTextWrapPos(0);
        ImGui::TextUnformatted(eq.c_str());
        ImGui::PopTextWrapPos();
        if (ImGui::SmallButton("Copy equation")) ImGui::SetClipboardText(eq.c_str());
        if (fit) {
            if (app.mode == THROUGH_ALL) ImGui::Text("Passes through all %zu points", app.pts.size());
            else ImGui::Text("RMS distance from the points: %.4g", fit->poly->rms_error());
            if (const auto note = curvefit::lower_degree_note(coeffs, fit->degree); !note.empty()) {
                ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.8f, 0.35f, 1));
                ImGui::TextWrapped("%s", note.c_str());
                ImGui::PopStyleColor();
            }
        }
        const auto roots = curvefit::real_roots(coeffs);
        if (!roots.empty()) {
            std::string r = "Crosses y = 0 at x =";
            for (std::size_t k = 0; k < roots.size() && k < 8; ++k) {
                char b[32];
                std::snprintf(b, sizeof b, " %.4g", roots[k]);
                r += b;
            }
            ImGui::TextWrapped("%s", r.c_str());
        }
    }
    ImGui::Separator();

    if (ImGui::Button("Undo") || (ImGui::GetIO().KeyCtrl && ImGui::IsKeyPressed(ImGuiKey_Z))) {
        if (!app.undo.empty()) app.pts = app.undo.back(), app.undo.pop_back();
    }
    ImGui::SameLine();
    if (ImGui::Button("Clear")) app.remember(), app.pts.clear();
    ImGui::SameLine();
    if (ImGui::Button("Fit view")) app.fit_view = true;
    ImGui::SameLine();
    ImGui::Checkbox("Coordinates", &app.show_coords);

    ImGui::SetNextItemWidth(-110);
    ImGui::InputText("##path", app.path, sizeof app.path);
    ImGui::SameLine();
    if (ImGui::Button("Load")) load(app, app.path);
    ImGui::SameLine();
    if (ImGui::Button("Save")) save(app, app.path);
    if (!app.message.empty()) {
        ImGui::PushStyleColor(ImGuiCol_Text, app.message_is_error ? ImVec4(1.0f, 0.45f, 0.4f, 1) : ImVec4(0.6f, 0.85f, 0.6f, 1));
        ImGui::TextWrapped("%s", app.message.c_str());
        ImGui::PopStyleColor();
    }

    ImGui::Separator();
    ImGui::Text("Points (%zu)", app.pts.size());
    if (ImGui::BeginTable("pts", 3, ImGuiTableFlags_ScrollY | ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV)) {
        ImGui::TableSetupColumn("x");
        ImGui::TableSetupColumn("y");
        ImGui::TableSetupColumn("", ImGuiTableColumnFlags_WidthFixed, 24);
        ImGui::TableSetupScrollFreeze(0, 1);
        ImGui::TableHeadersRow();
        int remove = -1;
        for (int k = 0; k < static_cast<int>(app.pts.size()); ++k) {
            ImGui::PushID(k);
            ImGui::TableNextRow();
            ImGui::TableNextColumn();
            ImGui::SetNextItemWidth(-1);
            double x = app.pts[k].x, y = app.pts[k].y;
            if (ImGui::InputDouble("##x", &x, 0, 0, "%.6g")) app.remember(), app.pts[k].x = x;
            ImGui::TableNextColumn();
            ImGui::SetNextItemWidth(-1);
            if (ImGui::InputDouble("##y", &y, 0, 0, "%.6g")) app.remember(), app.pts[k].y = y;
            ImGui::TableNextColumn();
            if (ImGui::SmallButton("x")) remove = k;
            ImGui::PopID();
        }
        if (remove >= 0) app.remember(), app.pts.erase(app.pts.begin() + remove);
        ImGui::EndTable();
    }
}

void graph(App& app, const std::vector<double>& coeffs, const curvefit::Fit* fit, bool have_curve) {
    if (app.fit_view) ImPlot::SetNextAxesToFit(), app.fit_view = false;
    if (!ImPlot::BeginPlot("##graph", ImVec2(-1, -1), ImPlotFlags_NoMenus | ImPlotFlags_NoLegend | ImPlotFlags_Crosshairs))
        return;
    ImPlot::SetupAxes("x", "y");
    ImPlot::SetupAxesLimits(-10, 10, -10, 10, ImPlotCond_Once); // the old program's view

    const ImPlotRect lim = ImPlot::GetPlotLimits();
    if (have_curve) {
        constexpr int N = 801;
        static double xs[N], ys[N];
        const double x0 = lim.X.Min, x1 = lim.X.Max;
        for (int k = 0; k < N; ++k) {
            xs[k] = x0 + (x1 - x0) * k / (N - 1);
            ys[k] = fit ? (*fit)(xs[k]) : mc::polyval(coeffs, xs[k]);
        }
        ImPlotSpec line;
        line.LineColor = ImVec4(0.30f, 0.75f, 0.95f, 1);
        line.LineWeight = 2.5f;
        line.Flags = ImPlotItemFlags_NoFit; // "fit view" fits the points, not the curve's far ends
        ImPlot::PlotLine("curve", xs, ys, N, line);
    }

    // Points: drag to move, right click to delete.
    bool any_hovered = false, any_held = false;
    int remove = -1;
    for (int k = 0; k < static_cast<int>(app.pts.size()); ++k) {
        double x = app.pts[k].x, y = app.pts[k].y;
        bool clicked = false, hovered = false, held = false;
        const bool moved = ImPlot::DragPoint(k, &x, &y, ImVec4(1.0f, 0.75f, 0.2f, 1), 6, ImPlotDragToolFlags_None,
                                             &clicked, &hovered, &held);
        if (held && !app.dragging_point) app.remember(), app.dragging_point = true;
        if (moved) app.pts[k] = {x, y};
        any_hovered |= hovered;
        any_held |= held;
        if (hovered && ImGui::IsMouseClicked(ImGuiMouseButton_Right)) remove = k;
        if (app.show_coords) {
            char b[64];
            std::snprintf(b, sizeof b, "(%.3g, %.3g)", app.pts[k].x, app.pts[k].y);
            ImPlot::PlotText(b, app.pts[k].x, app.pts[k].y, ImVec2(0, -16));
        }
    }
    if (!any_held) app.dragging_point = false;
    if (remove >= 0) app.remember(), app.pts.erase(app.pts.begin() + remove);

    // A click (press and release without moving) on empty graph adds a point.
    if (ImPlot::IsPlotHovered() && ImGui::IsMouseClicked(ImGuiMouseButton_Left) && !any_hovered) {
        app.pressed_in_plot = true;
        app.press_pos = ImGui::GetMousePos();
    }
    if (app.pressed_in_plot && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
        const ImVec2 m = ImGui::GetMousePos();
        const float dx = m.x - app.press_pos.x, dy = m.y - app.press_pos.y;
        if (dx * dx + dy * dy < 9 && ImPlot::IsPlotHovered()) {
            const ImPlotPoint p = ImPlot::GetPlotMousePos();
            app.remember();
            app.pts.push_back({p.x, p.y});
        }
        app.pressed_in_plot = false;
    }
    ImPlot::EndPlot();
}

void frame(App& app) {
    // Work out what to draw from the current points and mode.
    curvefit::Fit fit;
    std::vector<double> coeffs;
    std::string problem;
    bool have_curve = false;
    if (app.mode == TYPED) {
        if (parse_typed(app.typed, coeffs)) have_curve = true;
        else problem = "type the coefficients as numbers, highest power first (e.g. 1 -3 2 for x^2 - 3x + 2)";
    } else {
        const int deg = app.mode == THROUGH_ALL ? -1 : app.mode == LINE ? 1 : app.degree;
        fit = curvefit::fit(app.pts, deg);
        if (fit) coeffs = curvefit::clean_coefficients(fit.coeffs, fit.xmax), have_curve = true;
        else problem = fit.error;
    }
    const curvefit::Fit* f = fit ? &fit : nullptr;

    const ImGuiViewport* vp = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(vp->WorkPos);
    ImGui::SetNextWindowSize(vp->WorkSize);
    ImGui::Begin("CurveFit", nullptr,
                 ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
                     ImGuiWindowFlags_NoBringToFrontOnFocus);
    const float side = std::max(280.0f, std::min(380.0f, vp->WorkSize.x * 0.3f));
    ImGui::BeginChild("controls", ImVec2(side, 0), ImGuiChildFlags_None);
    controls(app, coeffs, f, problem);
    ImGui::EndChild();
    ImGui::SameLine();
    ImGui::BeginChild("plot", ImVec2(0, 0));
    graph(app, coeffs, f, have_curve);
    ImGui::EndChild();
    ImGui::End();
}

void glfw_error(int code, const char* text) { std::fprintf(stderr, "curvefit-gui: GLFW error %d: %s\n", code, text); }

} // namespace

int main(int argc, char** argv) {
    App app;
    glfwSetErrorCallback(glfw_error);
    if (!glfwInit()) return 1;
#if defined(__APPLE__)
    const char* glsl = "#version 150";
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 2);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
#else
    const char* glsl = "#version 130";
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 0);
#endif
    const float scale = ImGui_ImplGlfw_GetContentScaleForMonitor(glfwGetPrimaryMonitor());
    GLFWwindow* window = glfwCreateWindow(static_cast<int>(1200 * scale), static_cast<int>(760 * scale), "CurveFit",
                                          nullptr, nullptr);
    if (!window) {
        glfwTerminate();
        return 1;
    }
    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();
    ImPlot::GetStyle().FitPadding = ImVec2(0.08f, 0.12f); // "fit view" leaves a margin: no point on the edge
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr; // no imgui.ini next to the program
    ImGui::StyleColorsDark();
    ImGuiStyle& style = ImGui::GetStyle();
    style.FrameRounding = 4;
    style.FontSizeBase = 16;
    io.Fonts->AddFontDefaultVector(); // scalable font, sharp at any size
    style.ScaleAllSizes(scale);
    style.FontScaleDpi = scale;
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init(glsl);

    if (argc > 1) {
        std::snprintf(app.path, sizeof app.path, "%s", argv[1]);
        load(app, argv[1]);
    }

    while (!glfwWindowShouldClose(window)) {
        glfwPollEvents();
        if (glfwGetWindowAttrib(window, GLFW_ICONIFIED)) {
            ImGui_ImplGlfw_Sleep(10);
            continue;
        }
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();
        frame(app);
        ImGui::Render();
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        glfwSwapBuffers(window);
    }

    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImPlot::DestroyContext();
    ImGui::DestroyContext();
    glfwDestroyWindow(window);
    glfwTerminate();
    return 0;
}
