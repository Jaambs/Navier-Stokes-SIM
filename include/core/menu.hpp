#pragma once
#include <cmath>
#include <algorithm>
#include "raylib.h"
#include "grid.hpp"

enum class AppState {
    SETUP,
    RUNNING
};

struct SimConfig {
    Real U_in = Real(1.0);
    Real nu = Real(1.6667e-3);
    bool cyl_active = true;
    bool slip = false;
    bool inject_dye = true;
    Real cyl_size = Real(0.25);
};

// Simple button
inline bool uiButton(Rectangle r, const char* text, Color bg, Color hover_bg, int font_size = 18) {
    Vector2 m = GetMousePosition();
    bool hover = CheckCollisionPointRec(m, r);
    DrawRectangleRec(r, hover ? hover_bg : bg);
    DrawRectangleLinesEx(r, 1.5f, Color{180, 190, 210, 255});

    int tw = MeasureText(text, font_size);
    DrawText(text,
             static_cast<int>(r.x + (r.width - tw) * 0.5f),
             static_cast<int>(r.y + (r.height - font_size) * 0.5f),
             font_size, WHITE);
    return hover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT);
}

// Button number selector
inline void uiFloatStepper(float x, float y, const char* label, const char* val_str,
                           bool& dec_clicked, bool& inc_clicked) {
    DrawText(label, static_cast<int>(x), static_cast<int>(y + 8), 20, LIGHTGRAY);
    dec_clicked = uiButton({x + 280, y, 42, 36}, "-", Color{50, 56, 70, 255}, Color{80, 90, 115, 255}, 22);
    DrawRectangle(static_cast<int>(x + 330), static_cast<int>(y), 150, 36, Color{25, 28, 36, 255});
    DrawRectangleLines(static_cast<int>(x + 330), static_cast<int>(y), 150, 36, GRAY);

    int tw = MeasureText(val_str, 20);
    DrawText(val_str, static_cast<int>(x + 330 + (150 - tw) * 0.5f), static_cast<int>(y + 8), 20, YELLOW);
    inc_clicked = uiButton({x + 488, y, 42, 36}, "+", Color{50, 56, 70, 255}, Color{80, 90, 115, 255}, 22);
}

// Boolean selector
inline void uiToggle(float x, float y, const char* label, bool& value,
                     const char* on_text, const char* off_text) {
    DrawText(label, static_cast<int>(x), static_cast<int>(y + 8), 20, LIGHTGRAY);
    Color bg = value ? Color{38, 120, 75, 255} : Color{120, 50, 50, 255};
    Color hv = value ? Color{50, 150, 95, 255} : Color{150, 65, 65, 255};
    if (uiButton({x + 280, y, 250, 36}, value ? on_text : off_text, bg, hv, 18)) {
        value = !value;
    }
}

// Draw on screen the needed buttons
inline bool drawSetupScreen(SimConfig& cfg, Real diameter, int win_w, int win_h) {
    ClearBackground(Color{18, 20, 26, 255});

    float cx = win_w * 0.5f;
    const char* title = "NAVIER-STOKES 2D SIM (MAC MESH)";
    DrawText(title, static_cast<int>(cx - MeasureText(title, 26) * 0.5f), 28, 26, WHITE);

    // --- 1. Barra de Presets físicos ---
    float py = 74.0f;
    float bw = 190.0f, gap = 14.0f;
    float start_x = cx - (4 * bw + 3 * gap) * 0.5f;

    if (uiButton({start_x, py, bw, 36}, "Estacionary (Re~20)", Color{42, 52, 72, 255}, Color{65, 82, 115, 255}, 15)) {
        cfg = {Real(1.0), Real(0.00833), true, false, true};
    }
    if (uiButton({start_x + (bw + gap), py, bw, 36}, "Von Karman (Re~100)", Color{42, 52, 72, 255}, Color{65, 82, 115, 255}, 15)) {
        cfg = {Real(1.0), Real(0.00167), true, false, true};
    }
    if (uiButton({start_x + 2 * (bw + gap), py, bw, 36}, "Euler (nu=0)", Color{42, 52, 72, 255}, Color{65, 82, 115, 255}, 15)) {
        cfg = {Real(1.0), Real(0.0), true, true, true};
    }
    if (uiButton({start_x + 3 * (bw + gap), py, bw, 36}, "Poiseuille (No cyl.)", Color{42, 52, 72, 255}, Color{65, 82, 115, 255}, 15)) {
        cfg = {Real(1.0), Real(0.05), false, false, true};
    }

    // --- 2. Parameter central panel ---
    float panel_x = cx - 265.0f;
    float y = 135.0f;
    bool dec = false, inc = false;

    //  U_in
    uiFloatStepper(panel_x, y, "Entry velocity (U):", TextFormat("%.2f", cfg.U_in), dec, inc);
    if (dec) cfg.U_in = std::max(Real(0.2), cfg.U_in - Real(0.1));
    if (inc) cfg.U_in = std::min(Real(10.0), cfg.U_in + Real(0.1));
    y += 48.0f;

    //Cyl_size
    uiFloatStepper(panel_x, y, "Cylinder Size (%): ", TextFormat("%.2f", cfg.cyl_size), dec, inc);
    if (dec) cfg.cyl_size = std::max(Real(0.1), cfg.cyl_size - Real(0.05));
    if (inc) cfg.cyl_size = std::min(Real(0.70), cfg.cyl_size + Real(0.05));
    y += 48.0f;

    // Viscosity nu
    uiFloatStepper(panel_x, y, "Viscosity (nu):",
                   (cfg.nu > Real(0.0)) ? TextFormat("%.2e", cfg.nu) : "0.00 (Ideal)", dec, inc);
    if (dec) {
        cfg.nu /= Real(1.5);
        if (cfg.nu < Real(1e-5)) cfg.nu = Real(0.0);
    }
    if (inc) {
        cfg.nu = (cfg.nu <= Real(0.0)) ? Real(1e-4) : std::min(Real(0.2), cfg.nu * Real(1.5));
    }
    y += 48.0f;

    // Toggles
    uiToggle(panel_x, y, "Cylinder:", cfg.cyl_active, "ACTIVE", "DEACTIVATED");
    y += 48.0f;

    uiToggle(panel_x, y, "Slip condition:", cfg.slip, "FREE-SLIP", "NO-SLIP");
    y += 48.0f;

    uiToggle(panel_x, y, "Dye Injection:", cfg.inject_dye, "ACTIVE", "DEACTIVATED");
    y += 54.0f;

    // Indicador dinámico del número de Reynolds resultante
    const char* re_info = (cfg.nu > Real(0.0))
        ? TextFormat("Reynolds: Re = %.1f", (cfg.U_in * diameter) / cfg.nu)
        : "Reynolds: Re = infinite (Euler)";
    DrawText(re_info, static_cast<int>(cx - MeasureText(re_info, 19) * 0.5f), static_cast<int>(y), 19, SKYBLUE);

    // --- 3. Botón de arranque (clic o ENTER) ---
    bool start_clicked = uiButton({cx - 150.0f, static_cast<float>(win_h - 68), 300.0f, 46.0f},
                                  "START SIMULATION [ENTER]",
                                  Color{35, 115, 210, 255}, Color{55, 145, 245, 255}, 19);

    return start_clicked || IsKeyPressed(KEY_ENTER);
}