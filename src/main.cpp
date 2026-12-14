// Objective
// Build a 2D incompressible Navier-Stokes simulation and visualise it with raylib.
// MAC staggered mesh, semi-Lagrangian advection, Gauss-Seidel red-black diffusion,
// multigrid V-cycle for the pressure Poisson equation.
#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <raylib.h>
#include <raymath.h>
#include "core/grid.hpp"
#include "core/menu.hpp"
#include "physics/BC.hpp"
#include "physics/cylinder.hpp"
#include "physics/mouse.hpp"
#include "physics/multigrid.hpp"
#include "physics/solver.hpp"
#include "physics/vorticity.hpp"
#if defined(PLATFORM_WEB)
    #include <emscripten/emscripten.h>
#endif

// ---- window / grid size ----
static const int NX    = 256;
static const int NY    = 128;
static const int SCALE = 7;

enum class ViewMode { DYE, VORTICITY, VELOCITY };

// ---------------------------------------------------------------------------
// All simulation state in one place: the frame function has to be a free
// ---------------------------------------------------------------------------
struct Sim {
    // Mesh and fields (declaration order matters: g must come first)
    Grid g{NX, NY, 1.0f / NY};
    CylinderMask cyl{g};

    MultigridSolver mg{g, cyl};

    FaceX u{g}, un{g};
    FaceY v{g}, vn{g};
    CellField div{g}, p{g}, omega{g}, rhs{g};

    CellField dyeR{g}, dyeR_new{g};
    CellField dyeG{g}, dyeG_new{g};
    CellField dyeB{g}, dyeB_new{g};

    Image     img{};
    Texture2D tex{};

    // Physical parameters (U_in, nu, slip... come from the setup menu)
    Real      U_in     = 1.0f;
    Real      nu       = 0.0167f;
    Real      force    = 15.0f;
    const Real dt      = 1.0f / 60.0f;
    Real      L_ref    = 1.0f / 6.0f;
    Real      sim_time = 0.0f;

    // Equation terms that can be switched on/off at runtime
    bool use_advection  = true;
    bool use_diffusion  = true;
    bool use_projection = true;
    bool slip           = false;
    bool inject_dye     = true;

    ViewMode view = ViewMode::DYE;

    // Strouhal probe (vertical velocity behind the cylinder)
    int  i_probe = 1, j_probe = 1;
    Real prev_v = 0.0f, last_cross_time = 1.0f, strohual = 0.0f;

    AppState  state = AppState::SETUP;
    SimConfig cfg;
};

static Sim S;

// ---------------------------------------------------------------------------
// Reset helpers
// ---------------------------------------------------------------------------
static void resetFluid() {
    std::fill(S.u.a.begin(),    S.u.a.end(),    S.U_in);
    std::fill(S.v.a.begin(),    S.v.a.end(),    0.0f);
    std::fill(S.p.a.begin(),    S.p.a.end(),    0.0f);
    std::fill(S.dyeR.a.begin(), S.dyeR.a.end(), 0.0f);
    std::fill(S.dyeG.a.begin(), S.dyeG.a.end(), 0.0f);
    std::fill(S.dyeB.a.begin(), S.dyeB.a.end(), 0.0f);
    S.prev_v          = 0.0f;
    S.last_cross_time = -1.0f;
    S.strohual        = 0.0f;
}

static void applyConfigAndReset() {
    S.U_in       = S.cfg.U_in;
    S.nu         = S.cfg.nu;
    S.slip       = S.cfg.slip;
    S.inject_dye = S.cfg.inject_dye;

    S.cyl.setActive(S.cfg.cyl_active, S.g.h);
    S.cyl.size = S.cfg.cyl_size;
    S.mg.updateMask(S.cyl);

    S.L_ref   = S.cyl.diameter;
    S.i_probe = static_cast<int>((S.cyl.xc_cyl + 3.0f * S.cyl.diameter) / S.g.h) + 1;
    S.j_probe = S.g.ny / 2 + 1;

    resetFluid();
}

// ---------------------------------------------------------------------------
// Input while the simulation is running
// ---------------------------------------------------------------------------
static void handleRunningInput() {
    if (IsKeyPressed(KEY_R)) resetFluid();

    if (IsKeyPressed(KEY_TAB)) {
        if (S.view == ViewMode::DYE)            S.view = ViewMode::VORTICITY;
        else if (S.view == ViewMode::VORTICITY) S.view = ViewMode::VELOCITY;
        else                                    S.view = ViewMode::DYE;
    }

    // Equation terms
    if (IsKeyPressed(KEY_ONE))   S.use_advection  = !S.use_advection;
    if (IsKeyPressed(KEY_TWO))   S.use_diffusion  = !S.use_diffusion;
    if (IsKeyPressed(KEY_THREE)) S.use_projection = !S.use_projection;
    if (IsKeyPressed(KEY_S))     S.slip           = !S.slip;

    // Viscosity
    if (IsKeyPressed(KEY_O)) S.nu = (S.nu <= 0.0f) ? Real(1e-5) : S.nu * 1.5f;
    if (IsKeyPressed(KEY_P)) S.nu = (S.nu <= Real(1e-7)) ? 0.0f : S.nu / 1.5f;
    if (IsKeyPressed(KEY_I)) S.nu = 0.0f;

    // Brush strength
    if (IsKeyPressed(KEY_K)) S.force = (S.force <= Real(1e-2)) ? 5.0f : S.force * 1.5f;
    if (IsKeyPressed(KEY_L)) S.force = (S.force <= Real(1e-2)) ? S.force : S.force / 1.5f;
    if (IsKeyPressed(KEY_J)) S.force = 15.0f;

    // Cylinder on/off
    if (IsKeyPressed(KEY_C)) {
        S.cyl.setActive(!S.cyl.active, S.g.h);
        S.mg.updateMask(S.cyl);
        if (S.cyl.active) {
            applyCylinderVelocityBC(S.u, S.v, S.cyl, S.slip);
            for (int i = 1; i <= S.g.nx; ++i) {
                for (int j = 1; j <= S.g.ny; ++j) {
                    if (S.cyl.isSolid(i, j)) {
                        S.p(i, j)    = 0.0f;
                        S.dyeR(i, j) = S.dyeG(i, j) = S.dyeB(i, j) = 0.0f;
                    }
                }
            }
        }
    }

    if (IsKeyPressed(KEY_D)) S.inject_dye = !S.inject_dye;
}

// Inlet dye: two thin lines above and below the axis
static void injectInletDye() {
    const int cy         = S.g.ny / 2;
    const int offset     = 5;
    const int half_width = 1;

    for (int j = 1; j <= S.g.ny; ++j) {
        const bool top_line = S.inject_dye && (std::abs(j - (cy + offset)) <= half_width);
        const bool bot_line = S.inject_dye && (std::abs(j - (cy - offset)) <= half_width);

        if (top_line) {
            S.dyeR(1, j) = 0.55f;
            S.dyeG(1, j) = 0.15f;
            S.dyeB(1, j) = 0.85f;
        } else if (bot_line) {
            S.dyeR(1, j) = 0.05f;
            S.dyeG(1, j) = 0.65f;
            S.dyeB(1, j) = 0.35f;
        } else {
            S.dyeR(1, j) = 0.0f;
            S.dyeG(1, j) = 0.0f;
            S.dyeB(1, j) = 0.0f;
        }
    }
}

// ---------------------------------------------------------------------------
// One physics step: forces -> advect -> diffuse -> project -> advect dye
// ---------------------------------------------------------------------------
static void stepSimulation() {
    const Real DOMAIN_W = NX * S.g.h;
    const Real DOMAIN_H = NY * S.g.h;

    // 1. Mouse forces
    if (IsMouseButtonDown(MOUSE_BUTTON_LEFT)) {
        const Vector2 pos   = GetMousePosition();
        const Vector2 delta = GetMouseDelta();

        const Real mx  =  pos.x / (NX * SCALE) * DOMAIN_W;
        const Real my  =  DOMAIN_H * (1.0f - pos.y / (NY * SCALE));
        const Real mdx =  delta.x / (NX * SCALE) * DOMAIN_W * 60.0f;
        const Real mdy = -delta.y / (NY * SCALE) * DOMAIN_H * 60.0f;

        const Real r_col = 0.5f + 0.5f * std::sin(S.sim_time * 1.5f);
        const Real b_col = 0.5f + 0.5f * std::sin(S.sim_time * 1.5f + 2.094f);
        const Real g_col = 0.5f + 0.5f * std::sin(S.sim_time * 1.5f + 4.188f);

        applyMouseBrush(S.u, S.v, S.dyeR, S.dyeB, S.dyeG, mx, my, mdx, mdy,
                        r_col, b_col, g_col, S.dt, S.g.h, S.force);
        applyChannelVelocityBC(S.u, S.v, S.U_in, true, S.slip);
    }

    // 2. Advect
    if (S.use_advection) {
        advectU(S.un, S.u, S.v, S.dt, S.g.h);
        advectV(S.vn, S.u, S.v, S.dt, S.g.h);
        std::swap(S.u.a, S.un.a);
        std::swap(S.v.a, S.vn.a);
        applyChannelVelocityBC(S.u, S.v, S.U_in, true, S.slip);
        applyCylinderVelocityBC(S.u, S.v, S.cyl, S.slip);
    }

    // 3. Diffuse
    if (S.use_diffusion) {
        std::swap(S.u.a, S.un.a);
        std::swap(S.v.a, S.vn.a);
        diffuseChannelU(S.u, S.un, S.nu, S.dt, S.g.h, S.U_in, 25);
        diffuseChannelV(S.v, S.vn, S.nu, S.dt, S.g.h, 25);
        applyCylinderVelocityBC(S.u, S.v, S.cyl, S.slip);
    }

    // 4. Project
    if (S.use_projection) {
        projectChannelMG(S.u, S.v, S.p, S.div, S.cyl, S.mg,
                         S.dt, S.g.h, S.U_in, S.slip);
        applyCylinderVelocityBC(S.u, S.v, S.cyl, S.slip);
    }

    // Strouhal probe
    const Real v_probe = S.v(S.i_probe, S.j_probe);
    if (S.prev_v < 0.0f && v_probe >= 0.0f) {
        if (S.last_cross_time > 0.0f) {
            const Real period = S.sim_time - S.last_cross_time;
            S.strohual = ((1.0f / period) * S.cyl.diameter) / S.U_in;
        }
        S.last_cross_time = S.sim_time;
    }
    S.prev_v = v_probe;

    // 5. Advect dye
    advectScalar(S.dyeR_new, S.dyeR, S.u, S.v, S.dt, S.g.h);
    advectScalar(S.dyeG_new, S.dyeG, S.u, S.v, S.dt, S.g.h);
    advectScalar(S.dyeB_new, S.dyeB, S.u, S.v, S.dt, S.g.h);
    std::swap(S.dyeR_new, S.dyeR);
    std::swap(S.dyeG_new, S.dyeG);
    std::swap(S.dyeB_new, S.dyeB);

    // Blank dye inside the obstacle
    if (S.cyl.active) {
        for (int i = 1; i <= S.g.nx; ++i) {
            for (int j = 1; j <= S.g.ny; ++j) {
                if (S.cyl.isSolid(i, j)) {
                    S.dyeR(i, j) = S.dyeG(i, j) = S.dyeB(i, j) = 0.0f;
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------
static void renderSim() {
    if (S.view == ViewMode::VORTICITY) computeVorticity(S.omega, S.u, S.v, S.g.h);

    Color* pixels = static_cast<Color*>(S.img.data);
    const Color solid_color{100, 104, 120, 255};

    #pragma omp parallel for schedule(static)
    for (int py = 0; py < NY; ++py) {
        const int j = NY - py;
        for (int px = 0; px < NX; ++px) {
            const int i = px + 1;
            Color c;

            if (S.view == ViewMode::DYE) {
                Real gain = 2.0f;
                Real r_val = std::clamp(S.dyeR(i, j) * gain, Real(0.0), Real(1.0));
                Real g_val = std::clamp(S.dyeG(i, j) * gain, Real(0.0), Real(1.0));
                Real b_val = std::clamp(S.dyeB(i, j) * gain, Real(0.0), Real(1.0));

                Real alpha = std::max({r_val, g_val, b_val});
                Real out_r = (1.0f - alpha) + r_val;
                Real out_g = (1.0f - alpha) + g_val;
                Real out_b = (1.0f - alpha) + b_val;

                const unsigned char r_c = static_cast<unsigned char>(std::clamp(out_r, Real(0.0), Real(1.0)) * 255.0);
                const unsigned char g_c = static_cast<unsigned char>(std::clamp(out_g, Real(0.0), Real(1.0)) * 255.0);
                const unsigned char b_c = static_cast<unsigned char>(std::clamp(out_b, Real(0.0), Real(1.0)) * 255.0);
                c = Color{r_c, g_c, b_c, 255};
            }
            else if (S.view == ViewMode::VORTICITY) {
                c = vorticityToColor(S.omega(i, j), 30.0f);
            }
            else {
                const Real speed = std::hypot(uAtCenter(S.u, i, j), vAtCenter(S.v, i, j));
                c = speedToColor(speed, 4.0f);
            }

            if (S.cyl.active && S.cyl.isSolid(i, j)) c = solid_color;

            pixels[py * NX + px] = c;
        }
    }

    UpdateTexture(S.tex, S.img.data);

    BeginDrawing();
        ClearBackground(WHITE);
        DrawTextureEx(S.tex, Vector2{0.0f, 0.0f}, 0.0f, static_cast<float>(SCALE), WHITE);
        DrawFPS(10, 10);

        if (S.nu > 0.0f) {
            const Real Re = (S.U_in * S.L_ref) / S.nu;
            DrawText(TextFormat("nu =%.2e | Re = %.1f | St = %.3f", S.nu, Re, S.strohual),
                     10, 35, 15, RED);
        } else {
            DrawText("nu = 0.0 | Re = inf", 10, 35, 15, RED);
        }

        DrawText(TextFormat("force =%.3e", S.force), 10, 60, 15, RED);
        DrawText(TextFormat("[1] Adv:%s  [2] Diff:%s  [3] Pres:%s  [S] Slip:%s  [C] Cyl:%s",
                            S.use_advection  ? "ON" : "OFF",
                            S.use_diffusion  ? "ON" : "OFF",
                            S.use_projection ? "ON" : "OFF",
                            S.slip           ? "ON" : "OFF",
                            S.cyl.active     ? "ON" : "OFF"),
                     10, 85, 15, ORANGE);
        DrawText("[R] Reset | [I,O,P] Viscosity | [J,K,L] Brush | [D] Dye | [TAB] View",
                 10, 110, 15, DARKGRAY);
    EndDrawing();
}

// ---------------------------------------------------------------------------
// Frame: menu or simulation
// ---------------------------------------------------------------------------
void UpdateDrawFrame() {
    if (S.state == AppState::SETUP) {
        const int win_w = NX * SCALE;
        const int win_h = NY * SCALE;

        BeginDrawing();
            const bool start = drawSetupScreen(S.cfg, S.cyl.diameter, win_w, win_h);
        EndDrawing();

        if (start) {
            applyConfigAndReset();
            S.state = AppState::RUNNING;
        }
        return;
    }
    if (IsKeyPressed(KEY_M)) {
            S.state = AppState::SETUP;
        }

    S.sim_time += S.dt;
    handleRunningInput();
    injectInletDye();
    stepSimulation();
    renderSim();
}

// ---------------------------------------------------------------------------
int main() {
    InitWindow(NX * SCALE, NY * SCALE, "Navier-Stokes SIM (MAC 256x128)");
    S.img = GenImageColor(NX, NY, WHITE);
    S.tex = LoadTextureFromImage(S.img);
    SetTextureFilter(S.tex, TEXTURE_FILTER_BILINEAR);

#if defined(PLATFORM_WEB)
    emscripten_set_main_loop(UpdateDrawFrame, 0, 1);
#else
    SetTargetFPS(60);
    while (!WindowShouldClose()) {
        UpdateDrawFrame();
    }

#endif

    UnloadTexture(S.tex);
    UnloadImage(S.img);
    CloseWindow();
    return 0;
}
