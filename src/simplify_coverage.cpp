// SPDX-FileCopyrightText: 2026 GaussSimplify Authors
// SPDX-License-Identifier: GPL-3.0-or-later
#include "simplify_detail.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace gs::detail {
namespace {
using V3 = std::array<double, 3>;
struct Gaussian2 {
    double xx, xy, yy, x, y;
};
double det(const Gaussian2& g) { return g.xx * g.yy - g.xy * g.xy; }
double inner(const Gaussian2& a, const Gaussian2& b) {
    const double xx = a.xx + b.xx, xy = a.xy + b.xy, yy = a.yy + b.yy;
    const double determinant = xx * yy - xy * xy;
    const double dx = a.x - b.x, dy = a.y - b.y;
    // Common 2*pi omitted throughout. Integral of the product of two
    // unnormalized, unit-amplitude 2D Gaussians.
    return std::sqrt(std::max(0.0, det(a) * det(b) / determinant)) *
        std::exp(-0.5 * (yy * dx * dx - 2 * xy * dx * dy + xx * dy * dy) / determinant);
}
Gaussian2 project(const std::array<float, 9>& s, const std::array<float, 3>& d, const V3& u, const V3& v) {
    Gaussian2 out{};
    for (int i = 0; i < 3; ++i) {
        out.x += u[i] * d[i]; out.y += v[i] * d[i];
        for (int j = 0; j < 3; ++j) {
            out.xx += u[i] * s[i * 3 + j] * u[j];
            out.xy += u[i] * s[i * 3 + j] * v[j];
            out.yy += v[i] * s[i * 3 + j] * v[j];
        }
    }
    const double eps = std::max({out.xx, out.yy, 1e-30}) * 1e-8;
    out.xx += eps; out.yy += eps;
    return out;
}
// g_a*g_b = amplitude*g_product, with harmonic covariance.
Gaussian2 product(const Gaussian2& a, const Gaussian2& b, double& amplitude) {
    const double ad = det(a), bd = det(b);
    const double xx = a.yy / ad + b.yy / bd, xy = -a.xy / ad - b.xy / bd;
    const double yy = a.xx / ad + b.xx / bd, determinant = xx * yy - xy * xy;
    Gaussian2 p{yy / determinant, -xy / determinant, xx / determinant, 0, 0};
    const double x = (a.yy * a.x - a.xy * a.y) / ad + (b.yy * b.x - b.xy * b.y) / bd;
    const double y = (a.xx * a.y - a.xy * a.x) / ad + (b.xx * b.y - b.xy * b.x) / bd;
    p.x = p.xx * x + p.xy * y; p.y = p.xy * x + p.yy * y;
    amplitude = inner(a, b) / std::sqrt(det(p));
    return p;
}
}

std::array<float, 2> fit_coverage(const std::array<float, 9>& a, const std::array<float, 9>& b,
    const std::array<float, 9>& merged, const std::array<float, 3>& da, const std::array<float, 3>& db,
    float alpha_a, float alpha_b) {
    // Fit alpha_a*g_a + alpha_b*g_b - alpha_a*alpha_b*g_a*g_b.
    // Seven unoriented orthographic views approximate projected alpha coverage.
    // This is a local approximation, not an ordered RGB/perspective render loss.
    constexpr double factors[] = {0.8, 1.0, 1.1, 1.25, 1.5, 2.0};
    double cross[6]{}, self[6]{};
    constexpr double q = 0.5773502691896258;
    const V3 directions[] = {{{1,0,0}},{{0,1,0}},{{0,0,1}},
                            {{q,q,q}},{{-q,q,q}},{{q,-q,q}},{{-q,-q,q}}};
    for (const auto& n : directions) {
        V3 u = std::abs(n[2]) < 0.9 ? V3{-n[1], n[0], 0} : V3{1, 0, 0};
        const double length = std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
        for (auto& x : u) x /= length;
        const V3 v{n[1]*u[2]-n[2]*u[1], n[2]*u[0]-n[0]*u[2], n[0]*u[1]-n[1]*u[0]};
        const auto ga = project(a, da, u, v), gb = project(b, db, u, v);
        const auto gm = project(merged, {0,0,0}, u, v);
        double amplitude;
        const auto gp = product(ga, gb, amplitude);
        for (int k = 0; k < 6; ++k) {
            const double scale = factors[k] * factors[k];
            const Gaussian2 g{gm.xx * scale, gm.xy * scale, gm.yy * scale, 0, 0};
            self[k] += inner(g, g);
            cross[k] += alpha_a * inner(ga, g) + alpha_b * inner(gb, g) - alpha_a * alpha_b * amplitude * inner(gp, g);
        }
    }
    std::array<float, 2> result{alpha_a + alpha_b - alpha_a * alpha_b, 1};
    double best = std::numeric_limits<double>::infinity();
    for (int k = 0; k < 6; ++k) {
        if (!(self[k] > 0) || !std::isfinite(cross[k])) continue;
        const double alpha = std::clamp(cross[k] / self[k], 1e-6, 1.0 - 1e-6);
        const double error = alpha * alpha * self[k] - 2 * alpha * cross[k];
        if (error < best) { best = error; result = {float(alpha), float(factors[k])}; }
    }
    return result;
}
} // namespace gs::detail
