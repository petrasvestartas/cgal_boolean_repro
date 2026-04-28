// Probe: run the entire CSG chain (cube ∩ sphere − cyl_x − cyl_y − cyl_z)
// using EPECK from start to finish, no snap rounding, no shifts. This tests
// whether the exact-constructions kernel handles three cylinders meeting at
// the origin — the case that fails on EPICK with the chained approach.
//
// Inputs are constructed analytically here (no double-precision approximation
// at the boundary between Python and C++). All boolean operations are
// performed on EPECK Surface_meshes.

#define _USE_MATH_DEFINES
#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>

#ifndef M_PI
constexpr double M_PI = 3.14159265358979323846;
#endif

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>

using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = Kernel::Point_3;
using Mesh = CGAL::Surface_mesh<Point>;
namespace PMP = CGAL::Polygon_mesh_processing;

static Mesh make_cube_2()
{
    // Axis-aligned cube of side 2 centred at origin.
    const double v[8][3] = {
        {-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
        {-1, -1,  1}, {1, -1,  1}, {1, 1,  1}, {-1, 1,  1},
    };
    const int f[12][3] = {
        {0, 2, 1}, {0, 3, 2},  // -z
        {4, 5, 6}, {4, 6, 7},  // +z
        {0, 1, 5}, {0, 5, 4},  // -y
        {3, 6, 2}, {3, 7, 6},  // +y
        {0, 4, 7}, {0, 7, 3},  // -x
        {1, 2, 6}, {1, 6, 5},  // +x
    };
    Mesh m;
    std::vector<Mesh::Vertex_index> idx;
    for (int i = 0; i < 8; ++i) idx.push_back(m.add_vertex(Point(v[i][0], v[i][1], v[i][2])));
    for (int i = 0; i < 12; ++i) m.add_face(idx[f[i][0]], idx[f[i][1]], idx[f[i][2]]);
    return m;
}

static Mesh make_uv_sphere(double radius, int u, int v)
{
    Mesh m;
    std::vector<Mesh::Vertex_index> idx;
    // North pole
    idx.push_back(m.add_vertex(Point(0, 0, radius)));
    // Stacks
    for (int i = 1; i < v; ++i) {
        const double phi = M_PI * i / v;
        const double z = radius * std::cos(phi);
        const double r = radius * std::sin(phi);
        for (int j = 0; j < u; ++j) {
            const double theta = 2 * M_PI * j / u;
            idx.push_back(m.add_vertex(Point(r * std::cos(theta), r * std::sin(theta), z)));
        }
    }
    // South pole
    idx.push_back(m.add_vertex(Point(0, 0, -radius)));
    int north = 0;
    int south = static_cast<int>(idx.size()) - 1;
    // Top cap
    for (int j = 0; j < u; ++j) {
        m.add_face(idx[north], idx[1 + j], idx[1 + (j + 1) % u]);
    }
    // Middle stacks
    for (int i = 0; i < v - 2; ++i) {
        int row0 = 1 + i * u;
        int row1 = 1 + (i + 1) * u;
        for (int j = 0; j < u; ++j) {
            int j1 = (j + 1) % u;
            m.add_face(idx[row0 + j], idx[row1 + j], idx[row1 + j1]);
            m.add_face(idx[row0 + j], idx[row1 + j1], idx[row0 + j1]);
        }
    }
    // Bottom cap
    int row = 1 + (v - 2) * u;
    for (int j = 0; j < u; ++j) {
        m.add_face(idx[south], idx[row + (j + 1) % u], idx[row + j]);
    }
    return m;
}

// Cylinder along world axis (x|y|z), centred at origin, length L, radius r.
static Mesh make_cylinder(char axis, double r, double L, int u)
{
    Mesh m;
    std::vector<Mesh::Vertex_index> idx;
    const double h = L / 2;
    auto p = [&](double a, double b, double c) {
        if (axis == 'x') return Point(c, a, b);
        if (axis == 'y') return Point(b, c, a);
        return Point(a, b, c); // z
    };
    // Two caps with central vertex + ring; side strip between.
    int center_top = static_cast<int>(idx.size());
    idx.push_back(m.add_vertex(p(0, 0, h)));
    int top_ring = static_cast<int>(idx.size());
    for (int j = 0; j < u; ++j) {
        const double t = 2 * M_PI * j / u;
        idx.push_back(m.add_vertex(p(r * std::cos(t), r * std::sin(t), h)));
    }
    int center_bot = static_cast<int>(idx.size());
    idx.push_back(m.add_vertex(p(0, 0, -h)));
    int bot_ring = static_cast<int>(idx.size());
    for (int j = 0; j < u; ++j) {
        const double t = 2 * M_PI * j / u;
        idx.push_back(m.add_vertex(p(r * std::cos(t), r * std::sin(t), -h)));
    }
    // Top cap (CCW seen from +axis)
    for (int j = 0; j < u; ++j) {
        m.add_face(idx[center_top], idx[top_ring + j], idx[top_ring + (j + 1) % u]);
    }
    // Bottom cap
    for (int j = 0; j < u; ++j) {
        m.add_face(idx[center_bot], idx[bot_ring + (j + 1) % u], idx[bot_ring + j]);
    }
    // Side
    for (int j = 0; j < u; ++j) {
        int j1 = (j + 1) % u;
        m.add_face(idx[top_ring + j], idx[bot_ring + j], idx[bot_ring + j1]);
        m.add_face(idx[top_ring + j], idx[bot_ring + j1], idx[top_ring + j1]);
    }
    return m;
}

static void report(const char* label, const Mesh& m)
{
    std::cout << label
              << ": V=" << m.number_of_vertices()
              << " F=" << m.number_of_faces()
              << " self_intersects=" << std::boolalpha
              << PMP::does_self_intersect(m) << "\n";
}

int main()
{
    using clk = std::chrono::steady_clock;

    Mesh cube = make_cube_2();
    Mesh sphere = make_uv_sphere(1.3, 64, 64);
    Mesh cyl_x = make_cylinder('x', 0.6, 4.0, 48);
    Mesh cyl_y = make_cylinder('y', 0.6, 4.0, 48);
    Mesh cyl_z = make_cylinder('z', 0.6, 4.0, 48);

    report("cube",   cube);
    report("sphere", sphere);
    report("cyl_x",  cyl_x);

    auto t0 = clk::now();

    // Step 1: rounded cube = cube ∩ sphere
    Mesh rounded;
    bool ok = PMP::corefine_and_compute_intersection(cube, sphere, rounded);
    std::cout << "step1 (cube ∩ sphere): " << (ok ? "ok" : "FAILED") << " V=" << rounded.number_of_vertices() << "\n";
    if (!ok) return 1;

    // Step 2: − cyl_x
    Mesh after_x;
    ok = PMP::corefine_and_compute_difference(rounded, cyl_x, after_x);
    std::cout << "step2 (− cyl_x): " << (ok ? "ok" : "FAILED") << " V=" << after_x.number_of_vertices() << "\n";
    if (!ok) return 1;

    // Step 3: − cyl_y
    Mesh after_y;
    ok = PMP::corefine_and_compute_difference(after_x, cyl_y, after_y);
    std::cout << "step3 (− cyl_y): " << (ok ? "ok" : "FAILED") << " V=" << after_y.number_of_vertices() << "\n";
    if (!ok) return 1;

    // Step 4: − cyl_z   <-- the historically problematic step
    Mesh after_z;
    ok = PMP::corefine_and_compute_difference(after_y, cyl_z, after_z);
    std::cout << "step4 (− cyl_z): " << (ok ? "ok" : "FAILED") << " V=" << after_z.number_of_vertices() << "\n";

    auto t = std::chrono::duration<double>(clk::now() - t0).count();
    std::cout << "EPECK total: " << t << "s\n";

    return ok ? 0 : 1;
}
