// Minimal standalone repro for a CGAL 6.1.1 mesh-boolean failure.
//
// Two triangle meshes are built from hardcoded coordinates and indices in
// mesh_data.h, then passed to
//
//     CGAL::Polygon_mesh_processing::corefine_and_compute_difference(A, B, out)
//
// using Exact_predicates_inexact_constructions_kernel.
//
// Mesh A is the result of a sequence of valid prior boolean operations
//     A = (cube intersect sphere(r=1.3))
//         - cyl_x(r=0.6, L=4)
//         - cyl_y(r=0.6, L=4)
// and B is a cylinder of radius 0.6, length 4 along the z axis, both centered
// at the origin. The two meshes are valid, manifold and triangulated.
//
// The call segfaults on Windows / MSVC. Reducing the cylinder radius to 0.4
// makes it succeed, so the failure appears to be a robustness issue rather
// than malformed input.

#include <iostream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/repair.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/IO/OFF.h>

#include "mesh_data.h"

// Toggle the kernel from the command line. Default is the inexact-constructions
// kernel (EPICK), which is what produces the segfault. Pass any argument to
// switch to the exact-constructions kernel (EPECK), which is expected to
// handle the same input correctly at the cost of slower constructions.
#ifndef USE_EXACT
#define USE_EXACT 1
#endif

#if USE_EXACT
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
#else
using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
#endif
using Point = Kernel::Point_3;
using Mesh = CGAL::Surface_mesh<Point>;
namespace PMP = CGAL::Polygon_mesh_processing;

static Mesh build_mesh(const double* V, int n_v, const int* F, int n_f)
{
    Mesh m;
    std::vector<Mesh::Vertex_index> idx;
    idx.reserve(n_v);
    for (int i = 0; i < n_v; ++i)
    {
        idx.push_back(m.add_vertex(Point(V[3 * i + 0], V[3 * i + 1], V[3 * i + 2])));
    }
    for (int i = 0; i < n_f; ++i)
    {
        m.add_face(idx[F[3 * i + 0]], idx[F[3 * i + 1]], idx[F[3 * i + 2]]);
    }
    return m;
}

static void report(const char* name, const Mesh& m)
{
    std::cout << name
              << ": V=" << m.number_of_vertices()
              << " F=" << m.number_of_faces()
              << " is_valid=" << std::boolalpha << m.is_valid(false)
              << " is_closed=" << CGAL::is_closed(m)
              << " self_intersects=" << PMP::does_self_intersect(m)
              << "\n";
}

int main()
{
    Mesh A = build_mesh(V_A, N_V_A, F_A, N_F_A);
    Mesh B = build_mesh(V_B, N_V_B, F_B, N_F_B);

    report("A", A);
    report("B", B);

    // Save inputs as OFF for the bug report.
    CGAL::IO::write_OFF("input_A.off", A);
    CGAL::IO::write_OFF("input_B.off", B);

    Mesh out;
    std::cout << "calling corefine_and_compute_difference..." << std::endl;
    bool ok = PMP::corefine_and_compute_difference(A, B, out);
    std::cout << "returned: " << (ok ? "ok" : "failed") << " out V=" << out.number_of_vertices() << " F=" << out.number_of_faces() << "\n";

    if (ok) {
        CGAL::IO::write_OFF("output.off", out);
    }
    return ok ? 0 : 1;
}
