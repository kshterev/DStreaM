#include <string>
//==========================================================================================================
// Name        : Calculate Convection–Diffusion Problem in 2D using the DStreaM approximation scheme
// Author      : Kiril St. Shterev
// Version     : 1.0
// Copyright   : © 2025 Kiril St. Shterev
// License     : MIT
// SPDX-License-Identifier: MIT
// Reference   : https://doi.org/10.3390/math14030389
// Please cite the original paper if using this software in research.
// Description : Calculate a 2D convection–diffusion problem using the DStreaM scheme.
//==========================================================================================================

#ifndef Convection_Diffusion_problem_2D_H
#define Convection_Diffusion_problem_2D_H

#include <gmsh.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <cstring>   // std::memcpy

#include <stdio.h>
#include <stdlib.h>

#include "math.h"

#include <chrono>
#include <iomanip>

#include "WriteReadData.h"

//Nodes dimension
#define Ndim 3


//Define problem types of fluid flow
#define problem_number_Advection_of_a_step_profile 0
#define problem_number_horizontal 1
#define problem_number_Smith_Hutton_half_comp_domain 2
#define problem_number_Smith_Hutton 3
#define problem_half_x 4
#define problem_number_Advection_of_a_double_step_profile 5
#define problem_number_Advection_of_a_sinusoidal_profile 6
//Smooth sinusoidal profile - solution is continuous, sinusoidal derivatives at
//boundaries are zero.
#define problem_number_Advection_of_a_smooth_sinusoidal_profile 7

//Define node type
//The node is on the computational domain boundary and will not be calculated
#define NODE_BOUNDARY_SKIP 0
//The node is on the computational domain boundary and will be calculated
//because the boundary is at the outlet - determined by flow direction
#define NODE_BOUNDARY_SOLVE 1
//The node is internal node and will not be calculated (optional)
#define NODE_INTERNAL_SKIP 2
//The node is internal node and will be calculated
#define NODE_INTERNAL_SOLVE 3

//return maximum value
#define maximum(a, b) (((a) > (b)) ? (a) : (b))

//return minimum value
#define minimum(a,b) (((a) < (b)) ? (a) : (b))


//Receive result from standard function atan2 and transform angle from 0 to 2*M_PI
#define atan2_from_0_to_2pi(atan2_standard) (0.0 <= (atan2_standard) ? (atan2_standard) : (2.0 * M_PI + (atan2_standard)))

//Define sufficiently small number need for check coordinates coincide
#define epsilon_coordinates 1e-12
#define epsilon epsilon_coordinates


//using clock_t = std::chrono::steady_clock;


//Maximum number of neighbor nodes
#define N_list_nodes_stencil_radius_max 128
#define N_list_nodes_stencil_radius_Downwind_max 128

int const N_nodes_per_element = 3;

struct element {
    int id = -1;                      // 0-based contiguous element id
    std::size_t gmsh_tag = 0;         // original gmsh element tag (optional)
    int nodes[N_nodes_per_element];   // 0-based node indices (3-node triangle)
    double size;	//element area for 2D case
};

const int N_list_elements_max = 128;

//Keep list of the nodes of unstructured mesh
//Keep node index and index with coordinates to be able to sort them
struct node_order
{
	double x, y;
	//double a1, a2, a0;
	int i;
	//int I1, I2;

	node_order(void)
	{
		x = 0;
		y = 0;
		//a1 = 0;
		//a2 = 0;
		//a0 = 0;
		i = -100;
		//I1 = -100;
		//I2 = -100;
	}
};

//Structure contains all information about node:
//variables,
//neighbour nodes used in numerical scheme for approximation of convective terms
struct node
{
    // Cumulative stencils (within topological distance <= radius_conv_terms_approx):
    int list_nodes_stencil_radius[N_list_nodes_stencil_radius_max];
    int list_elements[N_list_elements_max];   // element indices that include this node

	//Variables defined in the node
//	double fi, u, v, w, x, y, z, Gamma, rho;
	double fi, u, v, x, y;
	//Exact solution obtained by tracing streamlines because Gamma=0
	double fi_sol;

    int id;                           // 0-based contiguous node id
    std::size_t gmsh_tag;             // original gmsh node tag (optional)

	//ua and va could be obtained from u and v at each vertex:
	//ua = u0 + b * (u0 - u1) + b * (u0 - u2)
	//va = v0 + b * (v0 - v1) + b * (v0 - v2)
	//It is a good approximation (good results) for b=-0.25
	//uab and vab are ua and va are calculated using b
	double ua, va;

	//The coefficient of numerical equation
	double a1, a2, a0;

	//error_sol according exact solution, when it is available
	double error_sol;

	//Spatial step of boundary nodes - to determine mass conservation on boundaries
	double hx, hy;

	//size associated with a node (area in 2D)
	double size_associated_with_a_node;

	//N_list_nodes_stencil_radius - Number of neighbor nodes for approximation of convective terms
	//neighbour_nodes_conv - selected neighbors with minimal angle between angular bisector and average field velocity of a sector
	int I1, I2;
//	int neighbour_nodes_conv;

	//Set boundary node to 0 to not calculate it
	//boundary_node == 0 - node is not on the boundary (it is inside) and will be calculated
	//boundary_node == 1 - node is on the boundary and won't be calculated
	int boundary_node;

	//The number of elements in list_elements
	int N_list_elements;

	//The number of nodes in stencil radius (nodes consider in numerical scheme)
	int N_list_nodes_stencil_radius;


	node(void)
	{
		//Intialize variables
		fi = -100;
		fi_sol = -100;
		u = -100;
		v = -100;
		x = -100;
		y = -100;
		error_sol = -100;
		hx = 0;
		hy = 0;
		ua = -100;
		va = -100;
		size_associated_with_a_node = 0;
		I1 = -100;
		I2 = -100;
		id = -1;
		gmsh_tag = 0;

		boundary_node = 1;

		N_list_elements = 0;
		for(int counter = 0; counter < N_list_elements_max; counter ++)
		{
			//Set invalid index to find if the index is used before set
			list_elements[counter] = -100;
		}

		N_list_nodes_stencil_radius = 0;
		for(int counter = 0; counter < N_list_nodes_stencil_radius_max; counter ++)
		{
			//Set invalid index to find if the index is used before set
			list_nodes_stencil_radius[counter] = -100;
		}
	}
};


/*
  sort_sweep(a, sx, sy, n)

  Purpose:
    Sort an array of node_order entries to represent a sweep order
    starting from one corner of the domain.

  Inputs:
    a   : pointer to the first element of a contiguous array (size n)
    sx  : +1 => x increasing,  -1 => x decreasing  (controls "i direction")
    sy  : +1 => y increasing,  -1 => y decreasing  (controls "j direction")
    n   : number of elements in the array

  Sort keys (lexicographic):
    1) sy * y   (primary key: y sweep direction)
    2) sx * x   (secondary key: x sweep direction)
    3) i        (tie-break to guarantee strict ordering)

  Output:
    The array a[0..n-1] is reordered in-place.
*/
static inline void sort_sweep(node_order* a, int sx, int sy, int n)
{
    std::sort(a, a + n, [=](const node_order& A, const node_order& B)
    {
        const double yA = sy * A.y, yB = sy * B.y;
        if (yA < yB) return true;
        if (yA > yB) return false;

        const double xA = sx * A.x, xB = sx * B.x;
        if (xA < xB) return true;
        if (xA > xB) return false;

        return A.i < B.i; // strict weak ordering tie-break
    });
};


class Convection_Diffusion_problem_2D
{
	public:
		Convection_Diffusion_problem_2D(void);
		~Convection_Diffusion_problem_2D(void);
		void calculate(void);
		void print(void);
		void SaveDataToFile(void);
		static void SaveDataToFile_node_stencil_radius(const std::vector<node>& nodes, const int s);
		static void SaveDataToFile_node_stencil_radius_with_mesh(const std::vector<node>& nodes, const std::vector<element> &elements, const int s, const int stencil_radius_max);
		void delete_matrixes(void);
		//Compare the numerical solution with Smith and Hutton exact solution
		void Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution(void);
		double Exact_SmithHutton(double const xCheck_TAS, double const yCheck_TAS,
								 double const xSLb, double const ySLb);

		//Number of calculated nodes in mesh - without boundary conditions
		int Nx, Ny, Ni, Iter_keep;
		//Convective terms approximation scheme use nodes in a range of indexes according calculated node I0 [-range, 0, range]
		int radius_conv_terms_approx;

		int counter;
		//Variable, when u, v, rho and Gamma are const
		double uC, vC, rhoC, GammaC;
		//Under-Relaxation coefficient
		double alpha_fi;
		//Convergent criteria
		double epsilon_fi;
		//Each problem has specific initial and boundary conditions
		//To set problem to each coded problem correspond unique number
		int problem_number;

		//coordinates of begin and end of computational domain
		double x_b, x_e, y_b, y_e;

		//Coefficient alpha for Smith-Hutton problem
		double alpha_Smith_Hutton;
		//Difference between numerical solution and exact one when it is available for computational domain
		double error_sol_max;

		// ============================================================
		// Error norms on an unstructured triangular mesh (nodal storage)
		// ============================================================
		//
		// Nodal error at node i:
		//   e_i = phi_i - phi_ref(x_i, y_i)
		// (equivalently: e_i = u_i - u_ref(x_i, y_i))
		//
		// To approximate domain L1/L2 norms from nodal values on an
		// unstructured mesh, use a nodal "control measure" A_i* (dual area).
		//
		// Dual (control) area at node i (barycentric / mass-lumped):
		//   A_i* = sum_{T contains i} (A_T / 3)
		// where:
		//   - T is a triangle element with area A_T
		//   - "T contains i" means node i is one of the 3 triangle vertices
		//
		// Total domain area consistency check:
		//   A_Omega = sum_T A_T  ==  sum_i A_i*
		//
		// ------------------------------------------------------------
		// Area-weighted (normalized) error norms
		// ------------------------------------------------------------
		//
		// L1 (area-weighted, normalized) (domain-average absolute error):
		//   L1 = (1 / A_Omega) * sum_i ( |e_i| * A_i* )
		//
		// L2 (area-weighted RMS) (domain-average RMS error):
		//   L2 = sqrt( (1 / A_Omega) * sum_i ( e_i^2 * A_i* ) )
		//
		// Linf (max norm) (maximum nodal error):
		//   Linf = max_i |e_i|
		//
		// Notes:
		// - L1 and L2 need A_i* weights because nodes are not uniformly spaced
		//   on unstructured meshes; A_i* acts as a simple quadrature weight.
		// - Linf is pointwise; no area weights are needed.
		// - This is the standard discrete approximation of continuous
		//   ||e||_{L1(Omega)}, ||e||_{L2(Omega)}, ||e||_{Linf(Omega)} for nodal data.
		// ============================================================
		double L1, L2, Linfinity;

	private:
		//Index of arrays
		int N_nodes, N_elements;
		//Pointer to element with coordinate i=0, j=0

		//node * nodes;
		//element * elements;
		std::vector<node> nodes;
		std::vector<element> elements;

		double area_computation_domain, area_computation_domain_element_sum, area_computation_domain_node_sum;
		//Convert index from 2D to 1D arrays
		//#define index_array(i,j) ((i) + (j) * (N_with_offset_x))

		//Residual
		double fi_old, r_fi_max;

		double hx, hy;

		bool isMatrixes;

		//times
		double time_calc;


		static void unique_inplace(std::vector<int> &v) {
		    std::sort(v.begin(), v.end());
		    v.erase(std::unique(v.begin(), v.end()), v.end());
		};

		// For a given center node "c" and a list of candidate neighbor node indices:
		// 1) sort neighbors by polar angle around c (counterclockwise, angle in [0, 2pi))
		// 2) for neighbors with (almost) the same angle, keep ONLY the closest one
		//    (smallest squared distance). This matches the "remove nodes behind others" idea.
		//
		// NOTE: If your "direction" is pre-quantized elsewhere, you can set angle_eps very small.
		//       If you want more aggressive grouping (treat near-collinear as same ray), increase angle_eps.
		static void sort_and_cull_same_ray_keep_closest(int c,
		                                               std::vector<int> &nbrs,
		                                               const std::vector<node> &nodes,
		                                               double angle_eps = 1e-5)
		{
		    if (nbrs.empty()) return;

		    struct Cand {
		        int idx;
		        double ang;   // [0, 2pi)
		        double d2;    // squared distance to center
		    };

		    const double cx = nodes[c].x;
		    const double cy = nodes[c].y;
		    constexpr double two_pi = 2.0 * M_PI;

		    std::vector<Cand> cand;
		    cand.reserve(nbrs.size());
		    for (int j : nbrs) {
		        const double dx = nodes[j].x - cx;
		        const double dy = nodes[j].y - cy;
		        double ang = std::atan2(dy, dx);         // [-pi, pi]
		        if (ang < 0.0) ang += two_pi;            // [0, 2pi)
		        const double d2 = dx * dx + dy * dy;
		        cand.push_back({j, ang, d2});
		    }

		    auto ang_close = [&](double a, double b) {
		        // Both in [0, 2pi); for grouping within a sorted list, direct difference is OK.
		        return std::abs(a - b) <= angle_eps;
		    };

		    // Sort by angle, then closer first within identical angles
		    std::sort(cand.begin(), cand.end(), [&](const Cand &a, const Cand &b) {
		        if (a.ang < b.ang) return true;
		        if (b.ang < a.ang) return false;
		        return a.d2 < b.d2;
		    });

		    // Sweep: keep closest in each angle group
		    std::vector<Cand> kept;
		    kept.reserve(cand.size());
		    for (const auto &it : cand) {
		        if (kept.empty() || !ang_close(it.ang, kept.back().ang)) {
		            kept.push_back(it);
		        } else {
		            if (it.d2 < kept.back().d2) kept.back() = it;
		        }
		    }

		    // Handle wrap-around group: angles near 0 and near 2pi may represent the same ray.
		    if (kept.size() >= 2) {
		        const double a0 = kept.front().ang;
		        const double aN = kept.back().ang;
		        if ((a0 + two_pi) - aN <= angle_eps) {
		            // Same direction across the seam; keep the closer one.
		            if (kept.front().d2 <= kept.back().d2) {
		                kept.pop_back();
		            } else {
		                kept.front() = kept.back();
		                kept.pop_back();
		            }
		            // Ensure sorted (front angle might be near 2pi now)
		            std::sort(kept.begin(), kept.end(), [&](const Cand &a, const Cand &b) {
		                return a.ang < b.ang;
		            });
		        }
		    }

		    // Write back neighbor indices in angular order
		    nbrs.clear();
		    nbrs.reserve(kept.size());
		    for (const auto &k : kept) nbrs.push_back(k.idx);
		}

		static void build_rectangle_geometry_transfinite(double x_b, double x_e, double y_b, double y_e, double h,
														 int &surface_tag,
														 int &nx, int &ny,
														 double &hx_eff, double &hy_eff)
		{
		    double Lx = x_e - x_b;
		    double Ly = y_e - y_b;
			if (Lx <= 0 || Ly <= 0 || h <= 0) {
		        throw std::runtime_error("Lx, Ly and h must be > 0");
		    }

		    // Convert "h" into number of divisions along each direction.
		    nx = std::max(1, (int)std::lround(Lx / h));
		    ny = std::max(1, (int)std::lround(Ly / h));
		    hx_eff = Lx / (double)nx;
		    hy_eff = Ly / (double)ny;

		    // One characteristic length for points (transfinite divisions dominate anyway).
		    const double lc = std::min(hx_eff, hy_eff);

		    // GEO kernel is best for transfinite controls.
		    int p1 = gmsh::model::geo::addPoint(x_b, y_b, 0.0, lc);
		    int p2 = gmsh::model::geo::addPoint(x_e, y_b, 0.0, lc);
		    int p3 = gmsh::model::geo::addPoint(x_e, y_e, 0.0, lc);
		    int p4 = gmsh::model::geo::addPoint(x_b, y_e, 0.0, lc);

		    int l1 = gmsh::model::geo::addLine(p1, p2);
		    int l2 = gmsh::model::geo::addLine(p2, p3);
		    int l3 = gmsh::model::geo::addLine(p3, p4);
		    int l4 = gmsh::model::geo::addLine(p4, p1);

		    int cl = gmsh::model::geo::addCurveLoop({l1, l2, l3, l4});
		    surface_tag = gmsh::model::geo::addPlaneSurface({cl});

		    // Transfinite: number of points on curve = divisions + 1.
		    gmsh::model::geo::mesh::setTransfiniteCurve(l1, nx + 1);
		    gmsh::model::geo::mesh::setTransfiniteCurve(l3, nx + 1);
		    gmsh::model::geo::mesh::setTransfiniteCurve(l2, ny + 1);
		    gmsh::model::geo::mesh::setTransfiniteCurve(l4, ny + 1);

		    ////Turn mesh into structured triangles
		    //gmsh::model::geo::mesh::setTransfiniteSurface(surface_tag);

		    gmsh::model::geo::synchronize();

		    // Enforce linear elements, triangles, and avoid size adaptation.
		    // Choose a robust unstructured 2D algorithm:
		    // 5 = Delaunay, 6 = Frontal-Delaunay (common choice), 8 = DelQuad (not needed here)
		    gmsh::option::setNumber("Mesh.Algorithm", 5);

		    gmsh::option::setNumber("Mesh.ElementOrder", 1);
		    gmsh::option::setNumber("Mesh.RecombineAll", 0);
		    gmsh::option::setNumber("Mesh.MeshSizeMin", lc);
		    gmsh::option::setNumber("Mesh.MeshSizeMax", lc);
		    gmsh::option::setNumber("Mesh.MeshSizeFromPoints", 1);
		    gmsh::option::setNumber("Mesh.MeshSizeFromCurvature", 0);
		    gmsh::option::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);

		    int fid = 1;
		    gmsh::model::mesh::field::add("MathEval", fid);
		    gmsh::model::mesh::field::setString(fid, "F", std::to_string(h));  // constant h everywhere
		    gmsh::model::mesh::field::setAsBackgroundMesh(fid);

		    // optional: improve quality after generation
		    gmsh::option::setNumber("Mesh.Smoothing", 10);             // Laplacian smoothing iterations (try 5..30)
		    gmsh::option::setNumber("Mesh.Optimize", 1);
		    gmsh::option::setNumber("Mesh.OptimizeNetgen", 1);

		};

		static void extract_nodes_and_triangles(int surface_tag,
		                                       std::vector<node> &nodes,
		                                       std::vector<element> &elements,
		                                       std::unordered_map<std::size_t, int> &nodeTag2idx)
		{
		    // --- nodes (dim=2, include boundary nodes) ---
		    std::vector<std::size_t> nodeTags;
		    std::vector<double> nodeCoords, paramCoords;

		    gmsh::model::mesh::getNodes(nodeTags, nodeCoords, paramCoords, 2, surface_tag, true);

		    nodes.assign(nodeTags.size(), {});
		    //nodes.clear();
		    //nodes.resize(nodeTags.size());

		    nodeTag2idx.clear();
		    nodeTag2idx.reserve(nodeTags.size());

		    for (std::size_t i = 0; i < nodeTags.size(); ++i) {
		        nodes[i].id = (int)i;
		        nodes[i].gmsh_tag = nodeTags[i];
		        nodes[i].x = nodeCoords[3 * i + 0];
		        nodes[i].y = nodeCoords[3 * i + 1];
		        nodeTag2idx[nodeTags[i]] = (int)i;
		    }

		    // --- elements on surface (triangles only) ---
		    std::vector<int> elementTypes;
		    std::vector<std::vector<std::size_t>> elementTags, elementNodeTags;

		    gmsh::model::mesh::getElements(elementTypes, elementTags, elementNodeTags, 2, surface_tag);

		    elements.clear();

		    for (std::size_t it = 0; it < elementTypes.size(); ++it) {
		        const int et = elementTypes[it];

		        // Gmsh element type 2 = 3-node triangle (linear).
		        if (et != 2) continue;

		        const auto &eTags = elementTags[it];
		        const auto &eNodes = elementNodeTags[it];

		        if (eNodes.size() != 3 * eTags.size()) {
		            throw std::runtime_error("Unexpected connectivity size for triangle elements.");
		        }

		        elements.reserve(elements.size() + eTags.size());

		        for (std::size_t e = 0; e < eTags.size(); ++e) {
		            element el;
		            el.id = (int)elements.size();
		            el.gmsh_tag = eTags[e];

		            const std::size_t t0 = eNodes[3 * e + 0];
		            const std::size_t t1 = eNodes[3 * e + 1];
		            const std::size_t t2 = eNodes[3 * e + 2];

		            auto f0 = nodeTag2idx.find(t0);
		            auto f1 = nodeTag2idx.find(t1);
		            auto f2 = nodeTag2idx.find(t2);

		            if (f0 == nodeTag2idx.end() || f1 == nodeTag2idx.end() || f2 == nodeTag2idx.end()) {
		                throw std::runtime_error("Element references a node not present in extracted node set.");
		            }

		            el.nodes[0] = f0->second;
		            el.nodes[1] = f1->second;
		            el.nodes[2] = f2->second;
		            elements.push_back(el);
		        }
		    }

		    if (elements.empty()) {
		        throw std::runtime_error("No 3-node triangles found. Check meshing options.");
		    }

		};

		static void check_area_asigned_to_elements_and_nodes(std::vector<node> &nodes,
		                                       std::vector<element> &elements,
											   const double x_b, const double x_e, const double y_b, const double y_e,
											   double& area_computation_domain,
											   double& area_computation_domain_element_sum,
											   double& area_computation_domain_node_sum)
		{
		    //Check sum area of all elements => should be equal to the area of the computational domain
		    area_computation_domain_element_sum = 0;
		    for(int i_element = 0; i_element < elements.size(); i_element++)
		    {
		    	area_computation_domain_element_sum += elements[i_element].size;
		    }

		    area_computation_domain_node_sum = 0;
		    for(int i_node = 0; i_node < nodes.size(); i_node++)
		    {
		    	area_computation_domain_node_sum += nodes[i_node].size_associated_with_a_node;
		    }

		    area_computation_domain = (x_e - x_b) * (y_e - y_b);
		    //cout << "area_computation_domain=" << area_computation_domain << endl;
		    //cout << "area_computation_domain_element_sum=" << area_computation_domain_element_sum << endl;
		    //cout << "area_computation_domain_node_sum=" << area_computation_domain_node_sum << endl;
		};

//		static void build_node_to_element(std::vector<node> &nodes, const std::vector<element> &elements)
//		{
//		    for (auto &n : nodes) n.list_elements.clear();
//
//		    for (const auto &el : elements) {
//		        for (int ni : el.nodes) {
//		            nodes[ni].list_elements.push_back(el.id);
//		        }
//		    }
//
//		    for (auto &n : nodes) unique_inplace(n.list_elements);
//		};
//
		static void build_node_adjacency_to_elements(std::vector<node> &nodes, const std::vector<element> &elements)
		{
			for(int i_element = 0; i_element < elements.size(); i_element++)
			{
				for(int i_node_count = 0; i_node_count < N_nodes_per_element; i_node_count++)
				{
					int i_node = elements[i_element].nodes[i_node_count];
					if(nodes[i_node].N_list_elements < N_list_elements_max)
					{
						nodes[i_node].list_elements[nodes[i_node].N_list_elements] = i_element;
						nodes[i_node].N_list_elements++;
					}
					else
					{
						cout << "Reached N_list_elements_max=" << N_list_elements_max
							<< " Stop the code and increase N_list_elements_max. nodes[" << i_node << "].N_list_elements=" << nodes[i_node].N_list_elements <<  endl;
					}
				}
			}

		};

		static void calculate_element_size_and_size_associated_with_nodes(std::vector<node> &nodes, std::vector<element> &elements)
		{
            //Calculate element area
			for(int i_element = 0; i_element < elements.size(); i_element++)
			{
				// after el.nodes[] are filled and before elements.push_back(el) (or set then push)
				const node &p0 = nodes[elements[i_element].nodes[0]];
				const node &p1 = nodes[elements[i_element].nodes[1]];
				const node &p2 = nodes[elements[i_element].nodes[2]];

				elements[i_element].size = 0.5 * std::abs( (p1.x - p0.x) * (p2.y - p0.y)
										 -(p1.y - p0.y) * (p2.x - p0.x));

	//		            cout << p0.x << " " << p0.y << endl
	//		            	 << p1.x << " " << p1.y << endl
	//						 << p2.x << " " << p2.y << endl;
	//
	//		            int i11111 = 1;
			}

		    //Check sum area of all elements => should be equal to the area of the computational domain
		    for(int i_node = 0; i_node < nodes.size(); i_node++)
		    {
		    	nodes[i_node].size_associated_with_a_node = 0;
		    }


		    for(int i_node = 0; i_node < nodes.size(); i_node++)
		    {
		    	for(int i_element_counter = 0; i_element_counter < nodes[i_node].N_list_elements; i_element_counter++)
		    	{
		    		//Each node is associated with 1/3 of elements area
		    		int i_element = nodes[i_node].list_elements[i_element_counter];
		    		nodes[i_node].size_associated_with_a_node += elements[i_element].size / 3.0;
		    	}
		    }
		};

		static void build_stencils_radius(std::vector<node> &nodes, std::vector<element> &elements, const int stencil_radius_max)
		{
		    const int N = (int)nodes.size();

		    // Angle tolerance (radians) used to decide whether two neighbors are on the "same ray".
		    // For meshes with exact collinearity (e.g., structured grids), 1e-12 is fine.
		    // If you want to treat near-collinear directions as the same, increase it (e.g., 1e-8 .. 1e-6).
		    constexpr double angle_eps = 1e-5;

		    for(int s = 0; s < N; ++s)
		    {
		        std::vector<int> r_tmp;
		        for(int i_element_count = 0; i_element_count < nodes[s].N_list_elements; i_element_count++)
		        {
		        	int i_element = nodes[s].list_elements[i_element_count];
		        	for(int i_node_count = 0; i_node_count < N_nodes_per_element; i_node_count++)
					{
		        		if(elements[i_element].nodes[i_node_count] != s)
		        		{
		        			r_tmp.push_back(elements[i_element].nodes[i_node_count]);
		        		}
					}
		        }

		        //Remove duplicate nodes
		        unique_inplace(r_tmp);

		        for(int i_stencil_radius = 1; i_stencil_radius < stencil_radius_max; i_stencil_radius++)
		        {
		        	int r_tmp_size_initial = r_tmp.size();
		        	for(int s_counter = 0; s_counter < r_tmp_size_initial; s_counter++)
		        	{
						int s1 = r_tmp[s_counter];
		        		for(int i_element_count = 0; i_element_count < nodes[s1].N_list_elements; i_element_count++)
						{
							int i_element = nodes[s1].list_elements[i_element_count];
							for(int i_node_count = 0; i_node_count < N_nodes_per_element; i_node_count++)
							{
								if((elements[i_element].nodes[i_node_count] != s) * (elements[i_element].nodes[i_node_count] != s1))
								{
									r_tmp.push_back(elements[i_element].nodes[i_node_count]);
								}
							}
						}
		        	}

					//Remove duplicate nodes
					unique_inplace(r_tmp);
		        }

		        // Geometric post-processing:
		        // - sort neighbors around the center node (clockwise/CCW)
		        // - remove nodes "behind" others by keeping the closest per ray
		        sort_and_cull_same_ray_keep_closest(s, r_tmp, nodes, angle_eps);

		        //The list should not contain index of the central node s
		        nodes[s].N_list_nodes_stencil_radius = r_tmp.size();
		        if(nodes[s].N_list_nodes_stencil_radius < N_list_nodes_stencil_radius_max)
		        {
					for(int i_counter = 0;  i_counter < nodes[s].N_list_nodes_stencil_radius; i_counter++)
					{
						nodes[s].list_nodes_stencil_radius[i_counter] = r_tmp[i_counter];
					}

					//Print sorted nodes
					if(0)
					{
						SaveDataToFile_node_stencil_radius(nodes, s);
						SaveDataToFile_node_stencil_radius_with_mesh(nodes, elements, s, stencil_radius_max);
						int i111111 = 1;
					}
		        }
		        else
		        {
					cout << "Reached N_list_nodes_stencil_radius_max=" << N_list_nodes_stencil_radius_max
						<< " Stop the code and increase N_list_nodes_stencil_radius_max. nodes[" << s << "].N_list_nodes_stencil_radius=" << nodes[s].N_list_nodes_stencil_radius <<  endl;
					exit(EXIT_FAILURE);
		        }

		        r_tmp.clear();
		    }
		};


};


#endif //End of Convection_Diffusion_problem_2D_H
