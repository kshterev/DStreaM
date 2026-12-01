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

#include "iostream"
#include <stdio.h>
#include <stdlib.h>

#include "math.h"

#include <chrono>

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

//return maximum value
#define maximum(a, b) (((a) > (b)) ? (a) : (b))

//return minimum value
#define minimum(a,b) (((a) < (b)) ? (a) : (b))


//Receive result from standard function atan2 and transform angle from 0 to 2*M_PI
#define atan2_from_0_to_2pi(atan2_standard) (0.0 <= (atan2_standard) ? (atan2_standard) : (2.0 * M_PI + (atan2_standard)))

//Define sufficiently small number need for check coordinates coincide
#define epsilon_coordinates 1e-12


//Maximum number of neighbor nodes
#define N_neighbour_nodes_conv_max 128
#define N_neighbour_nodes_conv_Downwind_max 128
//Structure contains all information about node:
//variales,
//neighbour nodes used in numerical scheme for approximation of convective terms
struct node_struct
{
	//List contains neighbor nodes for approximation of convective terms
	int neighbour_nodes_conv_array_index[N_neighbour_nodes_conv_max];

	//Variables defined in the node
//	double fi, u, v, w, x, y, z, Gamma, rho;
	double fi, u, v, x, y;
	//Exact solution obtained by tracing streamlines because Gamma=0
	double fi_sol;

	//Spatial steps.
	//hx1 = x0 - x1
	//hx2 = x0 - x2
	//hy1 = y0 - y1
	//hy2 = y0 - y2
	double hx1, hx2, hy1, hy2;

	//The average velocities of the element used to calculate fi
	//ua and va could be obtained from u and v at each vertex:
	//ua = u0 + b * (u0 - u1) + b * (u0 - u2)
	//va = v0 + b * (v0 - v1) + b * (v0 - v2)
	//It is a good approximation (good results) for b=-0.25
	//uab and vab are ua and va are calculated using b
	double ua, va;

	//Difference according exact solution, when it is available
	double error_sol;

	//size associated with a node (area in 2D)
	double size_associated_with_a_node;

	//N_neighbour_nodes_conv - Number of neighbor nodes for approximation of convective terms
	//neighbour_nodes_conv - selected neighbors with minimal angle between angular bisector and average field velocity of a sector
	int N_neighbour_nodes_conv;
	int I1, I2;
//	int neighbour_nodes_conv;

	node_struct(void)
	{
		//Intialize variables
		fi = -100;
		fi_sol = -100;
		u = -100;
		v = -100;
		x = -100;
		y = -100;
		hx1 = -100;
		hx2 = -100;
		hy1 = -100;
		hy2 = -100;
		error_sol = -100;
		ua = -100;
		va = -100;
		size_associated_with_a_node = 0;
		I1 = -100;
		I2 = -100;

		N_neighbour_nodes_conv = 0;
		for(int counter = 0; counter < N_neighbour_nodes_conv_max; counter ++)
		{
			//Set invalid index to find if the index is used before set
			neighbour_nodes_conv_array_index[counter] = -100;
		}
	}
};


class Convection_Diffusion_problem_2D
{
	private:
		//Index of arrays
		int Iter;
		int im3, im2, im1, i, i1, i2, i3, jm3, jm2, jm1, j, j1, j2, j3;
		int N_with_offset_x, N_with_offset_y, N_with_offset_a;
		double * x_storage, * y_storage, * fi_storage, * dfdx_storage, * dfdy_storage, * d2fdxdy_storage, * u_storage, * v_storage, * rho_storage, * Gamma_storage, hx, hy;
		int * Sector_number_storage;
		//Pointer to element with coordinate i=0, j=0
		double * x_pointer, * y_pointer, * fi_pointer, * dfdx_pointer, * dfdy_pointer, * d2fdxdy_pointer, * u_pointer, * v_pointer, * rho_pointer, * Gamma_pointer;
		int * Sector_number_pointer;


		node_struct * nodes_storage, * nodes_pointer;

		//Convert index from 2D to 1D arrays
		#define index_array(i,j) ((i) + (j) * (N_with_offset_x))

		#define dfdx(i,j) dfdx_pointer[index_array(i,j)]
		#define dfdy(i,j) dfdy_pointer[index_array(i,j)]
		#define d2fdxdy(i,j) d2fdxdy_pointer[index_array(i,j)]

// 		#define x(i) x_pointer[i]
// 		#define y(j) y_pointer[j]
// 		#define fi(i,j) fi_pointer[index_array(i,j)]
// 		#define rho(i,j) rho_pointer[index_array(i,j)]
// 		#define u(i,j) u_pointer[index_array(i,j)]
// 		#define v(i,j) v_pointer[index_array(i,j)]
// 		#define Gamma(i,j) Gamma_pointer[index_array(i,j)]

		//Macro Overload
		#define CAT( A, B ) A ## B
		#define SELECT( NAME, NUM ) CAT( NAME ## _, NUM )

		#define GET_COUNT( _1, _2, COUNT, ... ) COUNT
		#define VA_SIZE( ... ) GET_COUNT( __VA_ARGS__, 2, 1 )

		#define VA_SELECT( NAME, ... ) SELECT( NAME, VA_SIZE(__VA_ARGS__) )(__VA_ARGS__)


		//Overloaded macros
		#define node( ... ) VA_SELECT( node, __VA_ARGS__ )
		#define x( ... ) VA_SELECT( x, __VA_ARGS__ )
		#define y( ... ) VA_SELECT( y, __VA_ARGS__ )
		#define fi( ... ) VA_SELECT( fi, __VA_ARGS__ )
		#define rho( ... ) VA_SELECT( rho, __VA_ARGS__ )
		#define u( ... ) VA_SELECT( u, __VA_ARGS__ )
		#define v( ... ) VA_SELECT( v, __VA_ARGS__ )
		#define Gamma( ... ) VA_SELECT( Gamma, __VA_ARGS__ )
		#define error_sol( ... ) VA_SELECT( error_sol, __VA_ARGS__ )

		//Macros that receive 1 arguments - index of array
		#define node_1(index) nodes_pointer[index]
		#define x_1(index) nodes_pointer[index].x
		#define y_1(index) nodes_pointer[index].y
		#define fi_1(index) nodes_pointer[index].fi
		#define rho_1(index) nodes_pointer[index].rho
		#define u_1(index) nodes_pointer[index].u
		#define v_1(index) nodes_pointer[index].v
		#define Gamma_1(index) nodes_pointer[index].Gamma
		#define error_sol_1(index) nodes_pointer[index].error_sol

		//Macros that receive 2 arguments - index according Cartesian coordinates for 2D case
		#define node_2(i,j) nodes_pointer[index_array(i,j)]
		#define x_2(i,j) nodes_pointer[index_array(i,j)].x
		#define y_2(i,j) nodes_pointer[index_array(i,j)].y
		#define fi_2(i,j) nodes_pointer[index_array(i,j)].fi
		#define rho_2(i,j) nodes_pointer[index_array(i,j)].rho
		#define u_2(i,j) nodes_pointer[index_array(i,j)].u
		#define v_2(i,j) nodes_pointer[index_array(i,j)].v
		#define Gamma_2(i,j) nodes_pointer[index_array(i,j)].Gamma
		#define error_sol_2(i,j) nodes_pointer[index_array(i,j)].error_sol


		//Sector number of applied convective term approximation
		#define Sector_number(i,j) Sector_number_pointer[index_array(i,j)]


		//Residual
		double fi_old, r_fi_max;

		bool isMatrixes;

		//times
		double time_calc;

	public:
		Convection_Diffusion_problem_2D(void);
		~Convection_Diffusion_problem_2D(void);
		void calculate(void);
		void print(void);
		void SaveDataToFile(void);
		void delete_matrixes(void);
		//Compare the numerical solution with Smith and Hutton exact solution
		void Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution(void);
		double Exact_SmithHutton(double const xCheck_TAS, double const yCheck_TAS,
								 double const xSLb, double const ySLb);
		
		//Number of calculated nodes in mesh - whithout boundary conditions
		int Nx, Ny, Ni;
		//Convective terms approximation scheme use nodes in a range of indexes according calculated node I0 [-range, 0, range]
		int range_conv_terms_approx;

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
		//error_sol between numerical solution and exact one when it is available for computational domain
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

		double area_computation_domain, area_computation_domain_node_sum;
};


#endif //End of Convection_Diffusion_problem_2D_H
