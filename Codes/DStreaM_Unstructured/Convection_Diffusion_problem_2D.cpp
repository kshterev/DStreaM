#include <string>
#include <cmath>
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

#include "Convection_Diffusion_problem_2D.h"

//This struct is used to sort data according x, y and z position
typedef struct
{
	double x, y, z;
	//Indexes for Cartesian coordinates
	int i;

} position_t;

////function used to sort array of int variables
//int sort_xyz(void const *a, void const *b)
//{
//	position_t *pa, *pb;
//
//	pa = (position_t *) a;
//	pb = (position_t *) b;
//
//	if( pa->x < pb->x) return -1;
//	if( pa->x > pb->x) return 1;
//
//	if( pa->y < pb->y) return -1;
//	if( pa->y > pb->y) return 1;
//
//	if( pa->z < pb->z) return -1;
//	if( pa->z > pb->z) return 1;
//
//	return 0;
//}

#define pow2(a,b) ((a)*(a))

#define epsilon epsilon_coordinates

//function used to sort array of floating point variables - put here sorting function to be sure that qsort can access it.
int sort_xyz_floating_poit(void const *a, void const *b)
{
	position_t *pa, *pb;

	pa = (position_t *) a;
	pb = (position_t *) b;

	if((epsilon < fabs(pa->x - pb->x)) * (pa->x < pb->x)) return -1;
	if((epsilon < fabs(pa->x - pb->x)) * (pa->x > pb->x)) return  1;

	if((epsilon < fabs(pa->y - pb->y)) * (pa->y < pb->y)) return -1;
	if((epsilon < fabs(pa->y - pb->y)) * (pa->y > pb->y)) return  1;

	if((epsilon < fabs(pa->z - pb->z)) * (pa->z < pb->z)) return -1;
	if((epsilon < fabs(pa->z - pb->z)) * (pa->z > pb->z)) return  1;

	return 0;
}


inline double cross2D(double ax, double ay, double bx, double by)
{
    return ax*by - ay*bx;
}

bool vector_in_sector(double e0x, double e0y,
                      double e1x, double e1y,
                      double wx,  double wy)
{
    const double eps = 1e-12;

    double c01 = cross2D(e0x, e0y, e1x, e1y);
    if (std::fabs(c01) < eps) return false; // e0 and e1 almost collinear → bad triangle

    double c0w = cross2D(e0x, e0y, wx,  wy);
    double cw1 = cross2D(wx,  wy,  e1x, e1y);

    if (c01 > 0.0) {
        // e1 is CCW from e0 → inside if w is also between them CCW
        return c0w >= -eps && cw1 >= -eps;
    } else {
        // e1 is CW from e0 → inequalities reversed
        return c0w <= eps && cw1 <= eps;
    }
}



Convection_Diffusion_problem_2D::Convection_Diffusion_problem_2D(void)
{
	isMatrixes = false;
	radius_conv_terms_approx = 2;

	Nx = 11;
	Ny = 11;

	uC = 0.50;
	vC = 0.25;
	rhoC = 1.0;
	GammaC = 0.001;

	Ni = 150;
	epsilon_fi = 10e-12;
	alpha_fi = 0.90;

	x_b = 0;
	x_e = 1;
	y_b = 0;
	y_e = 1;

	problem_number = 0;
	alpha_Smith_Hutton = 10;

	//Initialise pointers
	//nodes = NULL;
	//elements = NULL;

}

Convection_Diffusion_problem_2D::~Convection_Diffusion_problem_2D(void)
{
}


void Convection_Diffusion_problem_2D::calculate(void)
{
	//Number of elements of 2D arrays
	int Na = Nx * Ny;

	hx = (x_e - x_b) / (Nx - 1);
	hy = (y_e - y_b) / (Ny - 1);

	//Assume that hx = hy
	double h = hx;

	// Defaults
	double Lx = 1.0, Ly = 1.0;

//	try {
		gmsh::initialize();
		//Set General.Terminal to 0 to skip print information
		//Set General.Terminal to 1 to print information
		gmsh::option::setNumber("General.Terminal", 0);

		//Add appropriate model
		////Structured triangular mesh
		//gmsh::model::add("rect_tri_uniform");
		////Unstructured triangular mesh
		gmsh::model::add("rect_tri_unstructured");

		int surface_tag = -1;
		//For reference
		int nx = 0, ny = 0;
		double hx_eff, hy_eff;

		build_rectangle_geometry_transfinite(x_b, x_e, y_b, y_e, h, surface_tag, nx, ny, hx_eff, hy_eff);

		gmsh::model::mesh::generate(2);

		// Optional: save mesh for inspection
		string FileName_mesh = "mesh.rC_" + std::to_string(radius_conv_terms_approx) + ".Nx_" + std::to_string(Nx) + ".Ny_" + std::to_string(Ny) + ".msh";
		gmsh::write(FileName_mesh);

		//std::vector<node> nodes;
		//std::vector<element> elements;
		std::unordered_map<std::size_t, int> nodeTag2idx;

		extract_nodes_and_triangles(surface_tag, this->nodes, this->elements, nodeTag2idx);
//		build_node_to_element(this->nodes, this->elements);

		//Start measure calculation time including ordering of the nodes
		auto t0 = std::chrono::steady_clock::now();//clock_t::now();

//		std::vector<std::vector<int>> adj;
		build_node_adjacency_to_elements(this->nodes, this->elements);

		calculate_element_size_and_size_associated_with_nodes(this->nodes, this->elements);

		check_area_asigned_to_elements_and_nodes(this->nodes, this->elements, x_b, x_e, y_b, y_e,
				area_computation_domain,
				area_computation_domain_element_sum,
				area_computation_domain_node_sum);

		build_stencils_radius(this->nodes, this->elements, radius_conv_terms_approx);

//		std::cout << "Rectangle: Lx=" << Lx << ", Ly=" << Ly << "\n";
//		std::cout << "Requested h=" << h << " -> divisions nx=" << nx << ", ny=" << ny
//				  << " => effective steps hx=" << hx << ", hy=" << hy << "\n";
		{
			int width_between_columns = 12;

			std::cout << std::setw(20) << "rC_" + std::to_string(radius_conv_terms_approx) + ".Nx_" + std::to_string(Nx) + ".Ny_" + std::to_string(Ny)
				<< std::setw(6) << "nodes" << std::setw(6) << this->nodes.size()
				<< std::setw(12) << "elements" << std::setw(9) << this->elements.size() << " ";
		}

		N_nodes = (int)this->nodes.size();
		N_elements = (int)this->elements.size();

		gmsh::finalize();
//	}
//	catch (const std::exception &e) {
//		std::cerr << "ERROR: " << e.what() << "\n";
//		try { gmsh::finalize(); } catch (...) {}
//		exit(0);
//	}

	for(int i = 0; i < N_nodes; i++)
	{
		isMatrixes = true;

		//Initialize variables
		nodes[i].fi = 0;
		nodes[i].fi_sol = 0;
		nodes[i].u = 0;
		nodes[i].v = 0;
		nodes[i].ua = 0;
		nodes[i].va = 0;
		nodes[i].I1 = -1000;
		nodes[i].I2 = -1000;

		//Set boundary conditions to nodes
		nodes[i].boundary_node = NODE_INTERNAL_SOLVE;
		if(nodes[i].x < x_b + epsilon_coordinates)
		{
			nodes[i].boundary_node = NODE_BOUNDARY_SKIP;
		}
		else if(nodes[i].y < y_b + epsilon_coordinates)
		{
			nodes[i].boundary_node = NODE_BOUNDARY_SKIP;
		}
		else if(x_e - epsilon_coordinates < nodes[i].x)
		{
			nodes[i].boundary_node = NODE_BOUNDARY_SKIP;
		}
		else if(y_e - epsilon_coordinates < nodes[i].y)
		{
			nodes[i].boundary_node = NODE_BOUNDARY_SKIP;
		}

		//Set Boundary Conditions
		if(problem_number == problem_number_Advection_of_a_step_profile)
		{
			nodes[i].u = uC;
			nodes[i].v = vC;

			double a_exact = 0;
			if(epsilon < fabs(uC)) a_exact = vC / uC;

			if(a_exact * nodes[i].x <= nodes[i].y)
			{
				//Set Boundary Conditions for x=0 and y=1
				nodes[i].fi = 1;
			}
			else
			{
				//Set Boundary Conditions for x=1 and y=0
				nodes[i].fi = 0;
			}

			if((nodes[i].x < epsilon_coordinates) * (nodes[i].y < epsilon_coordinates))
			{
				//Set fi at (0,0) to be 0.5 (middle value) because this node is used in the scheme while it is not used in upwind and TVD schemes
				nodes[i].fi = 0.5;
			}

			nodes[i].fi_sol = nodes[i].fi;

			//Set initial boundary conditions
			if(x_b + epsilon_coordinates < nodes[i].x) nodes[i].fi = 0;

			//Set point at the outlet to be calculated from scheme
			if(nodes[i].boundary_node == NODE_BOUNDARY_SKIP)
			{
				if(0 < nodes[i].u)
				{
					if(x_e - epsilon_coordinates < nodes[i].x)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].x < x_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}

				if(0 < nodes[i].v)
				{
					if(y_e - epsilon_coordinates < nodes[i].y)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].y < y_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
			}

		}
		else if(problem_number == problem_number_Advection_of_a_double_step_profile)
		{
			nodes[i].u = uC;
			nodes[i].v = vC;

			double a_exact = 0;
			if(epsilon < fabs(uC)) a_exact = vC / uC;

			double y_double_step_min = 0.0;
			double y_double_step_max = 0.3;

			if((a_exact * nodes[i].x - epsilon_coordinates <= nodes[i].y) && (nodes[i].y <= y_double_step_max + a_exact * nodes[i].x + epsilon_coordinates))
			{
				//Set Boundary Conditions for x=0 and y=1
				nodes[i].fi = 1;
			}
			else
			{
				//Set Boundary Conditions for x=1 and y=0
				nodes[i].fi = 0;
			}
			nodes[i].fi_sol = nodes[i].fi;

			//Set initial boundary conditions
			if(x_b + epsilon_coordinates < nodes[i].x) nodes[i].fi = 0;

			//Set point at the outlet to be calculated from scheme
			if(nodes[i].boundary_node == NODE_BOUNDARY_SKIP)
			{
				if(0 < nodes[i].u)
				{
					if(x_e - epsilon_coordinates < nodes[i].x)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].x < x_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}

				if(0 < nodes[i].v)
				{
					if(y_e - epsilon_coordinates < nodes[i].y)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].y < y_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
			}

		}
		else if(problem_number == problem_number_Advection_of_a_sinusoidal_profile)
		{
			nodes[i].u = uC;
			nodes[i].v = vC;

			double a_exact = 0;
			if(epsilon < fabs(uC)) a_exact = vC / uC;

			double y_double_step_min = 0.0;
			double y_double_step_max = 0.3414;

			//fi(i,j) = sin(0.5 * M_PI * maximum(1.0 - (fabs(y(i,j)-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));

			double y_local = nodes[i].y - a_exact * nodes[i].x;
			nodes[i].fi = sin(0.5 * M_PI * maximum(1.0 - (fabs(y_local-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));
			nodes[i].fi_sol = nodes[i].fi;

			//Set initial boundary conditions
			if(x_b + epsilon_coordinates < nodes[i].x) nodes[i].fi = 0;

			//Set point at the outlet to be calculated from scheme
			if(nodes[i].boundary_node == NODE_BOUNDARY_SKIP)
			{
				if(0 < nodes[i].u)
				{
					if(x_e - epsilon_coordinates < nodes[i].x)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].x < x_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}

				if(0 < nodes[i].v)
				{
					if(y_e - epsilon_coordinates < nodes[i].y)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].y < y_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
			}

		}
		else if(problem_number == problem_number_Advection_of_a_smooth_sinusoidal_profile)
		{
			nodes[i].u = uC;
			nodes[i].v = vC;

			double a_exact = 0;
			if(epsilon < fabs(uC)) a_exact = vC / uC;

			double y_double_step_min = 0.0;
			double y_double_step_max = 0.3414;

			//fi(i,j) = sin(0.5 * M_PI * maximum(1.0 - (fabs(y(i,j)-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));

			double y_local = nodes[i].y - a_exact * nodes[i].x;
			//nodes[i].fi = sin(0.5 * M_PI * maximum(1.0 - (fabs(y_local-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));

			double k = 5;
	        if((0 < y_local) * (y_local < M_PI/k))
	        {
	        	nodes[i].fi = sin(k*y_local) * sin(k*y_local);
	        }
	        else
	        {
	        	nodes[i].fi = 0;
	        }

			nodes[i].fi_sol = nodes[i].fi;

			//Set initial boundary conditions
			if(x_b + epsilon_coordinates < nodes[i].x) nodes[i].fi = 0;

			//Set point at the outlet to be calculated from scheme
			if(nodes[i].boundary_node == NODE_BOUNDARY_SKIP)
			{
				if(0 < nodes[i].u)
				{
					if(x_e - epsilon_coordinates < nodes[i].x)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].x < x_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}

				if(0 < nodes[i].v)
				{
					if(y_e - epsilon_coordinates < nodes[i].y)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
				else
				{
					if(nodes[i].y < y_b + epsilon_coordinates)
					{
						nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
					}
				}
			}

		}
		else if(problem_number == problem_number_horizontal)
		{
			nodes[i].u = uC;
			nodes[i].v = vC;

			if(nodes[i].y <= y_b + 0.5*(y_e - y_b))
			{
				//Set Boundary Conditions, when bottom half of the field (y <= 1/2)
				nodes[i].fi = 0;
			}
			else
			{
				//Set Boundary Conditions, when top half of the field (y > 1/2)
				nodes[i].fi = 1;
			}
			nodes[i].fi_sol = nodes[i].fi;
		}
		else if(problem_number == problem_number_Smith_Hutton_half_comp_domain) //This is last case
		{
			//Calculate Stuth-Hutton problem
			nodes[i].u =  2.0*max(y_b,nodes[i].y)*(1.0 - pow(max(x_b,nodes[i].x),2));
			nodes[i].v = -2.0*max(x_b,nodes[i].x)*(1.0 - pow(max(y_b,nodes[i].y),2));

// 			//Set boundary values for the velocities
// 			if((x(i) - x_b) < epsilon_coordinates)
// 			{
// 				int i_BC = 0;
// 				u(i,j) =  2.0*y(j)*(1.0 - pow(x(i_BC),2));
// 				v(i,j) = -2.0*x(i_BC)*(1.0 - pow(y(j),2));
// 			}
// 			if((y(j) - y_b) < epsilon_coordinates)
// 			{
// 				int j_BC = 0;
// 				u(i,j) =  2.0*y(j_BC)*(1.0 - pow(x(i),2));
// 				v(i,j) = -2.0*x(i)*(1.0 - pow(y(j_BC),2));
// 			}

			//Set initial guess for computational domain and BC for x=x_b and y=y_e
			nodes[i].fi = nodes[i].fi = 1.0 - tanh(alpha_Smith_Hutton);;

			//Set values for inlet boundary conditions at y=y_b
			if((nodes[i].y - y_b) < epsilon_coordinates)
			{
				nodes[i].fi = 1.0 + tanh(alpha_Smith_Hutton*(2.0*max(x_b,nodes[i].x) + 1.0));
			}
			nodes[i].fi_sol = nodes[i].fi;
		}
		else if(problem_number == problem_number_Smith_Hutton)
		{
			////Calculate Stuth-Hutton problem
			//u(i,j) =  2.0*max(y_b,y(i,j))*(1.0 - pow(max(x_b,x(i,j)),2));
			//v(i,j) = -2.0*max(x_b,x(i,j))*(1.0 - pow(max(y_b,y(i,j)),2));

			nodes[i].u =  2.0*nodes[i].y*(1.0 - pow(nodes[i].x,2));
			nodes[i].v = -2.0*nodes[i].x*(1.0 - pow(nodes[i].y,2));

			//Set exact solution
			//nodes[i].fi = 1.0 + tanh(alpha_Smith_Hutton*(2.0*max(x_b,nodes[i].x) + 1.0));
			nodes[i].fi_sol = Exact_SmithHutton(nodes[i].x, nodes[i].y, -0.5, 0.0);

			//Set initial guess for computational domain and BC for x=x_b and y=y_e
			nodes[i].fi = 0;//fi(i,j) = 1.0 - tanh(alpha_Smith_Hutton);

			//Set values at the inlet boundary conditions at y=y_b
			if(nodes[i].boundary_node == NODE_BOUNDARY_SKIP)
			{
				if((nodes[i].y - y_b) < epsilon_coordinates)
				{
					//nodes[i].fi = 1.0 + tanh(alpha_Smith_Hutton*(2.0*max(x_b,nodes[i].x) + 1.0));
					nodes[i].fi = 1.0 + tanh(alpha_Smith_Hutton*(-2.0*sqrt(pow(nodes[i].x,2) + pow(nodes[i].y,2)) + 1.0)); // Preserve original numerical boundary data.
				}

				//Set point at the outlet to be calculated from scheme
				if((x_b + 0.5 * (x_e - x_b) < nodes[i].x) * (fabs(nodes[i].y - y_b) < epsilon_coordinates))
				{
					nodes[i].boundary_node = NODE_BOUNDARY_SOLVE;
				}
			}


		}
		else// if(problem_number == problem_half_x) //This is last case
		{
			nodes[i].u = uC;
			nodes[i].v = vC;

			if(((nodes[i].x - (x_b + 0.5*(x_e - x_b))) < epsilon_coordinates))
			{
				//Set Boundary Conditions for x belongs [x_e, 0.5*(x_e - x_b)] for all y
				nodes[i].fi = 1;
			}
			else
			{
				//Set Boundary Conditions for x belongs (0.5*(x_e - x_b), x_e] for all y
				nodes[i].fi = 0;
			}
			nodes[i].fi_sol = nodes[i].fi;
		}


		//Calculate spatial steps at nodes on boundaries
		if((nodes[i].boundary_node == NODE_BOUNDARY_SKIP) + (nodes[i].boundary_node == NODE_BOUNDARY_SOLVE))
		{
			//The node has two neighbour nodes on boundaries
			nodes[i].hx = 0;
			nodes[i].hy = 0;
			for(int i_counter = 0; i_counter < nodes[i].N_list_nodes_stencil_radius; i_counter++)
			{
				int i_check = nodes[i].list_nodes_stencil_radius[i_counter];
				if(fabs(nodes[i].y - nodes[i_check].y) < epsilon_coordinates)
				{
					//The neigbour node is on the same horizontal boundary => add half of the distance between nodes
					nodes[i].hx += 0.5 * fabs(nodes[i].x - nodes[i_check].x);
				}

				if(fabs(nodes[i].x - nodes[i_check].x) < epsilon_coordinates)
				{
					//The neigbour node is on the same vertical boundary => add half of the distance between nodes
					nodes[i].hy += 0.5 * fabs(nodes[i].y - nodes[i_check].y);
				}
			}
		}
	}



	//Determine upwind triangle
	for(int i = 0; i < N_nodes; i++)
	{
		//if(0)
		if((nodes[i].boundary_node == NODE_BOUNDARY_SOLVE) + (nodes[i].boundary_node == NODE_INTERNAL_SOLVE))
		{
			//The node is inside and will be calculated
			bool found_sector = false;

			//Set max when condition is inappropriate
			#define sector_condition_max 1e10

			//Determine sector according average velocity of each of the sectors
			//Calculate average velocity at each sector.
			//The number of sectors is equal to the number of the neighbors nodes in a range that are not behind each other
			float cos_m_V_max = -sector_condition_max;
			float cos_m_V_min =  sector_condition_max;
			//i_sector_conv - selected neighbors with minimal angle between angular bisector and average field velocity of a sector
			int i_sector_conv = 0;
			int i_neighbour_node1 = i_sector_conv;
			int i_neighbour_node2 = (i_neighbour_node1 + 1) % (nodes[i].N_list_nodes_stencil_radius);
			int I1 = nodes[i].list_nodes_stencil_radius[i_neighbour_node1];
			int I2 = nodes[i].list_nodes_stencil_radius[i_neighbour_node2];

			//Common algorithm to determine the sector related on average velocity
			//On boundary nodes which are calculated there is no triangle (sector) between first and last node
			//=> in this case is reduced by 1 the counter.
			for(i_neighbour_node1 = 0; i_neighbour_node1 < nodes[i].N_list_nodes_stencil_radius - (nodes[i].boundary_node == NODE_BOUNDARY_SOLVE); i_neighbour_node1++)
			{
				//Determine next node
				i_neighbour_node2 = (i_neighbour_node1 + 1) % (nodes[i].N_list_nodes_stencil_radius);
				//Index in global array
				int I1_check = nodes[i].list_nodes_stencil_radius[i_neighbour_node1];
				int I2_check = nodes[i].list_nodes_stencil_radius[i_neighbour_node2];

				////Calculate average velocities for each sector
				float u_field_average_sector_tmp = 0.25*(2*nodes[i].u + nodes[I1_check].u + nodes[I2_check].u);
				float v_field_average_sector_tmp = 0.25*(2*nodes[i].v + nodes[I1_check].v + nodes[I2_check].v);

				//If none of nodes satisfy this condition the local velocity is steady state;
				//therefore, is not important which sector will be selected.
				if((epsilon < fabs(u_field_average_sector_tmp))
				+  (epsilon < fabs(v_field_average_sector_tmp))
				//+  (epsilon < w_field_average_sector_tmp)
				)
				{
					float m_local[2];

					//The angle of zero velocity could not be defined

					float x1_local = (nodes[I1_check].x - nodes[i].x);
					float y1_local = (nodes[I1_check].y - nodes[i].y);
					//double z1_local = 0;

					float x2_local = (nodes[I2_check].x - nodes[i].x);
					float y2_local = (nodes[I2_check].y - nodes[i].y);
					//double z2_local = 0;

					//Coordinates of median point between I1 and I2 in local coordinate system (according I0)
					//m_local coordinates are reversed according node I0 to correspond to direction of the velocity vector in the sector.
					m_local[0] = -0.5f*(x1_local + x2_local);
					m_local[1] = -0.5f*(y1_local + y2_local);
					//m_local[2] = -(z1_local + z2_local);

					float m_V = ( m_local[0] * u_field_average_sector_tmp
								+ m_local[1] * v_field_average_sector_tmp
								);

					//Cos between median point of sector (point between I1 and I2) and velocity vector
					//To skip sqrt it is compared cos_m_V^2. To keep correct sign one of the numerators is take as fabs value.
					float cos_m_V = m_V * fabs(m_V)
									/ ((m_local[0] * m_local[0] + m_local[1] * m_local[1])
										* (   u_field_average_sector_tmp * u_field_average_sector_tmp
											+ v_field_average_sector_tmp * v_field_average_sector_tmp
											//+ w_field_average_sector_tmp * w_field_average_sector_tmp
										));

					if(cos_m_V_max < cos_m_V)
					{
						//Use this sector
						cos_m_V_max = cos_m_V;
						i_sector_conv = i_neighbour_node1;
						I1 = I1_check;
						I2 = I2_check;
					}
				}
			}


			//Set the nodes
			nodes[i].I1 = I1;
			nodes[i].I2 = I2;

			//Calculate average velocities in the sector
			nodes[i].ua = 0.25 * (2 * nodes[i].u + 1.0 * nodes[I1].u + 1.0 * nodes[I2].u);
			nodes[i].va = 0.25 * (2 * nodes[i].v + 1.0 * nodes[I1].v + 1.0 * nodes[I2].v);

			//Calculate coefficients
			nodes[i].a1 = nodes[i].ua * (nodes[i].y - nodes[I2].y) - nodes[i].va * (nodes[i].x - nodes[I2].x);
			nodes[i].a2 = nodes[i].va * (nodes[i].x - nodes[I1].x) - nodes[i].ua * (nodes[i].y - nodes[I1].y);

			//Limit the coefficients
			nodes[i].a1 = maximum(0,nodes[i].a1);
			nodes[i].a2 = maximum(0,nodes[i].a2);
			nodes[i].a0 = nodes[i].a1 + nodes[i].a2;

			//Print sorted nodes
			if(0)//(i==146)
			{
				SaveDataToFile_node_stencil_radius(nodes, i);
				int i11111 = 1;
			}
		}

	}

	int Iter = 0;
	//Calculate without change the node order
	if(0)
	{
		do
		{
			//Initialize maximum residual for current iteration
			r_fi_max = 0;

			for(int i = 0; i < N_nodes; i++)
			{
				if((nodes[i].boundary_node == NODE_BOUNDARY_SOLVE) + (nodes[i].boundary_node == NODE_INTERNAL_SOLVE))
				{
					//The node is inside and will be calculated
					//Index of calculated node
					int I1 = nodes[i].I1;
					int I2 = nodes[i].I2;

					fi_old = nodes[i].fi;

					if((nodes[i].a0 > 0.0) && std::isfinite(nodes[i].a0))
					{
						nodes[i].fi = (nodes[i].a1 * nodes[I1].fi + nodes[i].a2 * nodes[I2].fi) / (nodes[i].a0);
					}
					else
					{
						std::cerr << "WARNING: Invalid DStreaM denominator; keeping previous fi."
							<< " Iter=" << Iter << " node=" << i
							<< " (x=" << nodes[i].x << ", y=" << nodes[i].y << ")"
							<< " ua=" << nodes[i].ua << " va=" << nodes[i].va
							<< " a1=" << nodes[i].a1 << " a2=" << nodes[i].a2
							<< " a0=" << nodes[i].a0 << std::endl;
					}

					//Calculate residual
					if(r_fi_max < fabs(fi_old - nodes[i].fi))
					{
						r_fi_max = fabs(fi_old - nodes[i].fi);
					}
					//r_fi_max = 1.0;
				}
			}

			Iter++;
		}
		while((Iter < Ni) && (epsilon_fi < r_fi_max));
	}


	//Sort nodes for solve
	if(1)
	{
		///////////////////////////////////////////////////////////////////////////////////////////
		// ------------------------------------------------------------
		// 1) Count solvable nodes (boundary_solve or internal_solve)
		// ------------------------------------------------------------
		int N_nodes_solve = 0;
		for(int i = 0; i < N_nodes; i++)
		{
			if((nodes[i].boundary_node == NODE_BOUNDARY_SOLVE) + (nodes[i].boundary_node == NODE_INTERNAL_SOLVE))
			{
				N_nodes_solve++;
			}
		}

		// ------------------------------------------------------------
		// 2) Allocate 4 sweep-order arrays (raw new[] as you prefer)
		// ------------------------------------------------------------
		//It is created 4 arrays which hold four directions from four corners of the computational domain
		node_order * node_order1 = nullptr;
		node_order * node_order2 = nullptr;
		node_order * node_order3 = nullptr;
		node_order * node_order4 = nullptr;

		if(node_order1)
		{
	//		node_order1 = nullptr;
			delete[] node_order1;
			node_order1 = nullptr;
		}
		node_order1 = new node_order[N_nodes_solve]();

		if(node_order2)
		{
	//		node_order2 = nullptr;
			delete[] node_order2;
			node_order2 = nullptr;
		}
		node_order2 = new node_order[N_nodes_solve]();

		if(node_order3)
		{
	//		node_order3 = nullptr;
			delete[] node_order3;
			node_order3 = nullptr;
		}
		node_order3 = new node_order[N_nodes_solve]();

		if(node_order4)
		{
	//		node_order4 = nullptr;
			delete[] node_order4;
			node_order4 = nullptr;
		}
		node_order4 = new node_order[N_nodes_solve]();


		// ------------------------------------------------------------
		// 3) Fill node_order1 with all solvable nodes: (x,y,i)
		// ------------------------------------------------------------
		N_nodes_solve = 0;
		for(int i = 0; i < N_nodes; i++)
		{
			if((nodes[i].boundary_node == NODE_BOUNDARY_SOLVE) + (nodes[i].boundary_node == NODE_INTERNAL_SOLVE))
			{
				node_order1[N_nodes_solve].x = nodes[i].x;
				node_order1[N_nodes_solve].y = nodes[i].y;
				//node_order1[N_nodes_solve].a1 = nodes[i].a1;
				//node_order1[N_nodes_solve].a2 = nodes[i].a2;
				//node_order1[N_nodes_solve].a0 = nodes[i].a0;
				node_order1[N_nodes_solve].i = i;
				//node_order1[N_nodes_solve].I1 = nodes[i].I1;
				//node_order1[N_nodes_solve].I2 = nodes[i].I2;
				N_nodes_solve++;
			}
		}


		// ------------------------------------------------------------
		// 4) Copy base list into the other 3 arrays
		//    node_order is POD-like here, so memcpy is OK.
		// ------------------------------------------------------------
		memcpy(node_order2,node_order1,sizeof(node_order)*N_nodes_solve);
		memcpy(node_order3,node_order1,sizeof(node_order)*N_nodes_solve);
		memcpy(node_order4,node_order1,sizeof(node_order)*N_nodes_solve);


		// ------------------------------------------------------------
		// 5) Sort to get the 4 corner sweeps:
		//
		//    SW: j:+, i:+  => (sy=+1, sx=+1)
		//    NE: j:-, i:-  => (sy=-1, sx=-1)
		//    SE: j:+, i:-  => (sy=+1, sx=-1)
		//    NW: j:-, i:+  => (sy=-1, sx=+1)
		// ------------------------------------------------------------
		sort_sweep(node_order1, +1, +1, N_nodes_solve); // SW:  j:+, i:+; Sweep from SW: j:+ , i:+ (start at (0,0))
		sort_sweep(node_order2, -1, -1, N_nodes_solve); // NE:  j:-, i:-; Sweep from NE: j:- , i:- (start at (Nx-1,Ny-1))
		sort_sweep(node_order3, -1, +1, N_nodes_solve); // SE:  j:+, i:-; Sweep from SE: j:+ , i:- (start at (Nx-1,0))
		sort_sweep(node_order4, +1, -1, N_nodes_solve); // NW:  j:-, i:+; Sweep from NW: j:- , i:+ (start at (0,Ny-1))
		///////////////////////////////////////////////////////////////////////////////////////////

		node_order * node_order_use = nullptr;
		do
		{
			//Start iteration each time at different corner of computational domain
			#define N_corners 4
			//Index of computational domain corner
			int i_corner = Iter % N_corners;
			if(i_corner == 0)
			{
				//Start calculation form corner (0,0)
				node_order_use = node_order1;
			}
			else if(i_corner == 1)
			{
				//Start calculation form corner (Nx-1,Ny-1)
				node_order_use = node_order2;
			}
			else if(i_corner == 2)
			{
				//Start calculation form corner (Nx-1,0)
				node_order_use = node_order3;
			}
			else
			{
				//Start calculation form corner (0,Ny-1)
				node_order_use = node_order4;
			}

			//node_order_use = node_order1;
			//cout << "Iter=" << Iter << ", i_corner=" << i_corner << endl;

			//Initialize maximum residual for current iteration
			r_fi_max = 0;

			for(int i_counter = 0; i_counter < N_nodes_solve; i_counter++)
			{
				int i = node_order_use[i_counter].i;
				//int i = node_order1[i_counter].i;
				//if((nodes[i].boundary_node == NODE_BOUNDARY_SOLVE) + (nodes[i].boundary_node == NODE_INTERNAL_SOLVE))
				{
					//The node is inside and will be calculated
					//Index of calculated node
					int I1 = nodes[i].I1;
					int I2 = nodes[i].I2;

					fi_old = nodes[i].fi;

					if((nodes[i].a0 > 0.0) && std::isfinite(nodes[i].a0))
					{
						nodes[i].fi = (nodes[i].a1 * nodes[I1].fi + nodes[i].a2 * nodes[I2].fi) / (nodes[i].a0);
					}
					else
					{
						std::cerr << "WARNING: Invalid DStreaM denominator; keeping previous fi."
							<< " Iter=" << Iter << " node=" << i
							<< " (x=" << nodes[i].x << ", y=" << nodes[i].y << ")"
							<< " ua=" << nodes[i].ua << " va=" << nodes[i].va
							<< " a1=" << nodes[i].a1 << " a2=" << nodes[i].a2
							<< " a0=" << nodes[i].a0 << std::endl;
					}

					//Calculate residual
					if(r_fi_max < fabs(fi_old - nodes[i].fi))
					{
						r_fi_max = fabs(fi_old - nodes[i].fi);
					}
					//r_fi_max = 1.0;

//					int I1 = node_order_use[i_counter].I1;
//					int I2 = node_order_use[i_counter].I2;
//
//					fi_old = nodes[i].fi;
//
//					nodes[i].fi = (node_order_use[i_counter].a1 * nodes[I1].fi + node_order_use[i_counter].a2 * nodes[I2].fi) / (node_order_use[i_counter].a0);
//
//					//Calculate residual
//					if(r_fi_max < fabs(fi_old - nodes[i].fi))
//					{
//						r_fi_max = fabs(fi_old - nodes[i].fi);
//					}
//					//r_fi_max = 1.0;
				}
			}


			//cout << "Iter=" << Iter << endl;

			Iter++;
		}
		while((Iter < Ni) && (epsilon_fi < r_fi_max));


		//Delete arrays
		if(node_order1)
		{
	//		node_order1 = nullptr;
			delete[] node_order1;
			node_order1 = nullptr;
		}

		if(node_order2)
		{
	//		node_order2 = nullptr;
			delete[] node_order2;
			node_order2 = nullptr;
		}

		if(node_order3)
		{
	//		node_order3 = nullptr;
			delete[] node_order3;
			node_order3 = nullptr;
		}

		if(node_order4)
		{
	//		node_order4 = nullptr;
			delete[] node_order4;
			node_order4 = nullptr;
		}
	}

	Iter_keep = Iter;

	//Get clock when clauclations are finished
	auto t1 = std::chrono::steady_clock::now();//clock_t::now();
	auto us = std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
	auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
	time_calc = std::chrono::duration<double>(t1 - t0).count();

	//cout << "Calculation finished!\n";

	//Calculate L1, L2, end Linfinity error norms
//	if(problem_number == problem_number_Smith_Hutton)
//	{
//		Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution();
//		cout << "error_sol_max=" << error_sol_max << ", ";
//	}
//	else
	{
		//Calculate nodal error
		for(int i = 0; i < N_nodes; i++)
		{
			nodes[i].error_sol = nodes[i].fi - nodes[i].fi_sol;
		}

		//Calculate error norms L1, L2, Linfinity;
		//L1 (area-weighted, normalized)
		L1 = 0;
		L2 = 0;
		Linfinity = 0;
		error_sol_max = -100000;
		for(int i = 0; i < N_nodes; i++)
		{
			error_sol_max = maximum(error_sol_max, fabs(nodes[i].error_sol));
			L1 += (1.0/area_computation_domain) * fabs(nodes[i].error_sol) * nodes[i].size_associated_with_a_node;
			L2 += (1.0/area_computation_domain) * pow2((nodes[i].error_sol),2) * nodes[i].size_associated_with_a_node;
		}

		L2 = sqrt(L2);
		Linfinity = error_sol_max;
	}

}


/*
//This function calculate numericaly minimal distance from point to a surface. In this case the surface is Smitgh and Hutton exact solution
Receive: coordinates of checked point xCheck, yCheck and fCheck
Return:  minimal distance (difference) from point to surface
 */
void Convection_Diffusion_problem_2D::Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution(void)
{
	//Calculate fine mesh to capture basic changes in a solution
	//Divisible nodes of the basic mesh MUST coinside to the nodes of numerical calculation to ensure the null difference
	//where the numerical solution is the same as exact
	double x_b_B = x_b;
	double x_e_B = x_e;
	double y_b_B = y_b;
	double y_e_B = y_e;

	//The NxBasic will be arround 10000 number, that is divbisible by Nx
	int NxBasic = Nx*(int)(10000/Nx);
	int NyBasic = Ny*(int)( 5000/Ny);
	int NaBasic = NxBasic * NyBasic;
	
	double * fBasic;
	fBasic = new double[NaBasic];
	
	
	double hxB = (x_e_B - x_b_B) / (NxBasic - 1);
	double hyB = (y_e_B - y_b_B) / (NyBasic - 1);
	
	//Use uniform Cartesian mesh
	#define xB(i) (x_b_B + (i) * hxB)
	#define yB(j) (y_b_B + (j) * hyB)

	//Minimal distance on the power of two
	double distance_min2, x_d, y_d;
	//Coordinates of begin streamline and constant for streamline
	double xSLb = -0.5;
	double ySLb = 0;
	
	//Calculate exact solution in a basic mesh
	for(int jB = 0; jB < NyBasic; jB++)
	{
		for(int iB = 0; iB < NxBasic; iB++)
		{
			//Calculate when check node is in computational domain
			fBasic[iB + jB * NxBasic] = Exact_SmithHutton(xB(iB), yB(jB), xSLb, ySLb);
		}
	}
	
//	error_sol_max = 0;
//	//Check nides from numerical solution
//	for(int j = 1; j < Ny; j++)
//	{
//		for(int i = 0; i < Nx; i++)
//		{
//			//Index of calculated node
//			int I0 = index_array(i,j);
//
//			double xCheck = x(I0);
//			double yCheck = y(I0);
//			double fCheck = fi(I0);
//
//			double distance_min2 = 1e10;
//			double range = 0.25;
//
//// 			for(int jB = 0; jB < NyBasic; jB++)
//// 			{
//// 				for(int iB = 0; iB < NxBasic; iB++)
//// 				{
//
//			//Calculate check point to skip calculations if the numerical solution is the same as exact one
//			double Exact_SmithHutton_Check_coordinates = Exact_SmithHutton(xCheck, yCheck, xSLb, ySLb);
//			distance_min2 = pow2(Exact_SmithHutton_Check_coordinates - fCheck,2);
//
//			//for(int jB = maximum(0,j*(NyBasic/Ny) - (int)(range/hyB)); jB < minimum(NyBasic,j*(NyBasic/Ny) + (int)(range/hyB)); jB++)
//			int jB = maximum(0,j*(NyBasic/Ny) - (int)(range/hyB));
//			do
//			{
//				//for(int iB = maximum(0,i*(NxBasic/Nx) - (int)(range/hxB)); iB < minimum(NxBasic,i*(NxBasic/Nx) + (int)(range/hxB)); iB++)
//				int iB = maximum(0,i*(NxBasic/Nx) - (int)(range/hxB));
//				do
//				{
//					double xCheck_TAS = xB(iB);
//					double yCheck_TAS = yB(jB);
//					double distance_min2_tmp = (pow2(xCheck_TAS - xCheck,2) + pow2(yCheck_TAS - yCheck,2) + pow2(fBasic[iB + jB * NxBasic] - fCheck,2));
//					if(distance_min2_tmp < distance_min2)
//					{
//						distance_min2 = distance_min2_tmp;
//// 						x_d = xCheck_TAS;
//// 						y_d = yCheck_TAS;
//					}
//
//					iB++;
//				}
//				while((iB < minimum(NxBasic,i*(NxBasic/Nx) + (int)(range/hxB))) * (1e-14 < distance_min2));
//
//				jB++;
//			}
//			while((jB < minimum(NyBasic,j*(NyBasic/Ny) + (int)(range/hyB))) * (1e-14 < distance_min2));
//
//
//			error_sol(I0) = sqrt(distance_min2);
//
//			if(error_sol_max < error_sol(I0))
//			{
//				error_sol_max = error_sol(I0);
//			}
//
//		}
//	}
	
// 	//Calculate error of numerical solution compared to exact solution of Smith and Hutton problem
// 	//Boundaries of TAS
// 	double x_b_TAS, x_e_TAS, y_b_TAS, y_e_TAS;
// 	//Number of elements of TAS mesh
// 	int NxTAS, NyTAS, NaTAS;
// 	//i_deep_TAS - denotes how much TAS is recalled
// 	int N_deep_TAS = 3;
// 
// 	//Set TAS mesh and basic boundaries
// 	//The check must include mesh node (xCheck,yCheck) because this ensures 0 when numerical solution is equal to exact solution
// 	//The number of nodes in a mesh minus 1 must be divisible by (2*range_TAS). That guarantee that one of the nodes in a mesh is (xCheck,yCheck)
// 	int range_TAS = 0.5/(0.5*(hx+hy));
// 	//Const to change for local mesh
// 	int NxMultipleConst=100;
// 	int NyMultipleConst=NxMultipleConst/2;
// 
// 	NxTAS = (2*range_TAS)*NxMultipleConst+1;
// 	NyTAS = (2*range_TAS)*NyMultipleConst+1;
// 	NaTAS = NxTAS * NyTAS;
// 
// 
// 	double hxTAS, hyTAS;
// 
// 	//Minimal distance on the power of two
// 	distance_min2 = 1e10;
// 	x_d = xCheck;
// 	y_d = yCheck;
// 	hxTAS = hx;
// 	hyTAS = hy;
// 
// 	int i_deep_TAS = 0;
// 	//for(int i_deep_TAS = 0; i_deep_TAS < N_deep_TAS; i_deep_TAS++)
// 	do
// 	{
// //		//Resolution of TAS
// //		//Range around minimal distance point
// //		if(0 < i_deep_TAS)
// //		{
// //			range_TAS = 2;
// //		}
// //		if(i_deep_TAS == 0)
// //		{
// //			//This level corresponds to numerical mesh - the boundary of computational domain are the same
// //			x_b_TAS = x_b;
// //			x_e_TAS = x_e;
// //			y_b_TAS = y_b;
// //			y_e_TAS = y_e;
// //		}
// //		else
// //		{
// //		}
// 
// //		hxTAS = (2*range_TAS*hxTAS) / (NxTAS - 1);
// //		hyTAS = (y_e_TAS - y_b_TAS) / (NyTAS - 1);
// 
// 
// 		x_b_TAS = x_d - range_TAS*hxTAS;
// 		x_e_TAS = x_d + range_TAS*hxTAS;
// 		y_b_TAS = y_d - range_TAS*hyTAS;
// 		y_e_TAS = y_d + range_TAS*hyTAS;
// 
// 
// 		//Set level boundary conditions around minimal distance coordinates
// 		hxTAS = (x_e_TAS - x_b_TAS) / (NxTAS - 1);
// 		hyTAS = (y_e_TAS - y_b_TAS) / (NyTAS - 1);
// 
// 
// 		//Use uniform Cartesian mesh
// 		#define xTAS(i) (x_b_TAS + (i) * hxTAS)
// 		#define yTAS(j) (y_b_TAS + (j) * hyTAS)
// 
// 		//Calculate exact solution in a basic mesh
// 		//for(int j = 0; j < NyTAS; j++)
// 		int j = 0;
// 		do
// 		{
// 			//for(int i = 0; i < NxTAS; i++)
// 			int i = 0;
// 			do
// 			{
// 				//Calculate when check node is in computational domain
// 				double xCheck_TAS = xTAS(i);
// 				double yCheck_TAS = yTAS(j);
// 				if(((x_b_TAS - epsilon_coordinates) <= xCheck_TAS) * (xCheck_TAS <= (x_e_TAS + epsilon_coordinates))
// 				*  ((y_b_TAS - epsilon_coordinates) <= yCheck_TAS) * (yCheck_TAS <= (y_e_TAS + epsilon_coordinates)))
// 				{
// 					//Calculate exact solution at the mesh nodes
// 					double ac;
// 
// 					double xSL2 = xSLb2;
// 
// 					//Distance from (0,0) to solution streamline
// 					if(1e-14 < fabs(yCheck_TAS - ySLb))
// 					{
// 						double y_SH1 = yCheck_TAS;
// 						if(1e-14 < fabs(xCheck_TAS)) ac=y_SH1/xCheck_TAS;
// 						else ac=1e10;
// 
// 						xSL2 = ((1 + pow(ac,2) - sqrt(1 + pow(ac,4) + pow(ac,2)*(2 - 4*pow(ySLb,2) + 4*pow(xSLb,2)*(-1 + pow(ySLb,2)))))/pow(ac,2))/(2.0);
// 					}
// 
// 					//The equation of streamline from point (xSLb, ySLb)
// 					#define ySL2 (1 + ((1 - xSLb2) * (-1 + ySLb2))/(1 - xSL2))
// 					#define r_corr ((rSLb - sqrt(xSL2 + ySL2)) + sqrt(xCheck_TAS*xCheck_TAS + yCheck_TAS*yCheck_TAS))
// 					double f_Surface = 1.0 + tanh(alpha_Smith_Hutton*(-r_corr/rSLb + 1));
// 
// 					double distance_min2_tmp = (pow2(xCheck_TAS - xCheck,2) + pow2(yCheck_TAS - yCheck,2) + pow2(f_Surface - fCheck,2));
// 					if(distance_min2_tmp < distance_min2)
// 					{
// 						distance_min2 = distance_min2_tmp;
// 						x_d = xCheck_TAS;
// 						y_d = yCheck_TAS;
// 					}
// 				}
// 				
// 				i++;
// 			}
// 			while((i < NxTAS) * (1e-14 < distance_min2));
// 			
// 			j++;
// 		}
// 		while((j < NyTAS) * (1e-14 < distance_min2));
// 
// 		i_deep_TAS++;
// 	}
// 	while((i_deep_TAS < N_deep_TAS) * (1e-14 < distance_min2));
// 
// //	double distance_min2 = ;
// 	return (sqrt(distance_min2));

	delete [] fBasic;
}

/* Exact pure-convection Smith-Hutton reference.
 * (xCheck_TAS,yCheck_TAS): evaluation point in the physical domain.
 * (xSLb,ySLb): point on the transition streamline, normally (-0.5,0).
 */
double Convection_Diffusion_problem_2D::Exact_SmithHutton(
	double const xCheck_TAS, double const yCheck_TAS,
	double const xSLb, double const ySLb)
{
    // Streamline invariant for the pure-convection Smith-Hutton problem.
    // The inlet transition is at (xSLb,ySLb)=(-0.5,0).
    const double x2 = xCheck_TAS*xCheck_TAS;
    const double y2 = yCheck_TAS*yCheck_TAS;
    const double xb2 = xSLb*xSLb;
    const double yb2 = ySLb*ySLb;
    const double psi = x2 + y2 - x2*y2;
    const double psi_b = xb2 + yb2 - xb2*yb2;
    return 1.0 + tanh(alpha_Smith_Hutton*(1.0 - sqrt(psi/psi_b)));
}

void Convection_Diffusion_problem_2D::print(void)
{
// //Print Calculated data
// 	for (i = 0; i < Nx; i++)
// 	{
// 		for (j = 0; j < Ny; j++)
// 		{
// 			//cout << "fi(" << i << "," << j << ") = " << fi(i,j) << " ";
// 			cout << fi(i,j) << " ";
// 		}
// 		cout << "\n";
// 	}

	//Print Problem data
	auto old_flags = std::cout.flags();
	auto old_prec  = std::cout.precision();

	int width_between_columns = 12;
	cout << std::scientific << std::setprecision(5);
	cout << std::setw(width_between_columns) << L1;
	cout << std::setw(width_between_columns) << L2;
	cout << std::setw(width_between_columns) << Linfinity;

	std::cout << std::defaultfloat << std::setprecision(6);

	cout << " u = " << uC << ", v = " << vC
		<< ", rho = " << rhoC << ", Gamma = " << GammaC
		<< ", ";

	//Print Numerical data
	cout << "Nx = " << Nx << ", Ny = " << Ny
		<< ", hx = " << hx << ", hy = " << hy
		<< ", Iter = " << Iter_keep;

	cout << std::scientific << std::setprecision(5) << ", r_fi_max = " << r_fi_max;

//	if(!this->nodes.empty())
//	{
//		std::cout << "#nodes=" << nodes.size()
//				  << ", #elements=" << elements.size();
//	}

	//Print calculation time
	cout << std::fixed << std::setprecision(12) << " time=" << time_calc << "s";

	cout << "\n";

	// restore (optional if you always set explicitly)
	std::cout.flags(old_flags);
	std::cout.precision(old_prec);
}


void Convection_Diffusion_problem_2D::SaveDataToFile(void)
{
	int Ndigits = 12;
	int width_between_columns = Ndigits + 10;

	string FileName = "fi.rC_" + std::to_string(radius_conv_terms_approx) + ".Nx_" + std::to_string(Nx) + ".Ny_" + std::to_string(Ny) + ".txt";

	using namespace std;

	ofstream output_data;
	output_data.open(FileName);

	if(output_data.is_open())
	{
		for(int i = 0; i < N_nodes; i++)
		{
			output_data << std::setw(width_between_columns) << i;

			output_data << std::setiosflags(std::ios::scientific)
						<< std::setprecision(Ndigits);

			output_data << std::setw(width_between_columns) << nodes[i].x;
			output_data << std::setw(width_between_columns) << nodes[i].y;
			output_data << std::setw(width_between_columns) << nodes[i].fi;
			output_data << std::setw(width_between_columns) << nodes[i].u;
			output_data << std::setw(width_between_columns) << nodes[i].v;
			output_data << std::setw(width_between_columns) << nodes[i].boundary_node;
			output_data << std::setw(width_between_columns) << nodes[i].hx;
			output_data << std::setw(width_between_columns) << nodes[i].hy;
			output_data << std::setw(width_between_columns) << nodes[i].fi_sol;
			output_data << std::setw(width_between_columns) << nodes[i].error_sol;
			output_data << endl;
		}

		output_data.close();
	}
	else
	{
		cout << "The program can not open file " << FileName << " to write data." << endl;
	}

}

void Convection_Diffusion_problem_2D::SaveDataToFile_node_stencil_radius(const std::vector<node>& nodes, const int s)
{
	int Ndigits = 12;
	int width_between_columns = Ndigits + 10;

	using namespace std;
	string FileName = "nodes.i_" + std::to_string(s) + ".txt";

	ofstream output_data;
	output_data.open(FileName);

	if(output_data.is_open())
	{
		output_data << std::setw(width_between_columns) << s;

		output_data << std::setiosflags(std::ios::scientific)
					<< std::setprecision(Ndigits);

		output_data << std::setw(width_between_columns) << nodes[s].x;
		output_data << std::setw(width_between_columns) << nodes[s].y;
		output_data << std::setw(width_between_columns) << nodes[s].ua;
		output_data << std::setw(width_between_columns) << nodes[s].va;
		output_data << endl;

		for(int i_counter = 0; i_counter < nodes[s].N_list_nodes_stencil_radius; i_counter++)
		{
			int i_node = nodes[s].list_nodes_stencil_radius[i_counter];
			output_data << std::setw(width_between_columns) << i_node;

			output_data << std::setiosflags(std::ios::scientific)
						<< std::setprecision(Ndigits);

			output_data << std::setw(width_between_columns) << nodes[i_node].x;
			output_data << std::setw(width_between_columns) << nodes[i_node].y;
			output_data << std::setw(width_between_columns) << nodes[i_node].u;
			output_data << std::setw(width_between_columns) << nodes[i_node].v;
			output_data << endl;
		}

		output_data.close();
	}
	else
	{
		cout << "The program can not open file " << FileName << " to write data." << endl;
	}

}

void Convection_Diffusion_problem_2D::SaveDataToFile_node_stencil_radius_with_mesh(const std::vector<node>& nodes, const std::vector<element> &elements, const int s, const int stencil_radius_max)
{
	int Ndigits = 12;
	int width_between_columns = Ndigits + 10;

	using namespace std;
	string FileName = "nodes_with_mesh.i_" + std::to_string(s) + ".txt";

	ofstream output_data;
	output_data.open(FileName);

	if(output_data.is_open())
	{
		/////////////////////////////////////////////////////////////////////////////////////////////////////////
		output_data << "//Data for mesh. Each line contains data for one element: coordinates of 3 vertices (x0,y0), (x1,y1), (x2,y2) which form the element." << endl;
		output_data << std::setiosflags(std::ios::scientific)
					<< std::setprecision(Ndigits);

		//Contains the list of element off the mesh to plot
        std::vector<int> element_list_tmp;
        std::vector<int> r_tmp;
        for(int i_element_count = 0; i_element_count < nodes[s].N_list_elements; i_element_count++)
        {
        	int i_element = nodes[s].list_elements[i_element_count];
        	element_list_tmp.push_back(i_element);
        	for(int i_node_count = 0; i_node_count < N_nodes_per_element; i_node_count++)
			{
        		if(elements[i_element].nodes[i_node_count] != s)
        		{
        			r_tmp.push_back(elements[i_element].nodes[i_node_count]);
        		}
			}
        }

        //Remove duplicate elements and nodes
        unique_inplace(r_tmp);
        unique_inplace(element_list_tmp);

        for(int i_stencil_radius = 1; i_stencil_radius < stencil_radius_max; i_stencil_radius++)
        {
        	int r_tmp_size_initial = r_tmp.size();
        	for(int s_counter = 0; s_counter < r_tmp_size_initial; s_counter++)
        	{
				int s1 = r_tmp[s_counter];
        		for(int i_element_count = 0; i_element_count < nodes[s1].N_list_elements; i_element_count++)
				{
        			int i_element = nodes[s1].list_elements[i_element_count];
        			element_list_tmp.push_back(i_element);
					for(int i_node_count = 0; i_node_count < N_nodes_per_element; i_node_count++)
					{
						if((elements[i_element].nodes[i_node_count] != s) * (elements[i_element].nodes[i_node_count] != s1))
						{
							r_tmp.push_back(elements[i_element].nodes[i_node_count]);
						}
					}
				}
        	}

            //Remove duplicate elements and nodes
            unique_inplace(r_tmp);
            unique_inplace(element_list_tmp);
        }

        //Write data to file
        output_data << element_list_tmp.size() << " //The number of the elements of mesh" << endl;
		for(int i_element_counter = 0; i_element_counter < element_list_tmp.size(); i_element_counter++)
		{
			int i_element = element_list_tmp[i_element_counter];
			output_data << std::setw(width_between_columns) << i_element;

			for(int i_node_counter = 0; i_node_counter < N_nodes_per_element; i_node_counter++)
			{
				int i_node = elements[i_element].nodes[i_node_counter];

				output_data << std::setiosflags(std::ios::scientific)
							<< std::setprecision(Ndigits);

				output_data << std::setw(width_between_columns) << nodes[i_node].x;
				output_data << std::setw(width_between_columns) << nodes[i_node].y;
			}
			output_data << endl;
		}

		r_tmp.clear();
		element_list_tmp.clear();
		/////////////////////////////////////////////////////////////////////////////////////////////////////////

		/////////////////////////////////////////////////////////////////////////////////////////////////////////
		output_data << "//Data for DStreaM upwind triangles" << endl;
		output_data << std::setw(width_between_columns) << s;

		output_data << std::setiosflags(std::ios::scientific)
					<< std::setprecision(Ndigits);

		output_data << std::setw(width_between_columns) << nodes[s].x;
		output_data << std::setw(width_between_columns) << nodes[s].y;
		output_data << std::setw(width_between_columns) << nodes[s].ua;
		output_data << std::setw(width_between_columns) << nodes[s].va;
		output_data << endl;

		for(int i_counter = 0; i_counter < nodes[s].N_list_nodes_stencil_radius; i_counter++)
		{
			int i_node = nodes[s].list_nodes_stencil_radius[i_counter];
			output_data << std::setw(width_between_columns) << i_node;

			output_data << std::setiosflags(std::ios::scientific)
						<< std::setprecision(Ndigits);

			output_data << std::setw(width_between_columns) << nodes[i_node].x;
			output_data << std::setw(width_between_columns) << nodes[i_node].y;
			output_data << std::setw(width_between_columns) << nodes[i_node].u;
			output_data << std::setw(width_between_columns) << nodes[i_node].v;
			output_data << endl;
		}
		/////////////////////////////////////////////////////////////////////////////////////////////////////////

		output_data.close();
	}
	else
	{
		cout << "The program can not open file " << FileName << " to write data." << endl;
	}

}

void Convection_Diffusion_problem_2D::delete_matrixes()
{
	if(isMatrixes == true)
	{
		//delete [] x_storage;
		//delete [] y_storage;

		//delete [] fi_storage;
		//delete [] u_storage;
		//delete [] v_storage;
		//delete [] rho_storage;
		//delete [] Gamma_storage;

//		if(nodes != NULL) delete [] nodes;
//		if(elements != NULL) delete [] elements;

		isMatrixes = false;
	}
}

