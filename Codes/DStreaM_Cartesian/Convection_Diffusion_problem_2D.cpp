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
	int i, j, k;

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
	range_conv_terms_approx = 2;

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
	x_storage = NULL;
	y_storage = NULL;
	fi_storage = NULL;
	dfdx_storage = NULL;
	dfdy_storage = NULL;
	d2fdxdy_storage = NULL;
	u_storage = NULL;
	v_storage = NULL;
	rho_storage = NULL;
	Gamma_storage = NULL;
	Sector_number_storage = NULL;
	//Pointer to element with coordinate i=0, j=0
	x_pointer = NULL;
	y_pointer = NULL;
	fi_pointer = NULL;
	dfdx_pointer = NULL;
	dfdy_pointer = NULL;
	d2fdxdy_pointer = NULL;
	u_pointer = NULL;
	v_pointer = NULL;
	rho_pointer = NULL;
	Gamma_pointer = NULL;
	Sector_number_pointer = NULL;


	nodes_storage = NULL;
	nodes_pointer = NULL;

}

Convection_Diffusion_problem_2D::~Convection_Diffusion_problem_2D(void)
{
}


void Convection_Diffusion_problem_2D::calculate(void)
{
	//Number of elements of 2D arrays
	int Na = Nx * Ny;

	std::chrono::steady_clock::time_point t0;


	hx = (x_e - x_b) / (Nx + 1);
	hy = (y_e - y_b) / (Ny + 1);

	//Assume that hx = hy
	double h = hx;

	#include "Define_Coefficients.h"

	//Nx,Ny number of internal points
	//N_offset_x, N_offset_y - number of all points of array containing offsets
	//NShapex, NShapey - number of used neighbours of element ij in numerical scheme
	N_with_offset_x = Nx + max(2,NShapex - 1);
	N_with_offset_y = Ny + max(2,NShapey - 1);
	N_with_offset_a = N_with_offset_x * N_with_offset_y;

	//Define arrays
	fi_storage      = new double [N_with_offset_a];
	dfdx_storage    = new double [N_with_offset_a];
	dfdy_storage    = new double [N_with_offset_a];
	d2fdxdy_storage = new double [N_with_offset_a];

// 	x_storage = new double [N_with_offset_x];
// 	y_storage = new double [N_with_offset_y];
//
// 	u_storage     = new double [N_with_offset_a];
// 	v_storage     = new double [N_with_offset_a];
// 	rho_storage   = new double [N_with_offset_a];
// 	Gamma_storage = new double [N_with_offset_a];

	nodes_storage = new node_struct[N_with_offset_a];
	Sector_number_storage = new int[N_with_offset_a];

	//Set pointers to storage arrays
	dfdx_pointer    = &dfdx_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
	dfdy_pointer    = &dfdy_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
	d2fdxdy_pointer = &d2fdxdy_storage [-iShape0 + (-jShape0)*N_with_offset_x];

// 	x_pointer       = &x_storage    [-iShape0];
// 	y_pointer       = &y_storage    [-jShape0];
// 	fi_pointer      = &fi_storage   [-iShape0 + (-jShape0)*N_with_offset_x];
// 	u_pointer       = &u_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
// 	v_pointer       = &v_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
// 	rho_pointer     = &rho_storage  [-iShape0 + (-jShape0)*N_with_offset_x];
// 	Gamma_pointer   = &Gamma_storage[-iShape0 + (-jShape0)*N_with_offset_x];

	nodes_pointer   = &nodes_storage[-iShape0 + (-jShape0)*N_with_offset_x];
	Sector_number_pointer = &Sector_number_storage[-iShape0 + (-jShape0)*N_with_offset_x];

// 	if (x == NULL || y == NULL
// 		|| fi_storage == NULL
// 		|| u_storage == NULL || v_storage == NULL
// 		||rho_storage == NULL || Gamma_storage)
// 	{
// 		cout << "Insufficient memory!\n";
// 	}
// 	else
	{
		isMatrixes = true;

		//Shift mesh to prevent the existence of point at x==-0.5 where phi changes from 0 to 2
		double x_b_old = x_b;
		x_b = x_b + 0.5 * hx;
		//Initilize variables
		for (j = jShape0; j < N_with_offset_y + jShape0; j++)
		{
			for(i = iShape0; i < N_with_offset_x + iShape0; i++)
			{
				node(i,j).fi = 0;
				node(i,j).fi_sol = 0;
				node(i,j).u = 0;
				node(i,j).v = 0;
				//node(i,j).w = 0;
				node(i,j).x = 0;
				node(i,j).y = 0;
				//node(i,j).z = 0;
				//node(i,j).Gamma = 0;
				//node(i,j).rho = 0;
				node(i,j).ua = 0;
				node(i,j).va = 0;
				node(i,j).I1 = -1000;
				node(i,j).I2 = -1000;
				node(i,j).N_neighbour_nodes_conv = 0;
				node(i,j).size_associated_with_a_node = 0;

				for(counter = 0; counter < N_neighbour_nodes_conv_max; counter++)
				{
					//Set invalid number to obtain error if somewhere is used
					node(i,j).neighbour_nodes_conv_array_index[counter] = -1000;
				}

				x(i,j) = x_b + i * hx;
				y(i,j) = y_b + j * hy;
				//rho(i,j)   = rhoC  ;
				//Gamma(i,j) = GammaC;
				Sector_number(i,j) = -1;

				//Set value inside computational domain
				fi(i,j) = 0;
				dfdx(i,j) = 0;
				dfdy(i,j) = 0;
				d2fdxdy(i,j) = 0;

				//Set Boundary Conditions
				if(problem_number == problem_number_Advection_of_a_step_profile)
				{
					u(i,j) = uC;
					v(i,j) = vC;

					double a_exact = 0;
					if(epsilon < fabs(uC)) a_exact = vC / uC;

					if(a_exact * x(i,j) <= y(i,j))
					{
						//Set Boundary Conditions for x=0 and y=1
						fi(i,j) = 1;
					}
					else
					{
						//Set Boundary Conditions for x=1 and y=0
						fi(i,j) = 0;
					}

					//if((x(i,j) < epsilon_coordinates) * (y(i,j) < epsilon_coordinates))
					//if((fabs(x(i,j) - hx) < epsilon_coordinates) * (fabs(y(i,j) - hy) < epsilon_coordinates))
					//if(fabs(x(i,j) - y(i,j)) < epsilon_coordinates)
					if((i == j) * (range_conv_terms_approx < 5))
					{
						//Set fi at (0,0) to be 0.5 (middle value) because this node is used in the scheme while it is not used in upwind and TVD schemes
						fi(i,j) = 0.5;
					}

					node(i,j).fi_sol = node(i,j).fi;

					if(1 < i) fi(i,j) = 0;
				}
				else if(problem_number == problem_number_Advection_of_a_double_step_profile)
				{
					u(i,j) = uC;
					v(i,j) = vC;

					double a_exact = 0;
					if(epsilon < fabs(uC)) a_exact = vC / uC;

					double y_double_step_min = 0.0;
					double y_double_step_max = 0.3;

					if((a_exact * x(i,j) - epsilon_coordinates <= y(i,j)) && (y(i,j) <= y_double_step_max + a_exact * x(i,j) + epsilon_coordinates))
					{
						//Set Boundary Conditions for x=0 and y=1
						fi(i,j) = 1;
					}
					else
					{
						//Set Boundary Conditions for x=1 and y=0
						fi(i,j) = 0;
					}
					node(i,j).fi_sol = node(i,j).fi;

					if(1 < i) fi(i,j) = 0;
				}
				else if(problem_number == problem_number_Advection_of_a_sinusoidal_profile)
				{
					u(i,j) = uC;
					v(i,j) = vC;

					double a_exact = 0;
					if(epsilon < fabs(uC)) a_exact = vC / uC;

					double y_double_step_min = 0.0;
					double y_double_step_max = 0.3414;

					//fi(i,j) = sin(0.5 * M_PI * maximum(1.0 - (fabs(y(i,j)-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));

					double y_local = y(i,j) - a_exact * x(i,j);
					fi(i,j) = sin(0.5 * M_PI * maximum(1.0 - (fabs(y_local-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));
					node(i,j).fi_sol = node(i,j).fi;

					if(1 < i) fi(i,j) = 0;
				}
				else if(problem_number == problem_number_Advection_of_a_smooth_sinusoidal_profile)
				{
					u(i,j) = uC;
					v(i,j) = vC;

					double a_exact = 0;
					if(epsilon < fabs(uC)) a_exact = vC / uC;

					double y_double_step_min = 0.0;
					double y_double_step_max = 0.3414;

					//fi(i,j) = sin(0.5 * M_PI * maximum(1.0 - (fabs(y(i,j)-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));

					double y_local = y(i,j) - a_exact * x(i,j);
					//fi(i,j) = sin(0.5 * M_PI * maximum(1.0 - (fabs(y_local-(0.5*y_double_step_max))/(0.5*y_double_step_max)),0));
					double k = 5;
			        if((0 < y_local) * (y_local < M_PI/k))
			        {
			        	fi(i,j) = sin(k*y_local) * sin(k*y_local);
			        }
			        else
			        {
			        	fi(i,j) = 0;
			        }
					node(i,j).fi_sol = node(i,j).fi;

					if(1 < i) fi(i,j) = 0;
				}
				else if(problem_number == problem_number_horizontal)
				{
					u(i,j) = uC;
					v(i,j) = vC;

					if(j <= floor(Ny/2))
					{
						//Set Boundary Conditions, when bottom half of the field (y <= 1/2)
						fi(i,j) = 0;
					}
					else
					{
						//Set Boundary Conditions, when top half of the field (y > 1/2)
						fi(i,j) = 1;
					}
					node(i,j).fi_sol = node(i,j).fi;
				}
				else if(problem_number == problem_number_Smith_Hutton_half_comp_domain) //This is last case
				{
					//Calculate Stuth-Hutton problem
					u(i,j) =  2.0*max(y_b,y(i,j))*(1.0 - pow(max(x_b,x(i,j)),2));
					v(i,j) = -2.0*max(x_b,x(i,j))*(1.0 - pow(max(y_b,y(i,j)),2));

// 					//Set boundary values for the velocities
// 					if((x(i) - x_b) < epsilon_coordinates)
// 					{
// 						int i_BC = 0;
// 						u(i,j) =  2.0*y(j)*(1.0 - pow(x(i_BC),2));
// 						v(i,j) = -2.0*x(i_BC)*(1.0 - pow(y(j),2));
// 					}
// 					if((y(j) - y_b) < epsilon_coordinates)
// 					{
// 						int j_BC = 0;
// 						u(i,j) =  2.0*y(j_BC)*(1.0 - pow(x(i),2));
// 						v(i,j) = -2.0*x(i)*(1.0 - pow(y(j_BC),2));
// 					}

					//Set initial guess for computational domain and BC for x=x_b and y=y_e
					fi(i,j) = fi(i,j) = 1.0 - tanh(alpha_Smith_Hutton);

					//Set values for inlet boundary conditions at y=y_b
					if((y(i,j) - y_b) < epsilon_coordinates)
					{
						fi(i,j) = 1.0 + tanh(alpha_Smith_Hutton*(2.0*max(x_b,x(i,j)) + 1.0));
					}
					node(i,j).fi_sol = node(i,j).fi;
				}
				else if(problem_number == problem_number_Smith_Hutton)
				{
					////Calculate Stuth-Hutton problem
					//u(i,j) =  2.0*max(y_b,y(i,j))*(1.0 - pow(max(x_b,x(i,j)),2));
					//v(i,j) = -2.0*max(x_b,x(i,j))*(1.0 - pow(max(y_b,y(i,j)),2));

					u(i,j) =  2.0*y(i,j)*(1.0 - pow(x(i,j)-0.0*hx,2));
					v(i,j) = -2.0*x(i,j)*(1.0 - pow(y(i,j)-0.0*hy,2));

					//Set exact solution
					if ((fabs(x(i,j)) <= 1.0 + epsilon_coordinates) &&
					    (y(i,j) >= -epsilon_coordinates) && (y(i,j) <= 1.0 + epsilon_coordinates))
						node(i,j).fi_sol = Exact_SmithHutton(x(i,j), y(i,j), -0.5, 0.0);
					else
						node(i,j).fi_sol = 1.0 + tanh(alpha_Smith_Hutton*(-2.0*sqrt(pow(x(i,j),2) + pow(y(i,j),2)) + 1.0)); // Ghost nodes only.

					//Set initial guess for computational domain and BC for x=x_b and y=y_e
					fi(i,j) = 0;//fi(i,j) = 1.0 - tanh(alpha_Smith_Hutton);;

					//Set values for inlet boundary conditions at y=y_b
					if((y(i,j) - y_b) < epsilon_coordinates)
					{
						//fi(i,j) = 1.0 + tanh(alpha_Smith_Hutton*(2.0*max(x_b,x(i,j)) + 1.0));
						node(i,j).fi = 1.0 + tanh(alpha_Smith_Hutton*(-2.0*sqrt(pow(x(i,j),2) + pow(y(i,j),2)) + 1.0)); // Preserve original numerical boundary data.
					}
				}
				else// if(problem_number == problem_half_x) //This is last case
				{
					u(i,j) = uC;
					v(i,j) = vC;

					if(((x(i,j) - (x_b + 0.5*(x_e - x_b))) < epsilon_coordinates))
					{
						//Set Boundary Conditions for x belongs [x_e, 0.5*(x_e - x_b)] for all y
						fi(i,j) = 1;
					}
					else
					{
						//Set Boundary Conditions for x belongs (0.5*(x_e - x_b), x_e] for all y
						fi(i,j) = 0;
					}
					node(i,j).fi_sol = node(i,j).fi;
				}


			}
		}

		///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
		//Calculate area associated with a node
		double x_b_use = x_b_old;
		for(j = jShape0; j < N_with_offset_y + jShape0; j++)
		{
			for(i = iShape0; i < N_with_offset_x + iShape0; i++)
			{
				double hx_local = hx;
				double hy_local = hy;

				if((fabs(x(i,j) - x_b_use) < epsilon_coordinates) + (fabs(x(i,j) - x_e) < epsilon_coordinates))
				{
					hx_local = hx / 2.0;
				}
				else if((x(i,j) < x_b_use + epsilon_coordinates) + (x_e - epsilon_coordinates < x(i,j)))
				{
					hx_local = 0;
				}

				if((fabs(y(i,j) - y_b) < epsilon_coordinates) + (fabs(y(i,j) - y_e) < epsilon_coordinates))
				{
					hy_local = hy / 2.0;
				}
				else if((y(i,j) < y_b + epsilon_coordinates) + (y_e - epsilon_coordinates < y(i,j)))
				{
					hy_local = 0;
				}

				node(i,j).size_associated_with_a_node = hx_local * hy_local;
			}
		}


		//Check the sum of associated areas per nodes
		{
			area_computation_domain_node_sum = 0;
			for (j = jShape0; j < N_with_offset_y + jShape0; j++)
			{
				for(i = iShape0; i < N_with_offset_x + iShape0; i++)
				{
					area_computation_domain_node_sum += node(i,j).size_associated_with_a_node;
				}
			}

		    area_computation_domain = (x_e - x_b_use) * (y_e - y_b);
		    cout << "area_computation_domain=" << area_computation_domain << endl;
		    cout << "area_computation_domain_node_sum=" << area_computation_domain_node_sum << endl;
		    //cout << " " << area_computation_domain << " " << area_computation_domain_node_sum << " ";
		}
		///////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		//Start measure calculation time including ordering of the nodes
		t0 = std::chrono::steady_clock::now();//clock_t::now();

//		//Select and Sort neighbout nodes
//		//Define array for temporary use
//		int neighbour_nodes_conv_array_index_tmp[N_neighbour_nodes_conv_max];
//		int neighbour_nodes_conv_array_i_tmp[N_neighbour_nodes_conv_max];
//		int neighbour_nodes_conv_array_j_tmp[N_neighbour_nodes_conv_max];
		int i_check_range_b = -range_conv_terms_approx, i_check_range_e = range_conv_terms_approx;
		int j_check_range_b = -range_conv_terms_approx, j_check_range_e = range_conv_terms_approx;
		int k_check_range_b = -range_conv_terms_approx, k_check_range_e = range_conv_terms_approx;

		int i_check, j_check, k_check;
		//for (j = 0; j < Ny; j++)
		//{
		//	for(i = 0; i < Nx; i++)
		//	{
		for (j = jShape0; j < N_with_offset_y + jShape0; j++)
		{
			for(i = iShape0; i < N_with_offset_x + iShape0; i++)
			{
				int I0 = index_array(i,j);
				//1. Collect all neighbor nodes in a range
//				for(counter = 0; counter < N_neighbour_nodes_conv_max; counter++)
//				{
//					//Set invalid number to obtain error if somewhere is used
//					neighbour_nodes_conv_array_index_tmp[counter] = -1000;
////					neighbour_nodes_conv_array_i_tmp[counter] = -1000;
////					neighbour_nodes_conv_array_j_tmp[counter] = -1000;
//				}

				//Copy data to array positions and sort
				int i_check_b = maximum(i+i_check_range_b,iShape0), i_check_e = minimum(i+i_check_range_e+1,N_with_offset_x + iShape0);
				int j_check_b = maximum(j+j_check_range_b,jShape0), j_check_e = minimum(j+j_check_range_e+1,N_with_offset_y + jShape0);
				//int k_check_b = maximum(k+k_check_range_b,kShape0), k_check_e = minimum(k+k_check_range_e+1,N_with_offset_z + kShape0);

				position_t positions[100*N_neighbour_nodes_conv_max];
				counter = 0;
				k_check = 0;
				for(j_check = j_check_b; j_check < j_check_e; j_check++)
				{
					for(i_check = i_check_b; i_check < i_check_e; i_check++)
					{
						int I_check = index_array(i_check,j_check);
						//Exclude central node
						if(I_check != I0)
						{
							//local coordinates of checked points according I0
							double x_local = x(I_check) - x(I0);
							double y_local = y(I_check) - y(I0);
							//Convert points to local (according I0) Cylindrical coordinates and sort according angle and radius
							//The first sort element is angle that is save as x in used struct
//							double atan2_standard = atan2(y_local,x_local);
//							positions[counter].x = atan2_from_0_to_2pi(atan2_standard);
							if(counter >= static_cast<int>(sizeof(positions)/sizeof(positions[0])))
							{
								std::cerr << "ERROR: Temporary DStreaM neighbor array capacity exceeded at node "
								          << I0 << "; decrease the range or increase capacity." << std::endl;
								exit(EXIT_FAILURE);
							}
							positions[counter].x = atan2(y_local,x_local);
							//The second condition is the radius on the power of 2 (that skip use of sqrt)
							positions[counter].y = x_local*x_local + y_local*y_local;
							//The last coordinate is note used and here is 0
							positions[counter].z = 0;

							//The index of points
							positions[counter].i = i_check;
							positions[counter].j = j_check;
							positions[counter].k = k_check;
							counter++;
						}
					}
				}

				node(I0).N_neighbour_nodes_conv = counter;

				//Sort array positions
				qsort(positions, node(I0).N_neighbour_nodes_conv, sizeof(position_t), sort_xyz_floating_poit);

				//Keep only 1 point per x (angle) according min y (radius) (skip points behind each other on the same angle and use only closest one)
				counter = 1;
				for(i_check = 1 ; i_check < node(I0).N_neighbour_nodes_conv; i_check++)
				{
					if(epsilon < (positions[i_check].x - positions[i_check-1].x))
					{
						positions[counter].x = positions[i_check].x;
						positions[counter].y = positions[i_check].y;
						positions[counter].z = positions[i_check].z;
						positions[counter].i = positions[i_check].i;
						positions[counter].j = positions[i_check].j;
						positions[counter].k = positions[i_check].k;
						counter++;
					}
				}
				node(I0).N_neighbour_nodes_conv = counter;

				//Check that the number of nodes is less then constant N_neighbour_nodes_conv_max
				if(N_neighbour_nodes_conv_max < node(I0).N_neighbour_nodes_conv)
				{
					cout << "The number of possible neighbor nodes around node I0="
							<< I0 << ", (i=" << i << ",j=" << j << ") is "
							<< node(I0).N_neighbour_nodes_conv
							<< " that is greater then N_neighbour_nodes_conv_max=" << N_neighbour_nodes_conv_max
							<< " The program has to be stopped and N_neighbour_nodes_conv_max has to be increased"
							<< " or the range around nodes decreased before next run."
							<< endl << endl;
					exit(EXIT_FAILURE);
				}


				//We use triangle with vertices I0, I1, and I2 - 3 vertices. The other used nodes (exclude I0) are I1 and I2 => their number is 2.
				const int N_other_used_nodes_in_scheme_for_I0 = 2;
				//Copy index of sorted data
				for(int i_neighbour_node = 0 ; i_neighbour_node < node(I0).N_neighbour_nodes_conv; i_neighbour_node++)
				{
					node(I0).neighbour_nodes_conv_array_index[i_neighbour_node] = index_array(positions[i_neighbour_node].i, positions[i_neighbour_node].j);
				}

			}
		}

		#define range_min 1
		#define range_max 5
		//Limit the range according possible schemes
		range_conv_terms_approx = maximum(range_min, minimum(range_max, range_conv_terms_approx));
		cout << "range=" << range_conv_terms_approx << ", ";
		//The number of iterations to determine preliminary variables as I1, I2, ua, va, etc. When iterations are not needed it is set to 1.
		int Ni_preliminary_max = 1;
		Iter = 0;
		//Calculate
		do
		{
			//Start iteration each time at different corner of computational domain
			int i_b, i_e, i_step, j_b, j_e, j_step;
			#define N_corners 4
			//Index of computational domain corner
			int i_corner = Iter % N_corners;
			if(i_corner == 0)
			{
				////Start calculation form corner (0,0)
				//i_b = 0; i_e = Nx; i_step = 1;
				//j_b = 1; j_e = Ny; j_step = 1;
				//i_b = 0; i_e = Nx; i_step = 1;
				//j_b = 0; j_e = Ny; j_step = 1;
				i_b = iShape0+1; i_e = N_with_offset_x + iShape0 - 1; i_step = 1;
				j_b = jShape0+1; j_e = N_with_offset_y + jShape0 - 1; j_step = 1;
			}
			else if(i_corner == 1)
			{
				//Start calculation form corner (Nx-1,0)
				//i_b = Nx-1; i_e = 0; i_step = -1;
				//j_b = 1; j_e = Ny; j_step = 1;
				i_e = iShape0+1; i_b = N_with_offset_x + iShape0 - 1; i_step = 1;
				j_b = jShape0+1; j_e = N_with_offset_y + jShape0 - 1; j_step = 1;
			}
			else if(i_corner == 2)
			{
				//Start calculation form corner (0,Ny-1)
				//i_b = 0; i_e = Nx; i_step = 1;
				//j_b = Ny-1; j_e = 1; j_step = -1;
				i_b = iShape0+1; i_e = N_with_offset_x + iShape0 - 1; i_step = 1;
				j_e = jShape0+1; j_b = N_with_offset_y + jShape0 - 1; j_step = 1;
			}
			else
			{
				//Start calculation form corner (Nx-1,Ny-1)
				//i_b = Nx-1; i_e = 0; i_step = -1;
				//j_b = Ny-1; j_e = 1; j_step = -1;
				i_e = iShape0+1; i_b = N_with_offset_x + iShape0 - 1; i_step = 1;
				j_e = jShape0+1; j_b = N_with_offset_y + jShape0 - 1; j_step = 1;
			}

			//cout << "Iter=" << Iter << ", i_corner=" << i_corner << endl;

			//Initialize maximum residual for current iteration
			r_fi_max = 0;
// 			for (j = j_b; j < j_e; j += j_step)
// 			{
// 				for (i = i_b; i < i_e; i += i_step)
// 				{
// 			for (j = Ny - 1; j >= 1; j--)
// 			{
// 				for (i = Nx - 1; i >=0; i--)
// 				{

			bool condition_j;
			j = j_b;
			do
			{
				bool condition_i;
				i = i_b;
				do
				{
					//Index of calculated node
					int I0 = index_array(i,j);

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
					int i_neighbour_node2 = (i_neighbour_node1 + 1) % (node(I0).N_neighbour_nodes_conv);
					int I1 = node(I0).neighbour_nodes_conv_array_index[i_neighbour_node1];
					int I2 = node(I0).neighbour_nodes_conv_array_index[i_neighbour_node2];

					//Common algorithm to determine the sector related on average velocity
					for(i_neighbour_node1 = 0; i_neighbour_node1 < node(I0).N_neighbour_nodes_conv; i_neighbour_node1++)
					{
						//Determine next node
						i_neighbour_node2 = (i_neighbour_node1 + 1) % (node(I0).N_neighbour_nodes_conv);
						//Index in global array
						int I1_check = node(I0).neighbour_nodes_conv_array_index[i_neighbour_node1];
						int I2_check = node(I0).neighbour_nodes_conv_array_index[i_neighbour_node2];

						////Calculate average velocities for each sector
						float u_field_average_sector_tmp = 0.25*(2*u(I0) + u(I1_check) + u(I2_check));
						float v_field_average_sector_tmp = 0.25*(2*v(I0) + v(I1_check) + v(I2_check));

						//If none of nodes satisfy this condition the local velocity is steady state;
						//therefore, is not important which sector will be selected.
						if((epsilon < fabs(u_field_average_sector_tmp))
						+  (epsilon < fabs(v_field_average_sector_tmp))
						//+  (epsilon < w_field_average_sector_tmp)
						)
						{
							float m_local[2];
							//The angle of zero velocity could not be defined
							//double Vangle = atan2(v_field_average_sector_tmp,u_field_average_sector);
							//Vangle = atan2_from_0_to_2pi(Vangle);
							//Dot product of vector m and V
// 							float m_V = ( node(I0).m_local[0][i_neighbour_node1] * u_field_average_sector_tmp
// 										+ node(I0).m_local[1][i_neighbour_node1] * v_field_average_sector_tmp
// 										);

							float x1_local = (x(I1_check) - x(I0));
							float y1_local = (y(I1_check) - y(I0));
							//double z1_local = 0;

							float x2_local = (x(I2_check) - x(I0));
							float y2_local = (y(I2_check) - y(I0));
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
					node(I0).I1 = I1;
					node(I0).I2 = I2;

					//Calculate spatial steps of the element
					node(I0).hx1 = x(I0) - x(I1);
					node(I0).hx2 = x(I0) - x(I2);
					node(I0).hy1 = y(I0) - y(I1);
					node(I0).hy2 = y(I0) - y(I2);

					Sector_number(i,j) = i_sector_conv;


					i += i_step;
					if(i_b < i_e) condition_i = (i < i_e);
					else condition_i = (i_e <= i);
				}
				while(condition_i);

				j += j_step;
				if(j_b < j_e) condition_j = (j < j_e);
				else condition_j = (j_e <= j);
			}
			while(condition_j);

			Iter++;
		}
		while((Iter < Ni_preliminary_max) && (epsilon_fi < r_fi_max));



		Iter = 0;
		//Calculate
		do
		{
			//Start iteration each time at different corner of computational domain
			int i_b, i_e, i_step, j_b, j_e, j_step;
			#define N_corners 4
			//Index of computational domain corner
			int i_corner = Iter % N_corners;
			if(i_corner == 0)
			{
				//Start calculation form corner (0,0)
				i_b = 0; i_e = Nx; i_step = 1;
				j_b = 1; j_e = Ny; j_step = 1;
			}
			else if(i_corner == 1)
			{
				//Start calculation form corner (Nx-1,0)
				i_b = Nx-1; i_e = 0; i_step = -1;
				j_b = 1; j_e = Ny; j_step = 1;
			}
			else if(i_corner == 2)
			{
				//Start calculation form corner (0,Ny-1)
				i_b = 0; i_e = Nx; i_step = 1;
				j_b = Ny-1; j_e = 1; j_step = -1;
			}
			else
			{
				//Start calculation form corner (Nx-1,Ny-1)
				i_b = Nx-1; i_e = 0; i_step = -1;
				j_b = Ny-1; j_e = 1; j_step = -1;
			}

			//cout << "Iter=" << Iter << ", i_corner=" << i_corner << endl;

			//Initialize maximum residual for current iteration
			r_fi_max = 0;

			double sum_check_all = 0;
			double sum_check_all_fi = 0;
			bool condition_j;
			j = j_b;
			do
			{
				bool condition_i;
				i = i_b;
				do
				{
					//Index of calculated node
					int I0 = index_array(i,j);

					int I1 = node(I0).I1;
					int I2 = node(I0).I2;

					fi_old = fi(I0);

					//Calculate average velocities in the sector
					double ua = 0.25 * (2 * u(I0) + 1.0 * u(I1) + 1.0 * u(I2));
					double va = 0.25 * (2 * v(I0) + 1.0 * v(I1) + 1.0 * v(I2));

					//Calculate coefficients
					double a1 = ua * (y(I0) - y(I2)) - va * (x(I0) - x(I2));
					double a2 = va * (x(I0) - x(I1)) - ua * (y(I0) - y(I1));

					//Limit the coefficients
					a1 = maximum(0,a1);
					a2 = maximum(0,a2);

					const double a0 = a1 + a2;
					if((a0 > 0.0) && std::isfinite(a0))
					{
						fi(I0) = (a1 * fi(I1) + a2 * fi(I2)) / a0;
					}
					else
					{
						std::cerr << "WARNING: Invalid DStreaM denominator; keeping previous fi."
							<< " Iter=" << Iter << " I0=" << I0 << " (i=" << i << ", j=" << j << ")"
							<< " ua=" << ua << " va=" << va
							<< " a1=" << a1 << " a2=" << a2 << " a0=" << a0 << std::endl;
					}

					//Calculate residual
					if(r_fi_max < fabs(fi_old - fi(I0)))
					{
						r_fi_max = fabs(fi_old - fi(I0));
					}
					//r_fi_max = 1.0;

					i += i_step;
					if(i_b < i_e) condition_i = (i < i_e);
					else condition_i = (i_e <= i);
				}
				while(condition_i);

				j += j_step;
				if(j_b < j_e) condition_j = (j < j_e);
				else condition_j = (j_e <= j);
			}
			while(condition_j);

//			cout << std::setiosflags(std::ios::scientific) << std::setprecision(12)
//				<< "Iter=" << Iter << " sum_check_all=" << sum_check_all << " sum_check_all_fi=" << sum_check_all_fi << endl;

			//Set boundary conditions at the outlet
			if((problem_number == problem_number_Advection_of_a_step_profile)
			+  (problem_number == problem_number_Advection_of_a_double_step_profile)
			+  (problem_number == problem_number_Advection_of_a_sinusoidal_profile)
			)
			{
				//Set dfidx = 0 at x=x_e
				int i_last_calculated = Nx-1;

				for(i = Nx; i < N_with_offset_x + iShape0; i++)
				{
					for(j = 0; j < N_with_offset_y + jShape0; j++)
					{
						fi(i,j) = fi(i_last_calculated,j);
					}
				}

				//Set dfidx = 0 at y=y_b
				int j_last_calculated = Ny-1;

				for(i = iShape0; i < N_with_offset_x + iShape0; i++)
				{
					for(j = Ny; j < N_with_offset_y + jShape0; j++)
					{
						fi(i,j) = fi(i,j_last_calculated);
					}
				}
			}
			else if(problem_number == problem_number_Smith_Hutton_half_comp_domain)
			{
				//Set dfidx = 0 at x=x_e
				int i_last_calculated = Nx-1;

				for(i = Nx; i < N_with_offset_x + iShape0; i++)
				{
					for(j = 0; j < N_with_offset_y + jShape0; j++)
					{
						fi(i,j) = fi(i_last_calculated,j);
					}
				}
			}
			else if(problem_number == problem_number_Smith_Hutton)
			{
				//Set dfidx = 0 at (0<=x<=x_e) and (y=y_b)
				int j_last_calculated = 1;

				for(i = iShape0; i < N_with_offset_x + iShape0; i++)
				{
					if(0.0 < x(i,j))
					{
						for(j = jShape0; j < j_last_calculated; j++)
						{
							fi(i,j) = fi(i,j_last_calculated);
						}
					}
				}
			}

			//cout << "Iter=" << Iter << endl;

			Iter++;
		}
		while((Iter < Ni) && (epsilon_fi < r_fi_max));

		//cout << "Calculation finished!\n";
	}
	//cout << "Calculation finished!\n";

	//Get clock when clauclations are finished
	auto t1 = std::chrono::steady_clock::now();//clock_t::now();
	auto us = std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
	auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
	time_calc = std::chrono::duration<double>(t1 - t0).count();

//	if(problem_number == problem_number_Smith_Hutton)
//	{
//		Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution();
//		cout << "error_sol_max=" << error_sol_max << ", ";
//	}
//	else
	{
		//Calculate nodal error
		for (j = jShape0; j < N_with_offset_y + jShape0; j++)
		{
			for(i = iShape0; i < N_with_offset_x + iShape0; i++)
			{
				int I0 = index_array(i,j);

				node(i,j).error_sol = node(i,j).fi - node(i,j).fi_sol;
			}
		}

		//Calculate error norms L1, L2, Linfinity;
		//L1 (area-weighted, normalized)
		L1 = 0;
		L2 = 0;
		Linfinity = 0;
		error_sol_max = -100000;
		for (j = 0; j < Ny; j++)
		{
			for(i = 0; i < Nx; i++)
			{
				int I0 = index_array(i,j);

				error_sol_max = maximum(error_sol_max, fabs(node(i,j).error_sol));
				L1 += (1.0/area_computation_domain) * fabs(node(i,j).error_sol) * node(i,j).size_associated_with_a_node;
				L2 += (1.0/area_computation_domain) * pow2((node(i,j).error_sol),2) * node(i,j).size_associated_with_a_node;
			}
		}

		L2 = sqrt(L2);
		Linfinity = error_sol_max;
	}

}


/*
//This function calculate numericaly minimal distance from point to a surface. In this case the surface is Smitgh and Hutton exact solution
Receive: coordinates of checked point xCheck, yCheck and fCheck
Return:  minimal distance (error_sol) from point to surface
 */
void Convection_Diffusion_problem_2D::Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution(void)
{
	//Calculoate fine besh to capture basic changes in a solution
	//Divisible nodes of the basic mesh MUST coinside to the nodes of numerical calculation to ensure the null error_sol
	//where the numerical solution is the same as exact
	double x_b_B = x(index_array(0,0));
	double x_e_B = x(index_array(Nx,0));
	double y_b_B = y(index_array(0,1));
	double y_e_B = y(index_array(0,Ny));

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
	
	error_sol_max = 0;
	//Check nides from numerical solution
	for(int j = 1; j < Ny; j++)
	{
		for(int i = 0; i < Nx; i++)
		{
			//Index of calculated node
			int I0 = index_array(i,j);

			double xCheck = x(I0);
			double yCheck = y(I0);
			double fCheck = fi(I0);

			double distance_min2 = 1e10;
			double range = 0.25;
			
// 			for(int jB = 0; jB < NyBasic; jB++)
// 			{
// 				for(int iB = 0; iB < NxBasic; iB++)
// 				{

			//Calculate check point to skip calculations if the numerical solution is the same as exact one
			double Exact_SmithHutton_Check_coordinates = Exact_SmithHutton(xCheck, yCheck, xSLb, ySLb);
			distance_min2 = pow2(Exact_SmithHutton_Check_coordinates - fCheck,2);
			
			//for(int jB = maximum(0,j*(NyBasic/Ny) - (int)(range/hyB)); jB < minimum(NyBasic,j*(NyBasic/Ny) + (int)(range/hyB)); jB++)
			int jB = maximum(0,j*(NyBasic/Ny) - (int)(range/hyB));
			do
			{
				//for(int iB = maximum(0,i*(NxBasic/Nx) - (int)(range/hxB)); iB < minimum(NxBasic,i*(NxBasic/Nx) + (int)(range/hxB)); iB++)
				int iB = maximum(0,i*(NxBasic/Nx) - (int)(range/hxB));
				do
				{
					double xCheck_TAS = xB(iB);
					double yCheck_TAS = yB(jB);
					double distance_min2_tmp = (pow2(xCheck_TAS - xCheck,2) + pow2(yCheck_TAS - yCheck,2) + pow2(fBasic[iB + jB * NxBasic] - fCheck,2));
					if(distance_min2_tmp < distance_min2)
					{
						distance_min2 = distance_min2_tmp;
// 						x_d = xCheck_TAS;
// 						y_d = yCheck_TAS;
					}
					
					iB++;
				}
				while((iB < minimum(NxBasic,i*(NxBasic/Nx) + (int)(range/hxB))) * (1e-14 < distance_min2));
				
				jB++;
			}
			while((jB < minimum(NyBasic,j*(NyBasic/Ny) + (int)(range/hyB))) * (1e-14 < distance_min2));

			
			error_sol(I0) = sqrt(distance_min2);

			if(error_sol_max < error_sol(I0))
			{
				error_sol_max = error_sol(I0);
			}

		}
	}
	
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

	cout << std::scientific << std::setprecision(5) << L1 << " " << L2 << " " << Linfinity;

	std::cout << std::defaultfloat << std::setprecision(6);

	cout << " u = " << uC << ", v = " << vC
		<< ", rho = " << rhoC << ", Gamma = " << GammaC
		<< ", ";

	//Print Numerical data
	cout << "Nx = " << Nx << ", Ny = " << Ny
		<< ", hx = " << hx << ", hy = " << hy
		<< ", Iter = " << Iter;

	cout << std::scientific << std::setprecision(5) << ", r_fi_max = " << r_fi_max;

	//Print calculation time
	cout << std::fixed << std::setprecision(12) << " time=" << time_calc << "s";

	cout << "\n";

	// restore (optional if you always set explicitly)
	std::cout.flags(old_flags);
	std::cout.precision(old_prec);
}


void Convection_Diffusion_problem_2D::SaveDataToFile(void)
{
	//cout << "Save data to files." << endl;
	//Use temporary arrays
	double * array_to_save = NULL;
	array_to_save = new double[N_with_offset_a]();
	int * array_to_save_int = NULL;
	array_to_save_int = new int[N_with_offset_a]();

	string fi_filename =
// 						+ "fi.u_"   + std::to_string(uC)   + ".v_"     + std::to_string(vC)
// 						+ ".rho_" + std::to_string(rhoC) + ".Gamma_" + std::to_string(GammaC)
						  //plus 2 for two boiundary points
						  "fi.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_"  + std::to_string(Nx+2)        + ".Ny_"    + std::to_string(Ny+2)
						+ ".txt";


	for (j = 0; j < N_with_offset_y; j++)
	{
		for (i = 0; i < N_with_offset_x; i++)
		{
			int I0 = index_array(i,j);
			array_to_save[I0] = nodes_storage[I0].fi;
		}
	}
	WriteMassiveToFile_2D(fi_filename.c_str(), array_to_save, N_with_offset_x, N_with_offset_y);


	string error_sol_filename =
						  "error_sol.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_"  + std::to_string(Nx+2)        + ".Ny_"    + std::to_string(Ny+2)
						+ ".txt";


	for (j = 0; j < N_with_offset_y; j++)
	{
		for (i = 0; i < N_with_offset_x; i++)
		{
			int I0 = index_array(i,j);
			array_to_save[I0] = nodes_storage[I0].error_sol;
		}
	}
	WriteMassiveToFile_2D(error_sol_filename.c_str(), array_to_save, N_with_offset_x, N_with_offset_y);


	string u_filename =
						  "u.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_"  + std::to_string(Nx+2)        + ".Ny_"    + std::to_string(Ny+2)
						+ ".txt";

	for (j = 0; j < N_with_offset_y; j++)
	{
		for (i = 0; i < N_with_offset_x; i++)
		{
			int I0 = index_array(i,j);
			array_to_save[I0] = nodes_storage[I0].u;
		}
	}
	WriteMassiveToFile_2D(u_filename.c_str(), array_to_save, N_with_offset_x, N_with_offset_y);

	string v_filename =
						  "v.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_"  + std::to_string(Nx+2)        + ".Ny_"    + std::to_string(Ny+2)
						+ ".txt";

	for (j = 0; j < N_with_offset_y; j++)
	{
		for (i = 0; i < N_with_offset_x; i++)
		{
			int I0 = index_array(i,j);
			array_to_save[I0] = nodes_storage[I0].v;
		}
	}
	WriteMassiveToFile_2D(v_filename.c_str(), array_to_save, N_with_offset_x, N_with_offset_y);


	string Sector_number_filename =
						  "Sector_number.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_"  + std::to_string(Nx+2)        + ".Ny_"    + std::to_string(Ny+2)
						+ ".txt";

	WriteMassiveToFile_2D(Sector_number_filename.c_str(), Sector_number_storage, N_with_offset_x, N_with_offset_y, 3);


	string x_filename = "x.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_" + std::to_string(Nx+2) + ".Ny_" + std::to_string(Ny+2) + ".txt";
	j = 0;
	for (i = 0; i < N_with_offset_x; i++)
	{
		int I0 = index_array(i,j);
		array_to_save[I0] = nodes_storage[I0].x;
	}
	WriteMassiveToFile_1D(x_filename.c_str(), array_to_save, N_with_offset_x);

	string y_filename = "y.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_" + std::to_string(Nx+2) + ".Ny_" + std::to_string(Ny+2) + ".txt";
	i = 0;
	for (j = 0; j < N_with_offset_y; j++)
	{
		int I0 = index_array(i,j);
		array_to_save[j] = nodes_storage[I0].y;
	}
	WriteMassiveToFile_1D(y_filename.c_str(), array_to_save, N_with_offset_y);


	//Delete defined temporary arrays
	if(array_to_save)
	{
		delete[] array_to_save;
		array_to_save = NULL;
	}

	if(array_to_save_int)
	{
		delete[] array_to_save_int;
		array_to_save_int = NULL;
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

		if(nodes_storage != NULL) delete [] nodes_storage;

		isMatrixes = false;
	}
}

