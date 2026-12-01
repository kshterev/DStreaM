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

#include "Convection_Diffusion_problem_2D.h"

//This struct is used to sort data according x, y and z position
typedef struct
{
	double x, y, z;
	//Indexes for Cartesian coordinates
	int i, j, k;

} position_t;

//function used to sort array of int variables
int sort_xyz(void const *a, void const *b)
{
	position_t *pa, *pb;

	pa = (position_t *) a;
	pb = (position_t *) b;

	if( pa->x < pb->x) return -1;
	if( pa->x > pb->x) return 1;

	if( pa->y < pb->y) return -1;
	if( pa->y > pb->y) return 1;

	if( pa->z < pb->z) return -1;
	if( pa->z > pb->z) return 1;

	return 0;
}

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

	//Neighbours number in numerical scheme
	#define NShapex 9
	#define NShapey 9

	//Minimal index in scheme
	#define iShape0 -4
	#define jShape0 -4

	//Nx,Ny number of internal points
	//N_offset_x, N_offset_y - number of all points of array containing offsets
	//NShapex, NShapey - number of used neighbours of element ij in numerical scheme
	N_with_offset_x = Nx + max(2,NShapex - 1);
	N_with_offset_y = Ny + max(2,NShapey - 1);
	N_with_offset_a = N_with_offset_x * N_with_offset_y;

	//Define arrays
	//fi_storage      = new double [N_with_offset_a];
	//dfdx_storage    = new double [N_with_offset_a];
	//dfdy_storage    = new double [N_with_offset_a];
// 	//d2fdxdy_storage = new double [N_with_offset_a];

// 	x_storage = new double [N_with_offset_x];
// 	y_storage = new double [N_with_offset_y];
//
// 	u_storage     = new double [N_with_offset_a];
// 	v_storage     = new double [N_with_offset_a];
// 	rho_storage   = new double [N_with_offset_a];
// 	Gamma_storage = new double [N_with_offset_a];

	nodes_storage = new node_struct[N_with_offset_a];
	//Sector_number_storage = new int[N_with_offset_a];

	//Set pointers to storage arrays
	//dfdx_pointer    = &dfdx_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
	//dfdy_pointer    = &dfdy_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
	//d2fdxdy_pointer = &d2fdxdy_storage [-iShape0 + (-jShape0)*N_with_offset_x];

// 	x_pointer       = &x_storage    [-iShape0];
// 	y_pointer       = &y_storage    [-jShape0];
// 	fi_pointer      = &fi_storage   [-iShape0 + (-jShape0)*N_with_offset_x];
// 	u_pointer       = &u_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
// 	v_pointer       = &v_storage    [-iShape0 + (-jShape0)*N_with_offset_x];
// 	rho_pointer     = &rho_storage  [-iShape0 + (-jShape0)*N_with_offset_x];
// 	Gamma_pointer   = &Gamma_storage[-iShape0 + (-jShape0)*N_with_offset_x];

	nodes_pointer   = &nodes_storage[-iShape0 + (-jShape0)*N_with_offset_x];
	//Sector_number_pointer = &Sector_number_storage[-iShape0 + (-jShape0)*N_with_offset_x];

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
		#define x(i,j) (x_b + (i) * hx)
		#define y(i,j) (y_b + (j) * hy)
		//Initilize variables
		for (j = jShape0; j < N_with_offset_y + jShape0; j++)
		{
			for(i = iShape0; i < N_with_offset_x + iShape0; i++)
			{
				node(i,j).fi = 0;
				node(i,j).fi_sol = 0;
				node(i,j).u = 0;
				node(i,j).v = 0;
// 				node(i,j).w = 0;
// 				node(i,j).x = 0;
// 				node(i,j).y = 0;
// 				node(i,j).z = 0;
// 				node(i,j).Gamma = 0;
// 				node(i,j).rho = 0;
// 				node(i,j).N_neighbour_nodes_conv = 0;
// 				for(counter = 0; counter < N_neighbour_nodes_conv_max; counter++)
// 				{
// 					//Set unvalid number to obtain error if somewhere is used
// 					node(i,j).neighbour_nodes_conv_array_index[counter] = -1000;
// 				}

				//x(i,j) = x_b + i * hx;
				//y(i,j) = y_b + j * hy;
// 				rho(i,j)   = rhoC  ;
// 				Gamma(i,j) = GammaC;
// 				Sector_number(i,j) = -1;


				//Set value inside computational domain
				fi(i,j) = 0;
				//dfdx(i,j) = 0;
				//dfdy(i,j) = 0;
				//d2fdxdy(i,j) = 0;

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
					////Calculate Stuth-Hutton problem
					//u(i,j) =  2.0*max(y_b,y(i,j))*(1.0 - pow(max(x_b,x(i,j)-0.5*hx),2));
					//v(i,j) = -2.0*max(x_b,x(i,j))*(1.0 - pow(max(y_b,y(i,j)-0.5*hy),2));

					u(i,j) =  2.0*y(i,j)*(1.0 - pow(x(i,j)-0.5*hx,2));
					v(i,j) = -2.0*x(i,j)*(1.0 - pow(y(i,j)-0.5*hy,2));

					//Set initial guess for computational domain and BC for x=x_b and y=y_e
					fi(i,j) = 0;//fi(i,j) = 1.0 - tanh(alpha_Smith_Hutton);;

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

					u(i,j) =  2.0*y(i,j)*(1.0 - pow(x(i,j)-0.5*hx,2));
					v(i,j) = -2.0*x(i,j)*(1.0 - pow(y(i,j)-0.5*hy,2));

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
		// for(j = 0; j < Ny; j++)
		// {
		// 	for(i = 0; i < Nx; i++)
		// 	{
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
		}
		///////////////////////////////////////////////////////////////////////////////////////////////////////////////////

		if(range_conv_terms_approx == 1)
		{
			cout << "Upwind    ";
		}
		else if(range_conv_terms_approx == 2)
		{
			cout << "Minmod    ";
		}
		else if(range_conv_terms_approx == 3)
		{
			cout << "QUICK     ";
		}
		else if(range_conv_terms_approx == 4)
		{
			cout << "SUPERBEE  ";
		}
		else
		{
			cout << "range=" << range_conv_terms_approx;
		}
		
		//Start measure calculation time
		t0 = std::chrono::steady_clock::now();//clock_t::now();

		Iter = 0;
		//Calculate
		do
		{
			//Start iteration each time at different corner of computational domain
			int i_b, i_e, i_step, j_b, j_e, j_step;
			#define N_corners 4
			//Index of computational domain corenr
			int i_corner = Iter % N_corners;
			//Skip computational domain corner rotate
			if(1 < range_conv_terms_approx) i_corner = 0;
			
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


//					Sector_number(i,j) = i_sector_conv;

					fi_old = fi(I0);

					double TVD_value_1 = 0;
					double TVD_value_2 = 0;
					double TVD_value_3 = 0;
					double TVD_value_4 = 0;

					#ifndef upwind_scheme
						if(range_conv_terms_approx == 2)
						{
							//TVD scheme is Min-Mod
							TVD_s_in_coeff_No_BC_MinMod(TVD_value_1,fi(i-2,j),fi(i-1,j),fi(i,j),fi(i+1,j),hx,hx,hx,hx,u(i,j))
							TVD_s_in_coeff_No_BC_MinMod(TVD_value_2,fi(i-1,j),fi(i,j),fi(i+1,j),fi(i+2,j),hx,hx,hx,hx,u(i+1,j))
							TVD_s_in_coeff_No_BC_MinMod(TVD_value_3,fi(i,j-2),fi(i,j-1),fi(i,j),fi(i,j+1),hy,hy,hy,hy,v(i,j))
							TVD_s_in_coeff_No_BC_MinMod(TVD_value_4,fi(i,j-1),fi(i,j),fi(i,j+1),fi(i,j+2),hy,hy,hy,hy,v(i,j+1))
						}
						else if(range_conv_terms_approx == 3)
						{
							//TVD scheme is QUICK
							TVD_s_in_coeff_No_BC_QUICK(TVD_value_1,fi(i-2,j),fi(i-1,j),fi(i,j),fi(i+1,j),hx,hx,hx,hx,u(i,j))
							TVD_s_in_coeff_No_BC_QUICK(TVD_value_2,fi(i-1,j),fi(i,j),fi(i+1,j),fi(i+2,j),hx,hx,hx,hx,u(i+1,j))
							TVD_s_in_coeff_No_BC_QUICK(TVD_value_3,fi(i,j-2),fi(i,j-1),fi(i,j),fi(i,j+1),hy,hy,hy,hy,v(i,j))
							TVD_s_in_coeff_No_BC_QUICK(TVD_value_4,fi(i,j-1),fi(i,j),fi(i,j+1),fi(i,j+2),hy,hy,hy,hy,v(i,j+1))
						}
						else if(range_conv_terms_approx == 4)
						{
							//TVD scheme is SUPERBEE
							TVD_s_in_coeff_No_BC_SUPERBEE(TVD_value_1,fi(i-2,j),fi(i-1,j),fi(i,j),fi(i+1,j),hx,hx,hx,hx,u(i,j))
							TVD_s_in_coeff_No_BC_SUPERBEE(TVD_value_2,fi(i-1,j),fi(i,j),fi(i+1,j),fi(i+2,j),hx,hx,hx,hx,u(i+1,j))
							TVD_s_in_coeff_No_BC_SUPERBEE(TVD_value_3,fi(i,j-2),fi(i,j-1),fi(i,j),fi(i,j+1),hy,hy,hy,hy,v(i,j))
							TVD_s_in_coeff_No_BC_SUPERBEE(TVD_value_4,fi(i,j-1),fi(i,j),fi(i,j+1),fi(i,j+2),hy,hy,hy,hy,v(i,j+1))
						}
					#endif //End of upwind_scheme

//					//Here TVD schemes are implemented in coefficients as in SIMPLE-TS.
//					//This approach is unconverged for convective problem
//					double aT1 = maximum0V( Fx(i,j),     u(i,j)    )
//						  #ifndef upwind_scheme
//							- Fx(i,j) * TVD_value_1
//						  #endif //End of upwind_scheme
//						  ;
//
//					double aT2 = maximum0V(-Fx(i+1,j),-u(i+1,j))
//						  #ifndef upwind_scheme
//							- Fx(i+1,j) * TVD_value_2
//						  #endif //End of upwind_scheme
//						  ;
//
//					double aT3 = maximum0V( Fy(i,j),     v(i,j)    )
//						  #ifndef upwind_scheme
//							- Fy(i,j) * TVD_value_3
//						  #endif //End of upwind_scheme
//						  ;
//
//					double aT4 = maximum0V(-Fy(i,j+1),-v(i,j+1))
//						  #ifndef upwind_scheme
//							- Fy(i,j+1) * TVD_value_4
//						  #endif //End of upwind_scheme
//						  ;
//
//					fi(I0) = (1.0 - alpha_fi) * fi(I0) + alpha_fi * ((aT1 * fi(i-1,j) + aT2 * fi(i+1,j) + aT3 * fi(i,j-1) + aT4 * fi(i,j+1)) / (aT1 + aT2 + aT3 + aT4));

					//Here TVD schemes are implemented in source term to be converged when calculate convective problem.
					double aT1 = maximum0V( Fx(i,j),   u(i,j)  );
					double aT2 = maximum0V(-Fx(i+1,j),-u(i+1,j));
					double aT3 = maximum0V( Fy(i,j),   v(i,j)  );
					double aT4 = maximum0V(-Fy(i,j+1),-v(i,j+1));

					double b = 0;
					#ifndef upwind_scheme
					if(1 < range_conv_terms_approx)
					{
						//The approximation scheme is TVD
						b =   Fx(i  ,j) * TVD_value_1*(fi(i  ,j) - fi(i-1,j))
							- Fx(i+1,j) * TVD_value_2*(fi(i+1,j) - fi(i  ,j))
							+ Fy(i  ,j) * TVD_value_3*(fi(i  ,j) - fi(i,j-1))
							- Fy(i,j+1) * TVD_value_4*(fi(i,j+1) - fi(i  ,j));
					}
					#endif //End of upwind_scheme

					fi(I0) = (1.0 - alpha_fi) * fi(I0) + alpha_fi * ((aT1 * fi(i-1,j) + aT2 * fi(i+1,j) + aT3 * fi(i,j-1) + aT4 * fi(i,j+1) + b) / (aT1 + aT2 + aT3 + aT4));

					//Calculate residual
					if(r_fi_max < fabs(fi_old - fi(I0)))
					{
						r_fi_max = fabs(fi_old - fi(I0));
					}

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

// 			if(!(Iter % 1000))
// 			{
// 				cout << "Iter=" << Iter << ", r_fi_max=" << r_fi_max << endl;
// 			}
			
			Iter++;
		}
		while((Iter < Ni) && (epsilon_fi < r_fi_max));
		

 		//cout << "Calculation is finished!\n";
 	}
 	
	//Get clock when clauclations are finished
	auto t1 = std::chrono::steady_clock::now();//clock_t::now();
	auto us = std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
	auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
	time_calc = std::chrono::duration<double>(t1 - t0).count();

//	if(problem_number == problem_number_Smith_Hutton)
//	{
//		Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution();
//		//cout << "error_sol_max=" << error_sol_max << ", ";
//	}
	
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
				//L1 += (1.0/(Nx*Ny)) * fabs(node(i,j).error_sol);
				//L2 += (1.0/(Nx*Ny)) * pow2((node(i,j).error_sol),2);
			}
		}

		L2 = sqrt(L2);
		Linfinity = error_sol_max;
	}

}

//Use uniform Cartesian mesh
#define xB(i) (x_b_B + (i) * hxB)
#define yB(j) (y_b_B + (j) * hyB)

/*
//This function calculate numericaly minimal distance from point to a surface. In this case the surface is Smitgh and Hutton exact solution
Receive: coordinates of checked point xCheck, yCheck and fCheck
Return:  minimal distance (difference) from point to surface
 */
void Convection_Diffusion_problem_2D::Calculate_numerical_solution_error_compared_to_SmithHutton_problem_exact_solution(void)
{
	//Calculoate fine besh to capture basic changes in a solution
	//Divisible nodes of the basic mesh MUST coinside to the nodes of numerical calculation to ensure the null difference
	//where the numerical solution is the same as exact
	double x_b_B = x(0,0);
	double x_e_B = x(Nx,0);
	double y_b_B = y(0,1);
	double y_e_B = y(0,Ny);

	//The NxBasic will be arround 10000 number, that is divbisible by Nx
	int NxBasic = Nx*(int)(10000/Nx);
	int NyBasic = Ny*(int)( 5000/Ny);
	int NaBasic = NxBasic * NyBasic;
	
	double * fBasic;
	fBasic = new double[NaBasic];
	
	
	double hxB = (x_e_B - x_b_B) / (NxBasic - 1);
	double hyB = (y_e_B - y_b_B) / (NyBasic - 1);
	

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

			double xCheck = x(i,j);
			double yCheck = y(i,j);
			double fCheck = fi(I0);

			double distance_min2 = 1e10;
			double range = 0.25;
			
// 			for(int jB = 0; jB < NyBasic; jB++)
// 			{
// 				for(int iB = 0; iB < NxBasic; iB++)
// 				{

			//Calculate check point to skip calculations if the numerical solution is the same as exact one
			node(i,j).fi_sol = Exact_SmithHutton(xCheck, yCheck, xSLb, ySLb);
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
	cout << "r=" << range_conv_terms_approx 
		<< ", alpha=" << alpha_fi 
		<< ",	Nx = " << Nx << ", Ny = " << Ny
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
	//Use temporary array
	double * array_to_save;
	array_to_save = new double[N_with_offset_a];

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


// 	string Sector_number_filename =
// 						  "Sector_number.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_"  + std::to_string(Nx+2)        + ".Ny_"    + std::to_string(Ny+2)
// 						+ ".txt";
// 
// 	WriteMassiveToFile_2D(Sector_number_filename.c_str(), Sector_number_storage, N_with_offset_x, N_with_offset_y, 3);


	string x_filename = "x.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_" + std::to_string(Nx+2) + ".Ny_" + std::to_string(Ny+2) + ".txt";
	j = 0;
	//for (i = 0; i < N_with_offset_x; i++)
	for(i = iShape0; i < N_with_offset_x + iShape0; i++)
	{
		//int I0 = index_array(i,j);
		array_to_save[i-iShape0] = x(i,j);//nodes_storage[I0].x;
	}
	WriteMassiveToFile_1D(x_filename.c_str(), array_to_save, N_with_offset_x);

	string y_filename = "y.rC_" + std::to_string(range_conv_terms_approx) + ".Nx_" + std::to_string(Nx+2) + ".Ny_" + std::to_string(Ny+2) + ".txt";
	i = 0;
	//for (j = 0; j < N_with_offset_y; j++)
	for (j = jShape0; j < N_with_offset_y + jShape0; j++)
	{
		//int I0 = index_array(i,j);
		array_to_save[j-jShape0] = y(i,j);//nodes_storage[I0].y;
	}
	WriteMassiveToFile_1D(y_filename.c_str(), array_to_save, N_with_offset_y);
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

		delete [] nodes_storage;

		isMatrixes = false;
	}
}

