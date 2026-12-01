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

#include <gmsh.h>

#include "iostream"
#include "math.h"

#include "WriteReadData.h"

#include "Convection_Diffusion_problem_2D.h"
//Problems for calculation
Convection_Diffusion_problem_2D * Problems_for_calculation;

using namespace std;


//Number of calculated cases
int N_problems, i_problems;


void ReadInputDataFromFile(void)
{
	using namespace std;

	const int MaxCharRead = 5000;
	char buffer[MaxCharRead];

	ifstream input_data;
	input_data.open("InputData.txt");

	if(input_data.is_open())
	{
		//Number of calculated problems with this scheme
		int problem_number_tmp;

		input_data >> problem_number_tmp;
		input_data.getline(&buffer[0], MaxCharRead, '\n');
		input_data >> N_problems;
		input_data.getline(&buffer[0], MaxCharRead, '\n');
		input_data.getline(&buffer[0], MaxCharRead, '\n');
		
		//Define number of problems
		Problems_for_calculation = new Convection_Diffusion_problem_2D[N_problems];
		if(Problems_for_calculation == NULL)
		{
			std::cout << "Error, when define array Problems_for_calculation of type Convection_Diffusion_problem_2D\n";
		}

		//Set variables for each problem
		for(i_problems = 0; i_problems < N_problems; i_problems++)
		{
			Problems_for_calculation[i_problems].problem_number = problem_number_tmp;
			input_data >> Problems_for_calculation[i_problems].radius_conv_terms_approx;
 			input_data >> Problems_for_calculation[i_problems].Nx;
			input_data >> Problems_for_calculation[i_problems].Ny;
			input_data >> Problems_for_calculation[i_problems].uC;
			input_data >> Problems_for_calculation[i_problems].vC;
			input_data >> Problems_for_calculation[i_problems].rhoC;
			input_data >> Problems_for_calculation[i_problems].GammaC;
			input_data >> Problems_for_calculation[i_problems].Ni;
			input_data >> Problems_for_calculation[i_problems].epsilon_fi;
			input_data >> Problems_for_calculation[i_problems].alpha_fi;
			input_data >> Problems_for_calculation[i_problems].x_b;
			input_data >> Problems_for_calculation[i_problems].x_e;
			input_data >> Problems_for_calculation[i_problems].y_b;
			input_data >> Problems_for_calculation[i_problems].y_e;
			input_data >> Problems_for_calculation[i_problems].alpha_Smith_Hutton;
		}

		input_data.close();

	}
	else
	{
		cout << "The program can not open file InputData.txt to read data."
			<< endl;
	}

}


int main(int argc, char* argv[])
{
	
	ReadInputDataFromFile();

	//Calculate each problem
	for(i_problems = 0; i_problems < N_problems; i_problems++)
	{
		Problems_for_calculation[i_problems].calculate();
		Problems_for_calculation[i_problems].print();
		Problems_for_calculation[i_problems].SaveDataToFile();
		Problems_for_calculation[i_problems].delete_matrixes();
	}

	return 0;
}
