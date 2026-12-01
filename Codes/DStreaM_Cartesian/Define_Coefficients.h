// SPDX-License-Identifier: MIT
// Copyright (c) 2025 Kiril St. Shterev
// Reference: https://doi.org/10.3390/math14030389
//Neighbours number in numerical scheme
int NShapex = 9;
int NShapey = 9;

//Minimal index in scheme
int iShape0 = -4;
int jShape0 = -4;

//Define specific functions or notations used in numerical coefficients
#define Sqrt(a) sqrt(a)
#define Power(x,y) pow((x),(y))
#define Log(x) log((x),(y))

//Definitions for f nodes
#define fim2jm2       fi(i-2,j-2)
#define fim2jm1       fi(i-2,j-1)
#define fim2j       fi(i-2,j)
#define fim2j1       fi(i-2,j+1)
#define fim2j2       fi(i-2,j+2)
#define fim1jm2       fi(i-1,j-2)
#define fim1jm1       fi(i-1,j-1)
#define fim1j       fi(i-1,j)
#define fim1j1       fi(i-1,j+1)
#define fim1j2       fi(i-1,j+2)
#define fijm2       fi(i,j-2)
#define fijm1       fi(i,j-1)
#define fij       fi(i,j)
#define fij1       fi(i,j+1)
#define fij2       fi(i,j+2)
#define fi1jm2       fi(i+1,j-2)
#define fi1jm1       fi(i+1,j-1)
#define fi1j       fi(i+1,j)
#define fi1j1       fi(i+1,j+1)
#define fi1j2       fi(i+1,j+2)
#define fi2jm2       fi(i+2,j-2)
#define fi2jm1       fi(i+2,j-1)
#define fi2j       fi(i+2,j)
#define fi2j1       fi(i+2,j+1)
#define fi2j2       fi(i+2,j+2)

//Definitions for u nodes
#define uim2jm2       u(i-2,j-2)
#define uim2jm1       u(i-2,j-1)
#define uim2j       u(i-2,j)
#define uim2j1       u(i-2,j+1)
#define uim2j2       u(i-2,j+2)
#define uim1jm2       u(i-1,j-2)
#define uim1jm1       u(i-1,j-1)
#define uim1j       u(i-1,j)
#define uim1j1       u(i-1,j+1)
#define uim1j2       u(i-1,j+2)
#define uijm2       u(i,j-2)
#define uijm1       u(i,j-1)
#define uij       u(i,j)
#define uij1       u(i,j+1)
#define uij2       u(i,j+2)
#define ui1jm2       u(i+1,j-2)
#define ui1jm1       u(i+1,j-1)
#define ui1j       u(i+1,j)
#define ui1j1       u(i+1,j+1)
#define ui1j2       u(i+1,j+2)
#define ui2jm2       u(i+2,j-2)
#define ui2jm1       u(i+2,j-1)
#define ui2j       u(i+2,j)
#define ui2j1       u(i+2,j+1)
#define ui2j2       u(i+2,j+2)

//Definitions for v nodes
#define vim2jm2       v(i-2,j-2)
#define vim2jm1       v(i-2,j-1)
#define vim2j       v(i-2,j)
#define vim2j1       v(i-2,j+1)
#define vim2j2       v(i-2,j+2)
#define vim1jm2       v(i-1,j-2)
#define vim1jm1       v(i-1,j-1)
#define vim1j       v(i-1,j)
#define vim1j1       v(i-1,j+1)
#define vim1j2       v(i-1,j+2)
#define vijm2       v(i,j-2)
#define vijm1       v(i,j-1)
#define vij       v(i,j)
#define vij1       v(i,j+1)
#define vij2       v(i,j+2)
#define vi1jm2       v(i+1,j-2)
#define vi1jm1       v(i+1,j-1)
#define vi1j       v(i+1,j)
#define vi1j1       v(i+1,j+1)
#define vi1j2       v(i+1,j+2)
#define vi2jm2       v(i+2,j-2)
#define vi2jm1       v(i+2,j-1)
#define vi2j       v(i+2,j)
#define vi2j1       v(i+2,j+1)
#define vi2j2       v(i+2,j+2)

//Numerical equation for all sectors according selection of f1 and f2
#define NumEqnSector ((f2*vCcalc*x1 - 1.*f1*vCcalc*x2 - 1.*f2*uCcalc*y1 + \
f1*uCcalc*y2)/(vCcalc*x1 - 1.*vCcalc*x2 - 1.*uCcalc*y1 + uCcalc*y2))
