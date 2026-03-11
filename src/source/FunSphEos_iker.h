//HEAD_DSCODES
/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
 as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
 
 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

 You should have received a copy of the GNU Lesser General Public License along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file FunSphEos_iker.h \brief implements CUDA device functions for Equation of State for SPH.

#include "TypesDef.h"
#include "DualSphDef.h"
#include <cuda_runtime_api.h>

/// Implements CUDA device functions for Equation of State for SPH.
namespace cufsph{

//##############################################################################
//# Equation of State - Monaghan, 1994
//##############################################################################
//#define CTE_AVAILABLE
#ifdef CTE_AVAILABLE
//------------------------------------------------------------------------------
/// Returns pressure starting from density using equation of state 
/// based on [Monaghan, 1994].
//------------------------------------------------------------------------------
__device__ float ComputePressMonaghanCte(float rho){
  //return(CTE.cteb*(pow(rho*CTE.ovrhopzero,CTE.gamma)-1.0f));
  //-With -use_fast_math, precision is improved without affecting performance.
  //-Without -use_fast_math, performance is improved (8%-15%) without affecting precision.
  rho*=CTE.ovrhopzero;
  if(int(CTE.gamma)==7){
    const float r2=rho*rho;
    rho*=(r2*r2*r2);
    return(CTE.cteb*(rho-1.0f));
  }
  return(CTE.cteb*(pow(rho,CTE.gamma)-1.0f));
}
#endif
//------------------------------------------------------------------------------
/// Returns pressure starting from density using equation of state 
/// based on [Monaghan, 1994].
//------------------------------------------------------------------------------
__device__ float ComputePressMonaghan(float rho,float rho0,float b,float gamma){ 
  //return(b*(pow(rho/rho0,gamma)-1.0f)); 
  //-With -use_fast_math, precision is improved without affecting performance.
  //-Without -use_fast_math, performance is improved (8%-15%) without affecting precision.
  rho/=rho0;
  if(int(gamma)==7){ 
    const float r2=rho*rho;
    rho*=(r2*r2*r2);
    return(b*(rho-1.0f));
  }
  return(b*(pow(rho,gamma)-1.0f));
}


//##############################################################################
//# Default Equation of State.
//##############################################################################
#ifdef CTE_AVAILABLE
//------------------------------------------------------------------------------
/// Returns pressure starting from density using default equation of state.
//------------------------------------------------------------------------------
__device__ float ComputePressCte(float rho){ 
  return(ComputePressMonaghanCte(rho));
}
#endif
//------------------------------------------------------------------------------
/// Returns pressure starting from density using default equation of state.
//------------------------------------------------------------------------------
__device__ float ComputePress(float rho,float rho0,float b,float gamma,float cs0){ 
  return(ComputePressMonaghan(rho,rho0,b,gamma));
}


}
