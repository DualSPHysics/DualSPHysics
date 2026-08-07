//HEAD_DSPH
/*
<DUALSPHYSICS> Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

This file is part of DualSPHysics. 

DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

//:#############################################################################
//:# Cambios:
//:# =========
//:# - Se crea la clase para manejar el los objetos FEA en GPU (19-06-2020).
//:# - Funcion ComputeMotion() encargada de lanzar el kernel (04-09-2020).
//:# - Kernel KerComputeMotion() que realiza el calculo del movimiento de las
//:#   particulas de los objetos FEA en GPU (07-08-2020).
//:# - Actualiza la celda y para evitar superposicion fluid-beam (09-02-2021).
//:# - Se computa la rotacion de las particulas en funcion de la rotacion de 
//:#   los nodos para GPU (12-04-2021).
//:#############################################################################

/// \file JChronoObjectsFea_ker.h \brief Declares functions and CUDA kernels for the FEA objects.

#ifndef _JChronoObjectsFea_ker_
#define _JChronoObjectsFea_ker_

#include "DualSphDef.h"
#include <cuda_runtime_api.h>

/// Implements a set of functions and CUDA kernels for FEA objects.
namespace cuchfea{
  //==============================================================================
  /// Updates the position and velocity of each particle.
  /// Actualiza la posicion y velocidad de cada particula.
  ///------------------------------------------------------------------------------
  /// \param idpg            Array of particle ids.
  /// \param posxyg          Array of particle positions for X and Y axis.
  /// \param poszg           Array of particle positions for Z.
  /// \param velrhog        Array of particle velocities.
  /// \param ptpospg         Array of virtual point positions.
  /// \param movpg           Array of particle movements.
  /// \param idb             Begining id of the FEA particles.
  /// \param simulate2d      Indicates if the simulation is in 2D.
  /// \param pcount          Number of FEA particles.
  /// \param np              Number of particles in the domain.
  /// \param dt              Step time of the simulation [s].
  /// \param timestep        The current time of the simulation [s].
  /// \param scell           Cell size: KernelSize/ScellDiv (KernelSize or KernelSize/2).
  /// \param domcellcode     Key for encoding cell position within the Domain.
  /// \param dcellc          Cells inside DomCells coded with DomCellCode.
  /// \param maprealposminx  Real lower limit of simulation in X (without the periodic condition borders).
  /// \param maprealposminy  Real lower limit of simulation in Y (without the periodic condition borders).
  /// \param maprealposminz  Real lower limit of simulation in Z (without the periodic condition borders).
  //==============================================================================
  void ComputeMotion(const unsigned *idpg,double2 *posxyg,double *poszg
    ,float4 *velrhog,double3 *ptpospg,double3 *movpg,const unsigned idb
    ,bool simulate2d,const unsigned pcount,const unsigned np,const double dt
	  ,const double timestep,float scell,unsigned domcellcode,unsigned *dcellc
    ,double maprealposminx,double maprealposminy,double maprealposminz);

  //==============================================================================
  /// Computes nodal forces from SPH accelerations.
  /// Calcula fuerzas nodales a partir de aceleraciones SPH.
  //==============================================================================
  void ComputeForcesSph(unsigned count,unsigned fpini,unsigned np,float massp,bool uselinloads
    ,unsigned nodecount,const unsigned* ridpmotg,const unsigned* partnodnumg
    ,const float3* partnodposg,const float3* aceg,double3* forceg);
}
#endif //!_JChronoObjectsFea_ker_
