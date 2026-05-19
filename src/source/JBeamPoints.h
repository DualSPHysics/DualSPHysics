//HEAD_DSTOOLS
/*
<DUALSPHYSICS> Copyright (c) 2025 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

This file is part of DualSPHysics. 

DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/


//#############################################################################
//# Clase con funciones basicas para calculos de beams.
//# ===========================================================================
//# Cambios:
//# =========
//# - Implementacion inicial. (12-05-2021)
//#############################################################################

/// \file JBeamPoints.h \brief Declares the class \ref JBeamPoints.

#ifndef _JBeamPoints_
#define _JBeamPoints_

#include "JObject.h"
#include "TypesDef.h"
#include <string>
#include <vector>


//##############################################################################
//# JBeamPoints
//##############################################################################
/// \brief Performs clipping operations on basic shapes.

class JBeamPoints : protected JObject
{
public:
  //- Returns space vectors in nodes.
  static void ComputeNodeVectors2D(unsigned cnod,unsigned nodcount,const tdouble3 *nodpos
    ,const tdouble3 dir,tdouble3 &vec1,tdouble3 &vec2);
  static void ComputeNodeVectors3D(unsigned cnod,unsigned nodcount,const tdouble3 *nodpos
    ,const tdouble3 dir,tdouble3 &vec1,tdouble3 &vec2);
  static void ComputeAllNodeVectors(const unsigned nodcount,const tdouble3 *nodpos
    ,tdouble3 *vec1,tdouble3 *vec2,bool simulate2d=false);
  static void ComputeAllNodeVectors2D(const unsigned nodcount,const tdouble3 *nodpos
    ,tdouble3 *vec1,tdouble3 *vec2);
  static void ComputeAllNodeVectors3D(const unsigned nodcount,const tdouble3 *nodpos
    ,tdouble3 *vec1,tdouble3 *vec2);
  
  //- Computes particles data in beam starting from initial particles data.
  static void ComputePartDataNode(const unsigned nodcount,const tdouble3 *nodpos
     ,unsigned np,const tdouble3* pos,const tfloat3 *nor
     ,unsigned *partnodnum,tfloat3 *partnodpos,tfloat3 *partnodnor,bool simulate2d=false);
  static void ComputePartDataNode2D(const unsigned nodcount,const tdouble3 *nodpos
    ,unsigned np,const tdouble3* pos,const tfloat3 *nor
    ,unsigned *partnodnum,tfloat3 *partnodpos,tfloat3 *partnodnor);
  static void ComputePartDataNode3D(const unsigned nodcount,const tdouble3 *nodpos
    ,unsigned np,const tdouble3* pos,const tfloat3 *nor
    ,unsigned *partnodnum,tfloat3 *partnodpos,tfloat3 *partnodnor);
  static void ComputePartData2D(const unsigned nodcount,const tdouble3 *nodpos
    ,const tdouble3 *nodvec1,const tdouble3 *nodvec2
    ,unsigned np,const unsigned *partnodnum,const tfloat3 *partnodpos
    ,const tfloat3 *partnodnor,tdouble3* pos,tfloat3 *nor);

  //- Computes the tangent vector in a given node.
  static tdouble3 ComputeNodeTangent(unsigned cnod,unsigned nodcount,const tdouble3 *nodpos);

  //- Computes the normal vector in a given node.
  static void ComputeNodeIndexLocalZ(const tplane3d &pla,const double dismax,const double tolerance
    ,const double dnode,const double invdnode,const unsigned maxcn,const tdouble3 &ps,unsigned &cn,double &localz);
  //- Computes the rotation on each node according to the displacement.
  static void ComputeBeamRot(const unsigned nodcount,const tdouble3* nodinitpos
    ,const tdouble3* nodpos,const tdouble3 size,double* beamrot
    ,double* beamdx=NULL,bool simulate2d=false);
  static void ComputeBeamRot2D(const unsigned nodcount,const tdouble3* nodinitpos
    ,const tdouble3* nodpos,const tdouble3 size,double* beamrot,double* beamdx=NULL);
  static void ComputeBeamRot3D(const unsigned nodcount,const tdouble3* nodinitpos
    ,const tdouble3* nodpos,const tdouble3 size,tdouble3* beamrot,double* beamdx=NULL);

  //- Computes the bending moment on each node according to the displacement.
  static void ComputeBendingMoment(const unsigned nodcount,const tdouble3 *nodinitpos
    ,const tdouble3 *nodpos,const bool paf,const bool pbf,const tdouble3 size,const double young
    ,double *bendingm,bool simulate2d=false);
  static void ComputeBendingMoment2D(const unsigned nodcount,const tdouble3 *nodinitpos
    ,const tdouble3 *nodpos,const bool paf,const bool bf,const tdouble3 size,const double young
    ,double *bendingm);
  static void ComputeBendingMoment3D(const unsigned nodcount,const tdouble3 *nodinitpos
    ,const tdouble3 *nodpos,const bool paf,const bool bf,const tdouble3 size,const double young
    ,tdouble3 *bendingm);

  //- Computes the stress on a particle according to the bending moment of each node.
  //static void ComputeBeamStress(const unsigned nodcount,const unsigned idn,const double *bendingm
  //  ,const tdouble3 posp,const tdouble3 size,const tfloat3 relpos,double &beamstress,bool simulate2d=false);
  static void ComputeBeamStress2D(const unsigned nodcount,const unsigned idn,const double *bendingm
    ,const tdouble3 posp,const tdouble3 size,const tfloat3 relpos,double &beamstress);
  static void ComputeBeamStress3D(const unsigned nodcount,const unsigned idn,const tdouble3 *bendingm
    ,const tdouble3 posp,const tdouble3 size,const tfloat3 relpos,double &beamstress);
  
  //-Computes relative positions of particles with initial positions
  static void ComputePartRelPos(const unsigned nodcount,const tdouble3 *nodpos,const unsigned np
    ,const unsigned *partnodnum,const tdouble3 *initpos,tfloat3 *relpos,bool simulate2d=false);

};

#endif

