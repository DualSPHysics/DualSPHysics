//HEAD_DSCODES
/*
 <DUALSPHYSICS>  Copyright (c) 2020 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
 as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
 
 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

 You should have received a copy of the GNU Lesser General Public License along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JBathymetryPos.h \brief Declares the class \ref JBathymetryPos.

#ifndef _JBathymetryPos_
#define _JBathymetryPos_

#include "JObject.h"
#include "TypesDef.h"
#include <string>
#include <climits>
#include <vector>

class JTrianglesMesh;

//##############################################################################
//# JBathymetryPos
//##############################################################################
/// \brief Manages the information of mesh of triangles.

class JBathymetryPos : protected JObject
{
protected:
  tdouble3 PosMin;      ///<Minimum position of triangles domain.
  tdouble3 PosMax;      ///<Maximum position of triangles domain.
  double   ZminDef;     ///<Minimum Z by default.
  double   Scell;       ///<Size of cells.  
  unsigned Ncx;         ///<Number of cells in X.
  unsigned Ncy;         ///<Number of cells in Y.
  double*  PosZ;        ///<Z-position of cells [Ncx * Ncy].

protected:
  void AllocMemory(unsigned ncx,unsigned ncy);
  tuint2 GetCell(double px,double py)const;
  tuint2 GetCellFit(double px,double py)const;
  tuint2 GetCellFit(const tdouble3& pos)const{ 
    return(GetCellFit(pos.x,pos.y));
  }
  void GetTriangleCells(tuint3 tri,const tfloat3* vpos
    ,tuint2& cmin,tuint2& cmax)const;
  void CalcTrianglePlanes(tuint3 tri,const tfloat3* vpos,tplane3d& pla
    ,tplane3d& pla1,tplane3d& pla2,tplane3d& pla3)const;
  double GetPosz(unsigned cx,unsigned cy)const;

public:
  JBathymetryPos();
  ~JBathymetryPos();
  void Reset();
  void Config(const JTrianglesMesh& tmesh,double scell,double zmindef); //<modified

  tdouble3 GetPosMin()const{ return(PosMin); }
  tdouble3 GetPosMax()const{ return(PosMax); }

  double GetPosz(double px,double py)const;
  double GetPoszInterpolate(double px,double py)const;

  void SaveVtkPoints(std::string file)const;
  void SaveVtkBottom(std::string file,tdouble3 pmin,tdouble3 pmax,double dp
    ,bool interpolate)const;
};

#endif

