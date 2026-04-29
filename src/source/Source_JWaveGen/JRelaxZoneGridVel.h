/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 
 
 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

//#############################################################################
//# Descripcion:
//# =============
//# Esta clase carga CSV con series de velocidad en distintos puntos y
//# calcula la velocidad interpolada en cualquier punto en cualquier instante.
//# Implementada para JRelaxZone con datos de externos (por ejemplo de SWASH).
//#
//# Cambios:
//# =========
//# - Creacion de clase. (24-11-2016)
//#############################################################################

/// \file JRelaxZoneGridVel.h \brief Declares the class \ref JRelaxZoneGridVel.

#ifndef _JRelaxZoneGridVel_
#define _JRelaxZoneGridVel_

#include "JObject.h"
#include "TypesDef.h"
#include <string>
#include <cstdlib>
#include <vector>

class JMLPistonDataXYZ;

//##############################################################################
//# JRelaxZoneGridVel
//##############################################################################
/// \brief Defines class to manage information of runtime in long processes.

class JRelaxZoneGridVel : protected JObject
{
protected:
  bool Ready;
  bool Data3D; //-Datos en distintas posiciones Y. Data3D=(Npy>1)

  std::vector<JMLPistonDataXYZ*> DataCols; //-Lista datos en columnas xy.

  unsigned Npx;   //-Numero de columnas de datos en X.
  unsigned Npy;   //-Numero de columnas de datos en Y.
  
  double Pxmin;   //-Posicion minima en X.
  double Pymin;   //-Posicion minima en Y.
  double Dpx;     //-Distancia entre datos en X.
  double Dpy;     //-Distancia entre datos en Y.

  double DtDataMin;    //-Dt de datos cargados (el menor).
  double TimeDataMax;  //-Tiempo maximo de datos cargados.
  
  double Pzmin;    //-Posicion minima en Z de DataCols. 
  double Pzmax;    //-Posicion maxima en Z de DataCols. 
  double Dpz;      //-Distancia entre puntos con valores interpolados.
  unsigned Npz;    //-Numero de puntos para cada DataCol.
  unsigned NpTot;  //-Numero de puntos para todos los DataCol. Nptot=Npz*DataColsCount()

  unsigned Npxz;   //-Numero de puntos para cada fila de DataCol en la misma y. Npxz=Npx*Npz
  unsigned Npx1;   //-Npx1=Npx-1
  unsigned Npy1;   //-Npy1=Npy-1
  unsigned Npz1;   //-Npz1=Npz-1

  double *PosZ;  //-Posicion Z de puntos de DataCols. [Npz]

  double *VelX;  //-Velocidad X en puntos de DataCols. [Nptot]
  double *VelZ;  //-Velocidad Z en puntos de DataCols. [Nptot]

  JMLPistonDataXYZ* GetByPosXY(double x,double y)const;
  void ConfigPointsZ(double dpz);

public:
  JRelaxZoneGridVel();
  ~JRelaxZoneGridVel();
  void Reset();

  void LoadDataFiles(std::string filesvel,unsigned filesxini,unsigned filesxcount,unsigned filesyini,unsigned filesycount,bool loadvelz,double tmax,double timedataini);
  void Config(tdouble3 move,double dpz);

  unsigned GetNpx()const{ return(Npx); }
  unsigned GetNpy()const{ return(Npy); }
  unsigned GetNpz()const{ return(Npz); }
  unsigned GetNpTot()const{ return(NpTot); }

  unsigned DataColsCount()const{ return(unsigned(DataCols.size())); }
  const JMLPistonDataXYZ* GetDataCols(unsigned c)const;
  const JMLPistonDataXYZ* GetDataColsNear(double x,double y,double distmax)const;

  double GetDpx()const{ return(Dpx); }
  double GetDpy()const{ return(Dpy); }
  double GetDpz()const{ return(Dpz); }

  double GetPxmin()const{ return(Pxmin); }
  double GetPymin()const{ return(Pymin); }
  double GetPzmin()const{ return(Pzmin); }

  tdouble3 GetDataPosMin()const{ return(TDouble3(Pxmin,Pymin,Pzmin)); }
  tdouble3 GetDataPosMax()const{ return(TDouble3(Pxmin+Dpx*Npx,Pymin+Dpy*Npy,Pzmin+Dpz*Npz)); }

  const double* GetVelX()const{ return(VelX); }
  const double* GetVelZ()const{ return(VelZ); }

  double GetDtDataMin()const{ return(DtDataMin); }
  double GetTimeDataMax()const{ return(TimeDataMax); }

  bool DataInX()const{ return(VelX!=NULL); }
  bool DataInZ()const{ return(VelZ!=NULL); }

  void CalcVelTime(double t,unsigned smooth);

  inline void GetInterpolationDataX(double posx,unsigned &cx,double &fx)const;
  inline void GetInterpolationDataY(double posy,unsigned &cy,double &fy)const;
  inline void GetInterpolationDataZ(double posz,unsigned &cz,double &fz)const;
  
  tdouble3 CalcVelPoint(const tdouble3 &pos)const;
  tfloat3 CalcVelPointF3(const tdouble3 &pos)const{ return(ToTFloat3(CalcVelPoint(pos))); }

};

#endif


