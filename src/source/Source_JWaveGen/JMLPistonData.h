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
//# Cambios:
//# =========
//# - Carga perfil de velocidad en X y Z y devuelve datos interpolados. (06-06-2013)
//# - Parametro smooth en GetVel(). (12-06-2013)
//# - Actualizacion de formato con valor PosY. (09-05-2014)
//# - La velocidad en Z no se interpola cuando solo hay 3 puntos de velocidad 
//#   porque significa que solo hay velocidad de 1 layer y por tanto el piston 
//#   se mueve en bloque. (20-05-2015)
//# - Remplaza long long por llong. (01-10-2015)
//# - Gestion de excepciones mejorada.  (15-09-2019)
//#############################################################################

#ifndef _JMLPistonData_
#define _JMLPistonData_

#include "TypesDef.h"
#include "JObject.h"
#include <string>
#include <vector>
#include <fstream>

//==============================================================================
//##############################################################################
//==============================================================================
class JMLPistonData : protected JObject
{
protected:
  static void RunExceptioonStatic(const std::string &srcfile,int srcline
    ,const std::string &method
    ,const std::string &msg,const std::string &file="");

private:
  static const unsigned SIZEINITIAL=500;

  std::string FileData;         //-Fichero de datos.
  double CfgTimeMin,CfgTimeMax; //-Intervalo de tiempos seleccionados.

  bool Interpolate;       //-Se aplica interpolacion en ComputeVelTime(), normalmente no se aplica con datos de 1 layer.

  unsigned TimesSize;     //-Tiempos para los que se reserva memoria.
  unsigned TimesCount;    //-Tiempos almacenados con sus puntos.
  double *Times;          //-Tiempos almacenados.

  unsigned PointsPerTime; //-Puntos por cada instante.
  double PosX;            //-Posicion X de puntos.
  double PosY;            //-Posicion X de puntos.
  double *PosZ;           //-Posicion Z de puntos.
  double *Vel;            //-Velocidad en puntos.

  unsigned SizeVelSmooth;
  double *VelSmooth;      //-Para uso de Smooth.

  double PosZmin,PosZmax; //-Posicion Z minima y maxima.

  unsigned Position;      //-Ultima posicion de Times[] utilizada.

  void ResizeMemory(unsigned ntimes);
  double VelFondo(double vx,double pz,double fondo,double pz2)const;
  double VelFondo2(double vx,double pz,double fondo,double pz2)const;
  double ComputeVelTime(unsigned ctime,double posz)const;

public:
  JMLPistonData();
  ~JMLPistonData(){ DestructorActive=true; Reset(); }
  void Reset();
  llong GetAllocMemoryCpu()const;

  static tdouble2 LoadDataXY(std::string file);

//  void LoadData(std::string file,double tmax=-1,double timedataini=0);
  void LoadData(std::string file,double tmax,double timedataini);

  void SetInterpolate(bool interpolate){ Interpolate=interpolate; }
  bool GetInterpolate()const{ return(Interpolate); }

  unsigned GetTimesCount()const{ return(TimesCount); }
  unsigned GetPointsPerTime()const{ return(PointsPerTime); }
  double GetPosX()const{ return(PosX); }
  double GetPosY()const{ return(PosY); }
  double GetPosZmin()const{ return(PosZmin); }
  double GetPosZmax()const{ return(PosZmax); }

  double GetTime(unsigned ctime)const;
  double GetPosz(unsigned ctime,unsigned cpoint)const;
  double GetVel(unsigned ctime,unsigned cpoint)const;

  void GetVel(unsigned ctime,unsigned np,const double *posz,double *vel,unsigned smooth);
  void GetVelTime(double timevalue,unsigned np,const double *posz,double *vel,unsigned smooth);

  double ComputeVel(double timevalue,double posz);
  double ComputePosZmax(double timevalue);
};


#endif

