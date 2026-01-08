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
//# - Agrupa informacion de velocidad en los tres ejes mediante el uso de 
//#   varios JMLPistonData, uno para cada eje. (25-11-2016)
//#############################################################################

#ifndef _JMLPistonDataXYZ_
#define _JMLPistonDataXYZ_

#include "TypesDef.h"
#include "JObject.h"
#include <string>
#include <vector>
#include <fstream>

class JMLPistonData;

//==============================================================================
//##############################################################################
//==============================================================================
class JMLPistonDataXYZ : protected JObject
{
private:
  JMLPistonData *DataX;
  JMLPistonData *DataY;
  JMLPistonData *DataZ;

  double PosX;            //-Posicion X de puntos.
  double PosY;            //-Posicion Y de puntos.

public:
  JMLPistonDataXYZ();
  ~JMLPistonDataXYZ(){ DestructorActive=true; Reset(); }
  void Reset();
  llong GetAllocMemoryCpu()const;

  static tdouble2 LoadDataXY(std::string file);

  void LoadData(char axis,std::string file,double tmax,double timedataini);

  double GetDtMin()const;
  double GetTimeMax()const;

  double GetPosX()const{ return(PosX); }
  double GetPosY()const{ return(PosY); }
  tdouble2 GetPosXY()const{ return(TDouble2(PosX,PosY)); }

  double GetPosZmin()const;
  double GetPosZmax()const;

  bool DataInX()const{ return(DataX!=NULL); }
  bool DataInY()const{ return(DataY!=NULL); }
  bool DataInZ()const{ return(DataZ!=NULL); }

  void GetVelTime(double timevalue,unsigned smooth,unsigned np,const double *posz,double *velx,double *vely,double *velz);

  const JMLPistonData* GetDataX()const{ return(DataX); }
};


#endif

