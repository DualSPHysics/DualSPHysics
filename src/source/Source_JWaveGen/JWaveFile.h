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
//# - Carga movimiento y elevacion de un fichero para usar en lugar de generacion
//#   regular o irregular. (08-02-2016)
//#############################################################################

#ifndef _JWaveFile_
#define _JWaveFile_

#include "JObject.h"
#include "JTimer.h"
#include <string>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cstdlib>

//==============================================================================
//##############################################################################
//==============================================================================
class JWaveFile : protected JObject
{
protected:
  static const unsigned FILESIZEMAX=104857600; ///<Maximum file size (100mb).

  std::string File;
  unsigned Size;
  unsigned Count;
  unsigned Position;
  double *Times;
  double *Xpos;
  double *Zswl;

  void Resize(unsigned size);
  double GetValue(double timestep,const double *values);

public:
  JWaveFile();
  ~JWaveFile();
  void Reset();
  unsigned GetAllocMemory()const;
  void LoadFile(std::string file,double zswlmod);
  std::string GetFile()const{ return(File); };

  double GetXpos(double timestep){ return(GetValue(timestep,Xpos)); }
  double GetZswl(double timestep){ return(GetValue(timestep,Zswl)); }
};

#endif


