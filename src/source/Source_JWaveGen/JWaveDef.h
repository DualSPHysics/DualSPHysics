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
//#############################################################################

/// \file JWaveDef.h \brief Declara tipos y funciones usados en todas las 
/// clases de \c JWave...

#ifndef _JWaveDef_
#define _JWaveDef_

#include "TypesDef.h"
#include <string>

/// Types of waves.
typedef enum{ 
  WAVE_Null, 
  WAVE_Regular,
  WAVE_Spectrum,
  WAVE_Focused,
  WAVE_File,
  WAVE_Solitary
}TpWaves;

/// Returns name of wave type.
inline const char* GetWaveTypeName(TpWaves twave){
  switch(twave){
    case WAVE_Regular:   return("Regular");
    case WAVE_Spectrum:  return("Spectrum");
    case WAVE_Focused:   return("Focused");
    case WAVE_File:      return("File data");
    case WAVE_Solitary:  return("Solitary");
  }
  return("???");
}


/// Theories of solitary wave.
typedef enum{ 
  TPSOL_Null, 
  TPSOL_Serre,
  TPSOL_Goring,
  TPSOL_Clamond
}TpSolitary;

/// Returns name of solitary wave theory.
inline const char* GetSolitaryName(TpSolitary tsolitary){
  switch(tsolitary){
    case TPSOL_Serre:    return("Rayleigh (Serre 1953)");
    case TPSOL_Goring:   return("Boussinesq (Goring 1978)");
    case TPSOL_Clamond:  return("KdV (Clamond and Germain 1999)");
  }
  return("???");
}


/// Types of paddles.
typedef enum{ 
  PADDLE_Null,
  PADDLE_Piston,
  PADDLE_Flap
}TpPaddle;

/// Returns name of paddle type.
inline const char* GetPaddleTypeName(TpPaddle tpaddle){
  switch(tpaddle){
    case PADDLE_Piston: return("Piston");
    case PADDLE_Flap:   return("Flap");
  }
  return("???");
}


/// Types of spectrum discretization.
typedef enum{ 
   DISCRET_Null
  ,DISCRET_Regular
  ,DISCRET_Random
  ,DISCRET_Stretched
  ,DISCRET_CosStretched
}TpDiscret;   

/// Returns name of spectrum discretization modes.
inline const char* GetNameDiscretization(TpDiscret discret){
  switch(discret){
    case DISCRET_Regular:      return("Regular");
    case DISCRET_Random:       return("Random");
    case DISCRET_Stretched:    return("Energy Stretched");
    case DISCRET_CosStretched: return("Cosine Stretched");
  }
  return("???");
}


/// Parameters for SaveMotion file.
typedef struct{
  double ttime;  //-Tiempo de movimiento que se graba en CSV (0 no se graba nada).
  double dt;     //-Cada cuanto se graba informacion de movimiento en CSV.
  double xpos;   //-Desplazamiento en X para calculo de elevacion.
  double zpos;   //-Distancia al fondo para calculo de velocidad (zpos<0 no graba velocidad).
}StWvSaveMotion;

/// Parameters for SaveSerie file.
typedef struct{
  double tmin;  //-Instante inicial de serie a grabar en CSV (si SvSerie.tmin<SvSerie.tmax).
  double tmax;  //-Instante final de serie a grabar en CSV.
  double dt;    //-Cada cuanto se graba informacion de movimiento en CSV.
  double xpos;  //-Desplazamiento en X para calculo de elevacion.
}StWvSaveSerie;

/// Parameters for SaveSerieWaves file.
typedef struct{
  double tmin;  //-Instante inicial para grabar datos de serie de olas en CSV (si SvSerieWaves.tmin<SvSerieWaves.tmax).
  double tmax;  //-Instante final para grabar datos de serie de olas en CSV.
  double xpos;  //-Desplazamiento en X para calculo de elevacion.
}StWvSaveSerieWaves;

/// Structure with data of waves.
typedef struct {
  double timeini;
  double waveheight;
  double waveperiod;
}StWvWavesData;

/// Defines type of movement.
typedef enum{ 
  WvMOTT_None=0,    ///<No movement.
  WvMOTT_Linear=1,  ///<Linear movement (for pistons).
  WvMOTT_Matrix=2   ///<Matrix movement (for rotation flaps).
}TpWvMotionType;   

/// Structure with the information for moving paddle (linear and matrix movement).
typedef struct{
  TpWvMotionType type;   ///<Type of motion (none, linear, matrix).
  tdouble3 linmov;     ///<Linear displacement to apply to the particles position.
  tdouble3 linvel;     ///<Linear velocity for particles.
  tdouble3 linace;     ///<Linear acceleration for particles (when acceleration movement is computed).
  tmatrix4d matmov;    ///<Matrix transformation to apply to the particles position.
  tmatrix4d matmov2;   ///Matrix transformation to compute acceleration of particles (when acceleration movement is computed).
}StWvPaddleMotion;


/// Dimensions data for AWAS configuration.
typedef struct{
  double dp;            ///<Initial distance between particles [m].
  float scell;          ///<Cell size: KernelSize/ScellDiv (KernelSize or KernelSize/2).
  float kernelh;        ///<The smoothing length of SPH kernel [m].
  float massfluid;      ///<Reference mass of the fluid particle [kg].
  tdouble3 domposmin;   ///<Minimum position of domain.
  tdouble3 domposmax;   ///<Maximum position of domain.
  tdouble3 padposmin;   ///<Minimum position of paddle to locate gauge.
  tdouble3 padposmax;   ///<Maximum position of paddle to locate gauge.
}StWvDimensions;



/// Structure with wave interactions for 2nd order.
typedef struct{
  word wave1;   
  word wave2;   
}StWvOrder2Waves;

/// Structure with coefficients for 2nd order calculations.
typedef struct{
  double aa;   //-Coeficiente para CalcPosition() y CalcElevation() de 2nd orden.
  double bb;   //-Coeficiente para CalcPosition() y CalcElevation() de 2nd orden.
  double dnm;  //-Coeficiente para CalcPosition() y CalcElevation() de 2nd orden.
  double f1;   //-Coeficiente para CalcPosition() de 2nd orden.
  double gnm;  //-Coeficiente para CalcElevation() de 2nd orden.
  double dkl;  //-Coeficiente para CalcElevation() de 2nd orden.
}StWvCoefOrder2;

/// Structure with coefficients for 2nd order calculations.
typedef struct{
  double dnm;   //-Coeficiente para CalcElevation() de 2nd orden.
  double dkl;   //-Coeficiente para CalcElevation() de 2nd orden.
  double aagnm; //-Coeficiente aa*gnm para CalcElevation() de 2nd orden.
  double bbgnm; //-Coeficiente bb*gnm para CalcElevation() de 2nd orden.
}StWvCoefOrder2e;

/// Structure with coefficients for 2nd order calculations.
typedef struct{
  double dnm;   //-Coeficiente para CalcPosition() de 2nd orden.
  double aaf1;  //-Coeficiente aa*f1 para CalcPosition() de 2nd orden.
  double bbf1;  //-Coeficiente bb*f1 para CalcPosition() de 2nd orden.
}StWvCoefOrder2x;


#endif


