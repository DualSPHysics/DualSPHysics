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
//# - Genera movimiento de piston 2D a partir de velocidad de cada altura. (13-05-2014)
//# - Cambio de nombre de las clases. (17-05-2014)
//# - Comprueba que no se creen varios pistones con el mismo mkbound. (17-05-2014)
//# - Remplaza long long por llong. (01-10-2015)
//#############################################################################

#ifndef _JMLPiston2D_
#define _JMLPiston2D_

#include "TypesDef.h"
#include "JObject.h"
#include <string>
#include <vector>
#include <fstream>

class JMLPiston1D;
class JLog2;
class JMLPiston2DGpu;

//##############################################################################
//# JMLPiston2D
//##############################################################################
class JMLPiston2D : protected JObject
{
private:
  typedef struct{
    std::string filevelx;   //-Fichero con velocidades en X.
    double posy;            //-Posicion de datos en Y.
    double timedataini;     //-Marca el instante a partir del que empieza a leer los datos de velocidades para t=0.
  }StVelConfig;

private:
  JLog2 *Log;
  const bool Cpu;
  const word MkBound;       //-Mk-bound de particulas seleccionadas.
  const double IncPosz;     //-Valor que se suma a la posicion z de las velocidades para que cuadre con la z de las particulas.
  const unsigned Smoothz;   //-Nivel de suavizado en el calculo de velocidad por punto en Z.
  const unsigned Smoothy;   //-Nivel de suavizado en el calculo de velocidad por punto en Y.

  word Id;                  //-Identificador de piston para motion.
  unsigned IdBegin;         //-Id de primera particula del piston.
  unsigned Np;              //-Numero de particulas del piston.
  double TimeMax;           //-Instante maximo de simulacion.
  std::string DirData;      //-Ruta a datos de velocidades.

  double Dp;           //-Separacion entre particulas.
  double PoszMin;      //-Valor minimo de Z en particulas del piston.
  unsigned PoszCount;  //-Numero de particulas en el rango (PoszMin,PoszMax).
  double PosyMin;      //-Valor minimo de Y en particulas del piston.
  unsigned PosyCount;  //-Numero de particulas en el rango (PosyMin,PosyMax).
  unsigned PosSize;    //-Numero total de posicines (PosSize=PosyCount*PoszCount).


  bool Ready;               //-Indica que el objeto ya esta preparado para el calculo de movimiento.
  std::vector<StVelConfig> ListConfig;   //-Almacena configuracion inicial de velocidades.
  std::vector<JMLPiston1D*> ListPiston; //-Almacena pistones 1D con velocidades para calculo de datos en posiciones Z.
  unsigned PistonCount;                  //-Numero de pistones en ListPiston;

  double *PistonPosy;    //-Posy de cada piston [PistonCount].
  unsigned *PosLocation; //-Posicion con respecto a los pistones, 0 antes del primero, 1 entre pistones 0 y 1,... [PosyCount].

  double *PistonMovx;    //-Vector con movimiento en X de cada piston [PoszCount*PistonCount].
  double *PistonVelx;    //-Vector con velocidad en X de cada piston [PoszCount*PistonCount].

  double *MovVelyz;      //-Vector con movimiento y velocidad en X para cada posicion y*z [PosSize*2].
  double *MovVelyz2;     //-Copia de MovVelyz para aplicar Smoothy [PosSize*2].

  JMLPiston2DGpu* Piston2DGpu; //-Object for GPU use.

public:
  JMLPiston2D(JLog2 *log,bool cpu,word mkbound,double incposz,unsigned smoothz,unsigned smoothy);
  ~JMLPiston2D();
  void Reset(bool all);
  llong GetAllocMemoryCpu()const;
  llong GetAllocMemoryGpu()const;

  void AddVelData(std::string filevelx,double posy,double timedataini);

  void Config(word pistonid,unsigned idbegin,unsigned np,double timemax,std::string dirdata);
  void Prepare(double dp,unsigned np,const tdouble3* pos);

  void CalculateMotion(double time);

  const double* GetMovyz()const{ return(MovVelyz); }
  const double* GetVelyz()const{ return(MovVelyz? MovVelyz+PosSize: NULL); }

  const double* GetMovyzGpu()const;
  const double* GetVelyzGpu()const;

  word GetMkBound()const{ return(MkBound); }
  word GetId()const{ return(Id); }
  unsigned GetIdBegin()const{ return(IdBegin); }
  unsigned GetNp()const{ return(Np); }
  double GetPosyMin()const{ return(PosyMin); }
  double GetPoszMin()const{ return(PoszMin); }
  unsigned GetPosyCount()const{ return(PosyCount); }
  unsigned GetPoszCount()const{ return(PoszCount); }

};

#endif

