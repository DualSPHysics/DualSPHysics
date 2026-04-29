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
//# - Genera movimiento de piston a partir de velocidad de cada altura. (08-06-2013)
//# - Parametro smooth para el calculo de velocidad. (12-06-2013)
//# - Remplaza long long por llong. (01-10-2015)
//#############################################################################

#ifndef _JMLPiston1D_
#define _JMLPiston1D_

#include "DualSphDef.h"
#include "JObject.h"
#include <string>
#include <vector>
#include <fstream>

class JMLPistonData;
class JLog2;
class JXml;
class TiXmlElement;
class JMLPistonDataZsurf;

//##############################################################################
//# JMLPiston1D
//##############################################################################
class JMLPiston1D : protected JObject
{
private:
  JLog2 *Log;
  const bool Cpu;
  const word MkBound;          //-Mk-bound de particulas seleccionadas.
  const std::string FileVelx;  //-Fichero con velocidades en X.
  const double IncPosz;        //-Valor que se suma a la posicion z de las velocidades para que cuadre con la z de las particulas.
  const double TimeDataIni;    //-Marca el instante a partir del que empieza a leer los datos de velocidades para t=0.
  const unsigned Smooth;       //-Nivel de suavizado en el calculo de velocidad por punto.

  JMLPistonData *DataVelx;
  JMLPistonData *DataVelz;

  bool SolidPiston;  //-El piston es solido, no deformable, normalmente no se aplica con datos de 1 layer.

  word Id;           //-Identificador de piston para motion.
  unsigned IdBegin;  //-Id de primera particula del piston.
  unsigned Np;       //-Numero de particulas del piston.
  double TimeMax;    //-Instante maximo de simulacion.
  double Dp;         //-Separacion entre particulas.
  double PoszMin;    //-Valor minimo de Z en particulas del piston.

  unsigned PoszCount;  //-Numero de particulas en el rango (PoszMin,PoszMax).
  double *Posz;        //-Lista de posiciones Z en el rango (PoszMin,PoszMax) [PoszCount].

  //-Vars para calculo de movimiento.
  double LastTime;     //-Ulimo tiempo calculado con CalculateMotion(). 
  double *LastMovx;    //-Desplazamiento absoluto hasta LastTime. 
  unsigned TimeCount;  //-Numero de tiempos en DataVelx.
  unsigned TimeStep;   
  double TimeValueStep;   
  double *MovxStep;    //-Desplazamiento absoluto hasta TimeValueStep. 
  double *VelxStep;    //-Velocidad en TimeValueStep. 
  double *Movx;        //-Desplazamiento entre las dos ultimas llamadas a CalculateMotion(). 
  double *Velx;        //-Velocidad en el instante de la ultima llamada a CalculateMotion(). 
  unsigned TimexCache,TimezCache;
  double *VelxCache;   //-
  double *VelzCache;   //-

  void LoadVelocity(double timemax,const std::string &filevx,const std::string &filevz);
  void ConfigParts(unsigned np,const tfloat3 *pos);
  void InitMotion();
  void GetVelxTime(unsigned ctime,double* vel);


public:
  JMLPiston1D(JLog2 *log,bool cpu,word mkbound,std::string filevelx,double incposz,double timedataini,unsigned smooth);
  ~JMLPiston1D();
  void Reset();
  llong GetAllocMemoryCpu()const;

  void Config(word pistonid,unsigned idbegin,unsigned np,double timemax,std::string dirdata);
  void Prepare(double dp,double poszmin,unsigned poszcount);

  void CalculateMotion(double time);
  void ResetMotion();

  unsigned GetPoszCount()const{ return(PoszCount); }
  
  const double* GetMovx()const{ return(Movx); }
  const double* GetVelx()const{ return(Velx); }

  word GetMkBound()const{ return(MkBound); }
  word GetId()const{ return(Id); }
  unsigned GetIdBegin()const{ return(IdBegin); }
  unsigned GetNp()const{ return(Np); }
  double GetPoszMin()const{ return(PoszMin); }

  void GetConfig(std::vector<std::string> &lines,bool full)const;
  
};

#endif

