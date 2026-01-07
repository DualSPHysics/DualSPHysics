//HEAD_DSPH
/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
 as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
 
 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

 You should have received a copy of the GNU Lesser General Public License along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

//#############################################################################
//# Cambios:
//# =========
//# - Clase para gestionar uno o varios pistones de velocidad-X. (10-05-2014)
//# - Remplaza long long por llong. (01-10-2015)
//# - Improved exception management. (19-03-2020)  
//# - Comprueba opcion active en elementos de primer y segundo nivel. (19-03-2020)  
//# - Nueva funcion CalculateMontionInit() para permitir el reinicio. (30-10-2021)  
//#############################################################################

#ifndef _JMLPistons_
#define _JMLPistons_

#include "JObject.h"
#include "DualSphDef.h"
#include <string>
#include <vector>

//#define DISABLE_MLPISTONS     ///<It allows compile without MLPistons library.

class JXml;
class TiXmlElement;
class JLog2;
class JMLPiston1D;
class JMLPiston2D;
class JMLPistonsGpu;

//##############################################################################
//# XML format in _FmtXML_MLPistons.xml.
//##############################################################################

//##############################################################################
//# JMLPistons
//##############################################################################
/// \brief Manages Multi-Layer Pistons.

#ifdef DISABLE_MLPISTONS
class JMLPistons : protected JObject
{
public:
/// Structure with motion information of JMLPiston2D.
  typedef struct {
    unsigned np;
    unsigned idbegin;
    double posymin;
    double poszmin;
    unsigned poszcount;
    const double* movyz;
    const double* velyz;
  }StMotionInfoPiston2D;

public:
  JMLPistons(bool usegpu,JLog2* log,std::string dirdata){}
  ~JMLPistons(){}
  void Reset(){}
  static bool Available(){ return(false); }
  llong GetAllocMemoryCpu()const{ return(0); }
  llong GetAllocMemoryGpu()const{ return(0); }

  void LoadFileXml(const std::string& filexml,const std::string& place){}
  void LoadXml(const JXml* sxml,const std::string& place){}
  bool ConfigPiston(word mkbound,word pistonid,unsigned idbegin,unsigned np,double timemax){ return(false); }
  bool ExistsPistonByMk(word mkbound){ return(false); }
  void CheckPistons(){}
  void PreparePiston(double dp,unsigned np,const tdouble3* pos){}

  void VisuConfig(std::string txhead,std::string txfoot){}

  void SetTimeMod(double timemod){}
  double GetTimeMod()const{ return(0); }
  void CalculateMontionInit(double timeinit){}

  void CalculateMotion1d(double time){}

  unsigned GetPiston1dCount()const{ return(0); }
  JMLPiston1D* GetPiston1d(unsigned num)const{ return(NULL); }

  double GetPoszMin()const{ return(0); }
  unsigned GetPoszCount()const{ return(0); }
  const byte* GetPistonId()const{ return(NULL); }
  const double* GetMovx()const{ return(NULL); }
  const double* GetVelx()const{ return(NULL); }

  const byte* GetPistonIdGpu()const{ return(NULL); }
  const double* GetMovxGpu()const{ return(NULL); }
  const double* GetVelxGpu()const{ return(NULL); }


  unsigned GetPiston2dCount()const{ return(0); }
  JMLPiston2D* GetPiston2d(unsigned num)const{ return(NULL); }

  StMotionInfoPiston2D CalculateMotion2d(unsigned num,double time){ StMotionInfoPiston2D v; return(v); }
};


#else
class JMLPistons : protected JObject
{
public:
/// Structure with motion information of JMLPiston2D.
  typedef struct {
    unsigned np;
    unsigned idbegin;
    double posymin;
    double poszmin;
    unsigned poszcount;
    const double* movyz;
    const double* velyz;
  }StMotionInfoPiston2D;

private:
  JLog2* Log;
  const bool UseGpu;
  const bool Cpu;
  const std::string DirData;
  double TimeMod;       ///<Modifies the timestep for piston motion.

  std::vector<JMLPiston1D*> List1d;
  std::vector<JMLPiston2D*> List2d;

  bool PistonsReady;   //-Indica que el objeto ya esta preparado para el calculo de movimiento.

  //-Vars para gestion de pistones 1D de forma conjunta.
  unsigned Piston1dCount;
  double PoszMin;      //-Posicion Z minima de todos los pistones.
  unsigned PoszCount;  //-Numero de posiciones Z de los pistones (comun para todos);

  static const unsigned PistonIdSize=2048;
  byte*   PistonId;    //-Contiene el id del piston en funcion del codigo de particula moving [PistonIdSize].
  double* MovVel;      //-Almacena Movx y Velx de todos los pistones 1D (only GPU) [PoszCount*Piston1dCount*2].

  JMLPistonsGpu* PistonsGpu; //-Object for GPU use.

  bool Use_AwasZsurf;  //-AWAS-Zsurf.

  void ReadXml(const JXml* sxml,TiXmlElement* lis);
  void PreparePiston1d(double dp,unsigned np,const tdouble3* pos);

public:
  JMLPistons(bool usegpu,JLog2* log,std::string dirdata);
  ~JMLPistons();
  void Reset();
  static bool Available(){ return(true); }
  llong GetAllocMemoryCpu()const;
  llong GetAllocMemoryGpu()const;

  void LoadFileXml(const std::string& filexml,const std::string& place);
  void LoadXml(const JXml* sxml,const std::string& place);
  bool ConfigPiston(word mkbound,word pistonid,unsigned idbegin,unsigned np,double timemax);
  bool ExistsPistonByMk(word mkbound);
  void CheckPistons();
  void PreparePiston(double dp,unsigned np,const tdouble3* pos);

  void VisuConfig(std::string txhead,std::string txfoot);

  void SetTimeMod(double timemod);
  double GetTimeMod()const{ return(TimeMod); }
  void CalculateMontionInit(double timeinit);

  void CalculateMotion1d(double time);

  unsigned GetPiston1dCount()const{ return(unsigned(List1d.size())); }
  JMLPiston1D* GetPiston1d(unsigned num)const;

  double GetPoszMin()const{ return(PoszMin); }
  unsigned GetPoszCount()const{ return(PoszCount); }
  const byte* GetPistonId()const{ return(PistonId); }
  const double* GetMovx()const{ return(MovVel); }
  const double* GetVelx()const{ return(MovVel? MovVel+(PoszCount*Piston1dCount): NULL); }

  const byte* GetPistonIdGpu()const;
  const double* GetMovxGpu()const;
  const double* GetVelxGpu()const;


  unsigned GetPiston2dCount()const{ return(unsigned(List2d.size())); }
  JMLPiston2D* GetPiston2d(unsigned num)const;

  StMotionInfoPiston2D CalculateMotion2d(unsigned num,double time);
};
#endif

#endif


