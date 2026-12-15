/*
<DSPHCHRONOLIB> Copyright (c) 2026 by I. Martinez Estevez et al. (see https://doi.org/10.1016/j.cpc.2022.108581). 

EPHYSLAB Environmental Physics Laboratory,Universidade de Vigo, Ourense, Spain.

This file is part of DSPHChronoLib. 

DSPHChronoLib is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.

DSPHChronoLib is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

You should have received a copy of the GNU Lesser General Public License along with DSPHChronoLib. If not, see <http://www.gnu.org/licenses/>. 
*/

//:#############################################################################
//:# Cambios:
//:# =========
//:# - Recibe parametros del objeto en una structuctura. (v0.01 / 03-05-2016)
//:# - Codigo adaptado al estilo de DualSPHysics. (v0.02 / 03-05-2016)
//:# - Uso de JChronoData para configurar y gestionar varios objetos con 
//:#   con multiples uniones. (v0.03 / 10-05-2016)
//:# - Nuevo atributo DataDir en JChronoData. (v0.04 / 10-05-2016)
//:# - Cambio de solver e integrador para evitar valores NaN. (v0.05 / 23-05-2016)
//:# - Procesa todos los objetos de una vez. (v0.06 / 26-05-2016)
//:# - Se cambio el nombre de fomegavel por fomegaace. (v0.07 / 27-05-2016)
//:# - Acoplamiento con Chrono4.0.0. (v1.01 / 13-12-2019)
//:# - Permite ejecuciones Multi Core utilizando el modulo MODULE_PARALLEL. (v2.01 / 20-12-2019)
//:# - Metodo de contacto SMC (SMooth Contact) (v3.01 / 14-01-2020)
//:# - Envio desde DSPH los parametros Young's Modulos y Poisson Ratio para SMC. (v3.02 /16-01-2020)
//:# - Se separan en dos clases los modos de ejecucion Single Core y Multi Core. (v3.03 / 07-02-2020)
//:# - Nuevo objeto link_pulley. (v3.04 / 24-02-2020).
//:# - Nuevo objeto link_coulombdamping. (v3.05 / 27-02-2020)
//:# - Permitidas las ejecuciones Multi Core con SMC en Linux. (v3.06 / 17-04-2020)
//:# - Funciones ApplyInitialVel y ApplyImposedVel para aplicar velocidades
//:#   externas. (v3.07 / 29-06-2020)
//<vs_chronofea_ini>
//:# - FEA: Simulaciones con objetos FEA. (v4.01 / 14-07-2020)
//:# - FEA: Elementos flexibles con formas circulares 2D (v4.02 / 14-07-2020)
//:# - FEA: Elementos flexibles con formas rectangulares 2D (v4.03 / 28-09-2020)
//<vs_chronofea_end>
//:# - Permite la simulacion de ChLinks con coeficientes variables de stiffness 
//:#   y damping. (v4.04 / 04-10-2020)
//<vs_chronofea_ini>
//:# - FEA: Activadas las colisiones entre objetos flexibles y objetos rigidos usando
//:#   la clase chrono/fea/ChContactMaterialMesh (v4.05 / 08-10-2020)
//<vs_chronofea_end>
//:# - Imponer valor de friction de un material sobre otros (v4.06 / 30-10-2020).
//<vs_chronofea_ini>
//:# - FEA: Permite seleccionar el modo de colision de los objetos flexibles (v4.07 / 06-11-2020) 
//:# - FEA: Nuevo link ChLinkNodeRotFrame para conectar FEA nodos a objetos rigidos (v4.08 / 09-11-2020)
//<vs_chronofea_end>
//:# - Posibilidad de multiplicar las fuerzas por coeficientes introducidos por
//:#   por el usuario para escalar las fuerzas en simulaciones 2D (v4.09 / 15-12-2020)
//:# - Uso de coeficientes de friccion dinamico (Kfric) y estatico (Sfric) (v4.10 / 01-03-2021)
//:# - Se permite escalar las fuerzas de manera individual para cada uno de los
//:#   objetos de chrono (v4.11 / 10-03-2021)
//:# - Acoplamiento con la version Chrono-6.0.0 (v6.01 / 10-03-2021)
//<vs_chronofea_ini>
//:# - FEA: Se permite la simulacion de vigas de tipo Euler (v6.02 / 17-03-2021).
//:# - FEA: Creacion de vigas manualmente a partir de una lista de nodos (v6.03 / 29-03-2021).
//:# - FEA: Creacion de vigas manualmente entre dos puntos a una distancia de Dp (v6.04 / 05-04-2021).
//:# - FEA: Calculo de rotationes de cada nodo FEA  (v6.05 / 12-04-2021).
//:# - FEA: Velocidades iniciales lineales y angulares para FEA (v6.06 / 19-04-2021).
//:# - FEA: Funcion para aplicar un desplazamiento dado a cada nodo (v6.07 / 08-05-2021).
//:# - FEA: FEA elementos como cuerpos flotantes (v6.08 / 15-05-2021).
//:# - FEA: Comprueba si las velocidades lineales y angulares fueron inicializadas para los FEA (v6.09 / 17-05-2021).
//:# - FEA: Agrega un multiplicador para la rigidez axial para FEA (v6.10 / 18-06-2021).
//:# - FEA: Resuelto error en la deteccion decolisiones para FEA (v6.11/ 18-06-2021).
//:# - FEA: Renombra BuilderFEA por FeaBeam (v6.12/ 29-06-2021).
//:# - FEA: Construye vigas con nodos compartidos y se utiliza una unica malla (v6.13/ 29-06-2021).
//:# - FEA: Colisiones mesh vs mesh habilitadas para FEA (v6.14 / 01-07-2021).
//:# - FEA: Link_pointframe permite asignar directamente nodos a un objeto rigido (v6.15 / 01-07-2021).
//<vs_chronofea_end>
//:# - Permite el uso de varios hilos con OpenMP para resolver colisiones (v6.16 / 20-07-2021).
//:# - Habilita el uso de FtPause con Chrono (v6.17 / 21-07-2021).
//<vs_chronofea_ini>
//:# - FEA: Se mantiene independencia entre la masa del objeto SPH y de la viga FEA (v6.18 / 22-09-2021)
//:# - FEA: Permite la opcion modified Newton matrix para evaluarlo y ensamblarlo en cada paso (HHT) (v6.19 / 19-11-2021).
//:# - FEA: Almacena los nodos de cada beam como copias en vez de punteros (v6.20 / 22-11-2021).
//:# - FEA: Permite configurar los parametros para el integrador HHT usando una estructura StHHT (v6.21 / 03-01-2022).
//:# - FEA: Aplicar velocidades iniciales en los nodos (v6.22 / 21-06-2022).
//:# - FEA: Aplicar cargas lineales a lo largo de los segmentos (v6.23 / 27-06-2022).
//<vs_chronofea_end>
//:# - Uso de coeficiente de escalado de fuerzas variable (v6.24 / 29-06-2022).
//<vs_chronofea_ini>
//:# - Acoplamiento con chrono-8.0.0 (8.00 / 02-03-2023).
//:# - Agrega 'link_free' y la posibilidad de usar restricciones lineales y torsionales para otros links (8.01 / 02-03-2023).
//:# - Acoplamiento con chrono-9.0.0 (9.0.0 / 02-03-2023).
//<vs_chronofea_end>
//:# - Permite restablecer la simulacion a su estado inicial (v9.1.0 / 03-06-2026).
//:# - FEA: Exporta rotaciones nodales como cuaterniones para actualizar torsion de particulas (v9.1.1 / 03-06-2026).
//:# - Configuracion XML de solver, timestepper, auto substepping y parametros SMC (v9.1.2 / 05-06-2026).
//:# - Defaults de materiales/contacto obtenidos desde Chrono (v9.1.3 / 06-06-2026).
//:#############################################################################

/// \file DSPHChronoLib.h \brief Declares the class \ref DSPHChronoLib which is the interface between DualSPHysics and Chrono.

#ifndef DSPHCHRONOLIB_H
#define DSPHCHRONOLIB_H

#include "TypesDef.h"
#include "JChronoData.h"
#include <string>
#include <iostream>
#include <memory>
#include <vector>

//-Forward declarations to avoid including chrono classes.
namespace chrono {
  class ChSystem;
  class ChSystemMulticore;
  class ChContactMaterial;
  class ChBody;
  class ChLinkLock;
  //<vs_chronofea_ini>:fea
  namespace fea{
    class ChMesh;
    class ChContactSurface;
    class ChNodeFEAxyzrot;
  }
};

class FeaBeams;  //<vs_chronofea>

//##############################################################################
//# DSPHChronoLib
//##############################################################################
/// \brief Defines the class interface between DualSPHysics and Chrono.
class DSPHChronoLib {
public:
  //-States of execution.
  typedef enum { RSTATE_Init,RSTATE_Loading,RSTATE_Results }TpRunState;
  const std::string DsphVersion;   ///<DualSPHysics version
  const std::string DsphChVersion; ///<Interface version
  const std::string DsphChDate;    ///<Interface date
  const std::string ChronoVersion; ///<Chrono version

protected:
  bool DG; ///<Used for Debug.
  const std::string ClassName;

  JChronoData ChData;
  std::string DirOut;

  //-Chrono physical system.
  bool Simulate2D;          ///<True for 2D Simulations.
  bool UseOmp;              ///<Indicates if use of OpenMP is used in Chrono.
  int OmpThreads;           ///<Threads number used by OpenMP.
  int SolverIx;             ///<Indicates the index of chrono solver enum.
  int TimeStepperIx;        ///<Indicates the index of chrono timestepper enum.
  unsigned MaxIter;         ///<Indicates the maximum number of iterations for the solver.
  bool UseSmc;              ///<True if it is using SMC (SMooth Contacts) 
  TpRunState RunState;
  double CollisionCoef;
  double LastChDt;          ///<Last internal Chrono timestep used.
  unsigned LastChSubsteps;  ///<Last number of internal Chrono substeps used.

  //<vs_chronofea_ini>
  FeaBeams *FeaBeamsObj;    ///<Pointer to FeaBeams.
  bool UseFea;              ///<True if the use of Finite Element Analysis is enabled.
  //<vs_chronofea_end>

  /// Constructor
  DSPHChronoLib(const JChronoData& chdata);

  /// Shows license
  void PrintLicense() const;

  /// Initialisation of variables
  void Reset();

  /// Completes the default parameters of Chrono if they are not defined in the XML.
  void GetChDefaultParams();

  /// Saves header for forces for each body and link (ChronoLink_forces.csv,ChronoBody_forces.csv).
  virtual void SaveForcesHead(){};

  /// Establishes the variable coefficients to the link objects.
  virtual void SetVarLinkCoeff(){};

  /// Adds the material properties to a object to enable collisions
  std::shared_ptr<chrono::ChContactMaterial> ConfigSurfaceBody(const JChBody& body);

  //<vs_chronofea_ini>
  //Configure the contact method using ChContactMaterialMesh of ChContactMaterialNodeCloud
  void ConfigContactMethod(JChBodyFea::TpCollisionFea tp,std::shared_ptr<chrono::ChContactMaterial> mat
    ,std::shared_ptr<chrono::fea::ChMesh> mesh,const std::vector<std::shared_ptr<chrono::fea::ChNodeFEAxyzrot>>& nodes
    ,double radius=0.001);
  
  /// Creates a body FEA and adds it to the system
  void ConfigureBodyFea(const JChBody* body,const double dp=0.0);
  //<vs_chronofea_end>

  /// Adds the initial velocity.
  void ApplyInitialVel(const JChBody& body,chrono::ChBody* chbody);

  /// Adds the imposed velocity.
  void ApplyImposedVel(const JChBodyFloating& body,chrono::ChBody* chbody);

  /// Configures the the force actuators for link-lock formulation.
  void ConfigForceActuator(const JChLinkLock* link,chrono::ChLinkLock* chlink);

public:
  /// Destructor.
  virtual ~DSPHChronoLib();

  /// Loads data for bodies and configures objects.
  virtual void Config(std::string dirout,bool svdata,bool simulate2d){};

  /// Loads inertia for bodies.
  virtual void ConfigInertia(){};

  /// Gets license
  std::string GetLicense()const;

  /// Compute a single timestep for each floating and moving body.
  virtual bool RunChrono(double timestep,double dt,bool predictor)=0;

  /// Saves forces for each body and link (ChronoLink_forces.csv,ChronoBody_forces.csv).
  virtual void SaveForces(){};

  /// Obtains positions of Spring link.
  virtual bool GetSpringLinkPositions(const std::string& linkname,tdouble3& p1,tdouble3& p2)const=0;

  /// Obtains RestLength of Spring link.
  virtual double GetSpringLinkRestLength(const std::string& linkname)const=0;

  /// Modifies RestLength of Spring link.
  virtual void SetSpringLinkRestLength(const std::string& linkname,double restlength)const{};

  /// Obtains center of body.
  virtual bool GetBodyCenter(const std::string& bodyname,tdouble3& pcen)const=0;

  /// Returns pointer to ChronoData object.
  const JChronoData* GetChronoData(){ return(&ChData); }

  /// Obtains the last internal Chrono timestep used.
  double GetLastChDt()const{ return(LastChDt); }

  /// Objtains the last number of internal Chrono substeps used.
  unsigned GetLastChSubsteps()const{ return(LastChSubsteps); }

  /// Loads floating data to calculate coupling with Chrono.
  bool SetFtData(word mkbound,const tfloat3& face,const tfloat3& fomegaace);

  /// Loads imposed velocity for floating to calculate coupling with Chrono.
  bool SetFtDataVel(word mkbound,const tfloat3& vlin,const tfloat3& vang); 

  /// Obtains floating data from coupling with Chrono.
  bool GetFtData(word mkbound,tdouble3& fcenter,tfloat3& fvel,tfloat3& fomega)const;

  /// Loads motion data to calculate coupling with Chrono.
  bool SetMovingData(word mkbound,bool simple,const tdouble3& msimple,const tmatrix4d& mmatrix,double stepdt);

  /// Saves Chrono rigid body state for DualSPHysics restart.
  virtual void GetRestartState(double& chtime,unsigned bodycount,unsigned* types
    ,unsigned* mkbounds,tdouble3* pos,double* rot,tdouble3* vel,tdouble3* omega)const=0;

  /// Restores Chrono rigid body state for DualSPHysics restart.
  virtual void SetRestartState(double chtime,unsigned bodycount,const unsigned* types
    ,const unsigned* mkbounds,const tdouble3* pos,const double* rot
    ,const tdouble3* vel,const tdouble3* omega)=0;
 
  //<vs_chronofea_ini>
  /// Saves Chrono FEA node state for DualSPHysics restart.
  virtual void GetRestartStateFea(unsigned feanodecount,unsigned* fearefs,tdouble3* feapos
    ,double* fearot,tdouble3* feavel,tdouble3* feaomega,tdouble3* feaacc,tdouble3* fearotacc)const=0;

  /// Restores Chrono FEA node state for DualSPHysics restart.
  virtual void SetRestartStateFea(unsigned feanodecount,const unsigned* fearefs,const tdouble3* feapos
    ,const double* fearot,const tdouble3* feavel,const tdouble3* feaomega,const tdouble3* feaacc
    ,const tdouble3* fearotacc)=0;

  /// Returns the total number of FEA beam nodes stored by Chrono.
  virtual unsigned GetFeaNodeCount()const=0;
  //<vs_chronofea_end>
};

//##############################################################################
//# DsChronoCpuBase
//##############################################################################
/// \brief Defines common CPU Chrono coupling code shared by all CPU backends.
class DsChronoCpuBase : public DSPHChronoLib {
protected:
  chrono::ChSystem *MphysicalSystem; ///<Pointer to Chrono System
  bool UseMulticoreBackend;          ///<True when the backend is ChSystemMulticore.

  /// Constructor using an already created Chrono system.
  DsChronoCpuBase(const JChronoData &chdata,chrono::ChSystem *system,bool multicorebackend);

  /// Saves header for forces for each body and link (ChronoLink_forces.csv,ChronoBody_forces.csv).
  void SaveForcesHead();

  /// Establishes the variable coefficients to the link objects.
  void SetVarLinkCoeff();

  /// Configures floating bodies
  void ConfigFloating(const JChBody* body);

  /// Configures moving bodies
  void ConfigMoving(const JChBody* body);

  /// Configures fixed bodies
  void ConfigFixed(const JChBody* body);

  //<vs_chronofea_ini>
#ifndef DISABLE_CHRONO_FEA
  /// Configures Finite Element Analysis bodies
  void ConfigFea(const JChBody* body);
#endif
  //<vs_chronofea_end>

  /// Computes the variable timestep for the current step.
  double GetVariableDt(double dt);

public:
  /// Destructor
  ~DsChronoCpuBase() override;

  /// Loads data for bodies and configures objects.
  void Config(std::string dirout,bool svdata,bool simulate2d);

  /// Loads inertia for bodies.
  void ConfigInertia();

  /// Compute a single timestep for each floating and moving body.
  bool RunChrono(double timestep,double dt,bool predictor);

  /// Saves forces for each body and link (ChronoLink_forces.csv,ChronoBody_forces.csv).
  void SaveForces();

  /// Obtains positions of Spring link.
  bool GetSpringLinkPositions(const std::string& linkname,tdouble3& p1,tdouble3& p2)const;

  /// Obtains RestLength of Spring link.
  double GetSpringLinkRestLength(const std::string& linkname)const;

  /// Modifies RestLength of Spring link.
  void SetSpringLinkRestLength(const std::string& linkname,double restlength)const;

  /// Obtains center of body.
  bool GetBodyCenter(const std::string& bodyname,tdouble3& pcen)const;

  /// Saves Chrono rigid body state for DualSPHysics restart.
  void GetRestartState(double& chtime,unsigned bodycount,unsigned* types
    ,unsigned* mkbounds,tdouble3* pos,double* rot,tdouble3* vel
    ,tdouble3* omega)const;

  /// Restores Chrono rigid body state for DualSPHysics restart.
  void SetRestartState(double chtime,unsigned bodycount,const unsigned* types
    ,const unsigned* mkbounds,const tdouble3* pos,const double* rot
    ,const tdouble3* vel,const tdouble3* omega);
  
  //<vs_chronofea_ini>
  /// Saves Chrono FEA node state for DualSPHysics restart.
  void GetRestartStateFea(unsigned feanodecount,unsigned* fearefs,tdouble3* feapos
    ,double* fearot,tdouble3* feavel,tdouble3* feaomega,tdouble3* feaacc,tdouble3* fearotacc)const;

  /// Restores Chrono FEA node state for DualSPHysics restart.
  void SetRestartStateFea(unsigned feanodecount,const unsigned* fearefs,const tdouble3* feapos
    ,const double* fearot,const tdouble3* feavel,const tdouble3* feaomega,const tdouble3* feaacc
    ,const tdouble3* fearotacc);

  /// Returns the total number of FEA beam nodes stored by Chrono.
  unsigned GetFeaNodeCount()const;
  //<vs_chronofea_end>
};

//##############################################################################
//# DsChronoCpuSingle
//##############################################################################
/// \brief Defines the class for single-core Bullet executions.
class DsChronoCpuSingle : public DsChronoCpuBase {
public:
  /// Constructor
  DsChronoCpuSingle(const JChronoData& chdata);

  /// Destructor
  ~DsChronoCpuSingle() override;
};

#endif //!DSPHCHRONOLIB_H
