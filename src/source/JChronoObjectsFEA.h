/*
<DUALSPHYSICS> Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

This file is part of DualSPHysics. 

DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

//:###############################################################################################
//:# Cambios:
//:# =========
//:# - Se crea la clase para manejar la transferencia de fuerzas y posiciones entre DSPH y 
//:#   Chrono (11-05-2020).
//:# - Se incorporan funciones para almacenar las particulas de cada objeto (12-05-2020).
//:# - Funcion para introducir fuerzas en el array para aplicarlas a los nodos de Chrono (15-05-2020).
//:# - Array de puntos para almcenar una linea virtual entre los extremos del Beam (18-05-2020).
//:# - Actualizacion de posiciones de las particulas en funcion del desplazamiento de los nodos (19-05-2020).
//:# - Actualizacion de velocidades de las particulas en funcion del desplazamiento de los nodos (10-06-2020).
//:# - Se agregan funciones para obtener las particulas donde se van a calcular las fuerzas
//:#   para aplicar a los nodos (11-06-2020).
//:# - Se incorpora una variable para conocer si el dominio es 2D o 3D (11-06-2020). 
//:# - Se incorpora un objeto JGaugeForce para calcular las fuerzas en el objeto FEA (11-06-2020).
//:# - Nuevas funciones para gestionar la transferencia de informacion entre CPU y GPU (19-06-2020).
//:# - Posibilidad de guardar VTK de los nodos mediente la funcion SaveVtkNodes() (18-09-2020).
//:# - Posibilidad de posiciones y fuerzas en fichero CSV mediente la funcion SaveCSV() (24-09-2020).
//:# - Gruarda ficheros csv y vtk de nodos por cada objeto FEA (26-10-2020).
//:# - Permite la deficion de objetos flexibles por rango de mkbound (02-11-2020).
//:# - Comprueba que ya existen objetos con los mkbounds definidos (03-11-2020).
//:# - Permite simulacion de objetos 3D (04-11-2020).
//:# - Se incopora la opcion de agregar fuerzas externas desde CSV (04-12-2020).
//:# - Permite aplicar fuerzas acumuladas de la interaccion de particulas y de fichero externo (06-12-2020).
//:# - Actualiza la celda y para evitar superposicion fluid-beam (09-02-2021).
//:# - Reserva correctamente la memoria para los arrays de desplazamientos de CPU y GPU para
//:#   cuando varia el Np (22-02-2021).
//:# - Se computa la rotacion de las particulas en funcion de la rotacion de los nodos para CPU (07-04-2021).
//:# - Se computa la rotacion de las particulas en funcion de la rotacion de los nodos para GPU (12-04-2021).
//:# - Calculo de stress en el beam (31-01-2023).
//:# - Simulacion del beam en cualquier direccion (23-10-2023).
//:# - Se incorpora la sincronizacion de puntos de amarre con nodos FEA (05-05-2026).
//:# - Se agregan salidas CSV/VTK de depuracion para comparar geometria y fuerzas FEA (12-05-2026).
//:# - Se corrige la actualizacion de posicion de particulas FEA usando desplazamientos en CPU/GPU (19-05-2026).
//:# - Se evalua la geometria FEA en frame local de cada beam para evitar dependencias de ejes globales (19-05-2026).
//:###############################################################################################

/// \file JChronoObjectsFea.h \brief Declares the class \ref JChronoObjectsFea.

//<vs_chronofea_ini>
#ifndef _JChronoObjectsFea_
#define _JChronoObjectsFea_

#include "JLog2.h"
#include "JCaseParts.h"
#include "JMotion.h"
#include "JObject.h"
#include "JSphMk.h"
#include "Functions.h"
#include "JXml.h"
#include "JDsGaugeSystem.h"
#include "JLinearValue.h"
#ifdef _WITHGPU
  #include "FunctionsCuda.h"
#endif
#include <string>
#include <vector>
#include <float.h>
#include <climits>

class JChronoObjectFea;
class DSPHChronoLib;
class JChBodyFea;
class JChronoData;
class JSphCpu;
class JDsFtForcePoints;

struct StSaveData{
  double start;
  double finish;
  double dtout;
  unsigned precision;
  StSaveData()
    :start    (0)
    ,finish   (DBL_MAX)
    ,dtout    (0)
    ,precision(6){}
};

#ifdef DISABLE_CHRONO
#include "JChronoObjectsFeaUndef.h"
#else
//##############################################################################
//# JChronoObjectsFea
//##############################################################################
/// \brief Manages a set of JChronoObjectFea

class JChronoObjectsFea : protected JObject
{
private:
  static JChronoData* ChronoDataXml; ///<Chrono data loaded from XML. | Datos de Chrono cargados del XML.

  JLog2* Log;							   ///<Shows the information in the console and in Run.out file. | Muestra la informacion en la consola y en el fichero Run.out.
  //-Const attributes
  const bool Cpu;            ///<Indicates the execution only on CPU. | Indica la ejecucion solo en CPU.
  const bool Simulate2D;	   ///<Indicates if the domain is 2D (true) or 3D (false). | Indica si el dominio es 2D (true) o 3D (false).
  const double Dp;				   ///<Initial distance between particles. | Distancia inicial entre particulas.
  const unsigned CaseNfixed; ///<Number of fixed boundary particles. 
  const JSphMk* MkInfo;		   ///<Stores information for the Mk of the particles. | Almacena informacion para el Mk de las particulas.
  const tfloat3 Gravity;     ///<Gravity acceleration [m/s^2]. | Aceleracion de la gravedad [m/s^2].

  unsigned ChObjFeaCount;	   ///<Number of JChronoObjectFea stored in the vector. | Numero de JChronoObjectFea almacenados en el vector.
 
  std::vector<JChronoObjectFea*> ChFeaList;	///<Vector of JChronoObjectFea objects. | Vector de objetos JChronoObjectFea.
  
  void Reset();
  void LoadXml(const JXml* sxml,const std::string &place);
  void ReadXml(const JXml* sxml,TiXmlElement* lis);

public:
  JChronoObjectsFea(const JXml* sxml,const std::string &place
    ,bool cpu,bool simulate2D,double dp,unsigned casenfixed
    ,const JSphMk* mkinfo,JChronoData* chronodataxml,tfloat3 g);
  ~JChronoObjectsFea();

  static JChronoData* GetChronoData() { return(ChronoDataXml); } /// Returns the Chrono data loaded from XML. | Devuelve los datos de Chrono cargados del XML.

  unsigned GetChObjFeaCount()const{ return(ChObjFeaCount); }  /// Returns the number of JChronoObjectFea objects. | Devuelve el numero de objetos JChronoObjectsFea.
  
  void Init(const StFloatingData* ftobjs,const unsigned ftcount
    ,const unsigned casnpb,DSPHChronoLib* chronolib,const double timemax);

  void ConfigDomain(const unsigned np,const unsigned* idp
    ,const typecode* code,const tdouble3* pos,const tfloat3* boundnor);
  
  void SavePart(unsigned numfile);

  bool UseFea(const word mkbound)const;   

  void VisuConfig(std::string txhead,std::string txfoot)const;

  void ComputeForcesCpu(const tfloat3* acec,const unsigned* ridpmot
    ,JDsFtForcePoints* ftpoints,const double timestep);

  void ConfigMooringForcePoints(JDsFtForcePoints* ftpoints);
  void SyncMooringForcePoints(JDsFtForcePoints* ftpoints);

  void RunMotionCpu(double dt,const JSphCpu* sphcpu,const unsigned* ridpmot
    ,const unsigned* idp,tdouble3* pos,unsigned* dcell,tfloat4* velrho
    ,typecode* code,tfloat3* boundnor,unsigned nstep,double timestep);

#ifdef _WITHGPU
  void ComputeForcesGpu(const float3* aceg,const unsigned* ridpmot
    ,JDsFtForcePoints* ftpoints,const double timestep);

  void RunMotionGpu(bool periactive,double dt,const unsigned* ridpmot,const unsigned* idp,double2* posxy
    ,double* posz,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor
    ,unsigned nstep,double timestep);
#endif	

  void GetStress(const unsigned np,const unsigned* idp,const tdouble3* pos,double* stress);
};

//##############################################################################
//# JChronoObjectFea
//##############################################################################
/// \brief Manages the particles of a Chrono FEA

class JChronoObjectFea : protected JObject
{
private:  
  static const bool FullOut=false; ///<To give extra information by console. | Para dar informacion extra por consola.

  //-Save data properties
  double TimeStart;         ///<Start of data saving. | Inicio de guardado de datos.
  double TimeFinish;        ///<End of data saving. | Final de guardado de datos.
  double DtOut;             ///<Save frequency. | Frecuencia de guardado.
  unsigned Precision;       ///<Number of digits to save (default=6). | Numero de digitos a guardar (default=6).
  
  JLog2* Log;                ///<Shows the information in the console and in Run.out file. | Muestra la informacion en la consola y en el fichero Run.out.

  //-Const attributes
  const bool Debug;          ///<To give extra information by console and saving it in csv files. | Para dar informacion extra por consola y guardandola en ficheros csv.
  const bool Simulate2D;     ///<Indicates if the domain is 2D (true) or 3D (false). | Indica si el dominio es 2D (true) o 3D (false).
  const bool Cpu;            ///<Indicates the execution only on CPU. | Indica la ejecucion solo en CPU.
  const double Dp;           ///<Initial distance between particles [m]. | Distancia inicial entre particulas [m].
  const unsigned CaseNfixed; ///<Number of fixed boundary particles. 
  const bool SvCsv;          ///<Indicates if node data will be saved in csv file.| Indica si los datos de nodos seran guardados en un csv.
  const bool SvVtkNodes;     ///<Indicates if node vtk will be generated. | Indica si los vtk de nodos seran generados.
  const bool SvVtkGeometry;  ///<Indicates if geometry vtk will be generated. | Indica si los vtk de geometria seran generados.
  const tfloat3 Gravity;     ///<Gravity acceleration [m/s^2]. | Aceleracion de la gravedad [m/s^2].
  const bool UseChrono;      ///<Indicates if chrono will be called to solve the movement. | Indica si se llamara a chrono para resolver el movimiento.
  const bool UseRot;         ///<Uses Chrono node rotations for FEA particle torsion. | Usa rotaciones de nodos Chrono para torsion de particulas FEA.
  const std::string DataDir; ///<Path where the FEA data will be stored. | Ruta donde se almacenaran los datos FEA.

  //-Configurations
  double Yref;               ///<The Y-Position of the beam for 2D cases. | Posicion Y de la viga en casos 2D.
  bool Backward;             ///<Indicates if the first node is the higher of the beam. | Indica si el primer nodo de la viga es el mas alto.
  bool UseGravity;           ///<Indicates if the gravity will be computed by each beam particle. | Indica si se computara la gravedad en cada particula de la viga.
  bool UseLinLoads;          ///<Indicates if the forces will be applied as linear loads along the beam, otherwise the forces will be applied on the nodes. | Indica si las fuerzas se aplicaran como cargas lineales a lo largo de la viga, de lo contrario, las fuerzas se aplicaran en los nodos.
  bool ComputeStress;        ///<Indicates if the stress is calculated or not. | Indica si se calcula el stress o no.

  //-Pointer to from other classes
  JLinearValue*  LinearForce;///<Used to read forces from a file. | Usado para leer fuerzas desde un fichero.
  JLinearValue*  LinearLoad; ///<Used to read loads from a file. | Usado para leer cargas desde un fichero.
  JChBodyFea*    BodyFea;    ///<Object FEA that contains the user-defined features by the XML.| Objeto FEA que contiene las caracteristicas definidas por el usuario en el XML.
  //-Parameters for loading external data.
  std::string ForceFileName;///<File to load external forces. | Fichero para cargar fuerzas externas.
  std::string LoadFileName; ///<File to load external loads. | Fichero para cargar cargas externas.
  //unsigned ForceCount;    ///<Number of force vectors to load. | Numero de vectores de fuerzas a cargar.
  bool UseExtForce;         ///<Indicates if the force application is from file. | Indica si la aplicacion de fuerzas es desde fichero.
  bool UseExtLoad;          ///<Indicates if the load application is from file. | Indica si la aplicacion de cargas es desde fichero.
  bool FromSph;             ///<Indicates if the forces are calculated by SPH formulation. | Indica si las fuerzas se calculan por la formulacion de SPH.

  //-Floating object properties.
  float Massp;              ///<The mass of each particle of the beam [kg]. | Masa de cada particula de la viga [kg].
  unsigned FtIdx;           ///<Index of the floating body. | Indice del objeto flotante.

  //-Initial conditions 
  tdouble3 LinearVelini;   ///<Initial linear velocities [m/s].    | Velocidades lineales iniciales [m/s].
  tdouble3 AngularVelini;  ///<Initial angular velocities [rad/s]. | Velocidades angulates iniciales [rad/s].

  //-Measures of beam
  double Radius;           ///<Radius of the body [m]. | Radio del cuerpo [m].
  double Length;           ///<Length of the body in axial direction [m]. | Longitud del cuerpo en direccion axial [m].
  double SegLen;           ///<Length of each segment of the body in axial direction [m]. | Longlitud de cada segmento del cuerpo en direccion axial [m].
  double BeamLen;          ///<Length of the beam axial direction [m]. | Longlitud de la viga en direccion axial [m].
  unsigned NodeCount;      ///<Number of nodes. | Numero de nodos.
  unsigned BlockCount;     ///<Number of blocks of particles to calculate forces. | Numero de bloques de particulas para calular fuerzas.
  float BeamWidth;         ///<Width of beam for visualisation.
  tdouble3 UniVec;         ///<Unitary vector of the beam. | Vector unitario de la viga.
  tdouble3 Pa0;            ///<Initial position of the node A. | Posicion inicial del nodo A.
  tdouble3 Pb0;            ///<Initial position of the node B. | Posicion inicial del nodo B.

  //-Information about particles
  word Mk;                 ///<Body Mk. | Mk del cuerpo.
  const word Mkbound;      ///<Body Mkbound. | Mkbound del cuerpo.
  std::string Mkbtxt;      ///<Stores the text with the mkbound to throw exceptions. | Alamacena el texto con el mkbound para lanzar excepciones.
  typecode Code;           ///<Code of Body. | Codigo del cuerpo.
  unsigned Count;          ///<Number of particles. | Numero de particulas.
  unsigned IdBegin;        ///<First id of particles. | Primer id de las particulas.
  unsigned Np;             ///<Number of particles in the domain. | Numero de particulas en el dominio.

  //-Temporary arrays for initialisation (they are freed after initialisation). 
  tdouble3* InitPos;       ///<Initial position of particle [Count].
  tfloat3*  InitBoundNor;  ///<Initial normal of particle [Count].
  tdouble3* DebugInitPos;  ///<Initial position kept for debug CSV [Count].

  //-Particle data accoring to beam element (constant during the simulation). 
  unsigned* PartNodNum;    ///<Id of node in beam [Count].
  tfloat3*  PartNodPos;    ///<Particle positon in beam [Count].
  tfloat3*  PartNodNor;    ///<Normal of particle in beam [Count].
  tfloat3*  PartRelPos;    ///<Relative position of each particle accroding to the axis [Count].
#ifdef _WITHGPU
  unsigned* PartNodNumg;   ///<Id of node in beam [Count].
  float3*   PartNodPosg;   ///<Particle positon in beam [Count].
  float3*   PartNodNorg;   ///<Normal of particle in beam [Count].
#endif // _WITHGPU

  //-Auxiliary memory for nodes. 
  tdouble3* NodVec1;       ///<Space vectors of nodes [NodeCount].
  tdouble3* NodVec2;       ///<Space vectors of nodes [NodeCount].
  tdouble3* NodInitPos;    ///<Initial node position [NodeCount].
  tdouble3* NodInitVec1;   ///<Initial section vector 1 of nodes [NodeCount].
  tdouble3* NodInitVec2;   ///<Initial section vector 2 of nodes [NodeCount].
  tdouble4* NodInitRot;    ///<Initial Chrono node rotations [NodeCount].
  tdouble3* SegTan0;       ///<Precomputed tangent at the first node of each segment [NodeCount-1].
  tdouble3* SegTan1;       ///<Precomputed tangent at the second node of each segment [NodeCount-1].
  double*   SegFrameLen;   ///<Precomputed segment length for Hermite reconstruction [NodeCount-1].

#ifdef _WITHGPU
  //-Auxiliary CPU memory to GPU transfer. 
  tdouble2* CpyPosxy;      ///<New position x,y [Count].
  double*   CpyPosz;       ///<New position z [Count].
  tfloat3*  CpyBoundNor;   ///<New normal [Count].
  double2*  CpyPosxyg;     ///<New position x,y [Count].
  double*   CpyPoszg;      ///<New position z [Count].
  float3*   CpyBoundNorg;  ///<New normal [Count].
  double3*  NodPosg;       ///<Current node positions on GPU [NodeCount].
  double3*  NodVec1g;      ///<Current node section vector 1 on GPU [NodeCount].
  double3*  NodVec2g;      ///<Current node section vector 2 on GPU [NodeCount].
  double3*  SegTan0g;      ///<Current first segment tangent on GPU [NodeCount-1].
  double3*  SegTan1g;      ///<Current second segment tangent on GPU [NodeCount-1].
  double*   SegFrameLeng;  ///<Current segment length on GPU [NodeCount-1].
  tdouble3* SphForce;      ///<Reusable CPU buffer for SPH forces/loads [SphForceCount].
  double3*  SphForceg;     ///<Reusable GPU buffer for SPH forces/loads [SphForceCount].
  unsigned  SphForceCount; ///<Allocated size of SphForce and SphForceg.
#endif // _WITHGPU

  //-Arrays for particles
  unsigned* Idp;            ///<Identifier of particle of the current body [Count].
  //-Arrays for blocks
  tdouble3* BlockPos;       ///<Positions of each block [m] [BlockCount]. | Posiciones de cada bloque [m] [BlockCount].
  unsigned* Blockp;         ///<Block asignation of each particle. [Count] | Bloque asignado a cada particula.
  //-Arrays for mooring points
  word MooringPtCount;      ///<Number of force points in MooringPtNode. | Numero de puntos de fuerza en MooringPtNode.
  unsigned* MooringPtNode;  ///<Nearest FEA node for each mooring force point [MooringPtCount]. | Nodo FEA mas cercano para cada punto de amarre [MooringPtCount].
  tdouble3* MooringPtOffset;///<Initial offset from mooring point to assigned FEA node [MooringPtCount]. | Desfase inicial del punto de amarre respecto al nodo FEA asignado [MooringPtCount].
  
  void Reset();
  void FreeMemory();
  void AllocateParticleArray(bool usenormals);
  void AllocateBlockArray();
  void FreeMooringForcePoints();
#ifdef _WITHGPU
  void FreeGpuForceBuffer();
#endif
  void ReadXml(const JXml* sxml,TiXmlElement* lis);
  void ConfigChronoLib();
  void ConfigBlocks();

  unsigned GetBlockByPos (const tdouble3 pos)const;

  void ReadExtForcesFile(double timestep);
  void ReadExtLoadsFile (double timestep);

  void ComputeSphCpu(const tfloat3* acec,const unsigned* ridpmot);
  void ApplyForcesLoads(tdouble3* values,unsigned vcount,const tdouble3* nodpos);
  void ComputeExtForceMoorings(JDsFtForcePoints* ftpoints);

  void SaveCsv(double dt,unsigned nstep,double timestep)const;
  void SaveDebugCompareCsv(double dt,unsigned nstep,double timestep,const tdouble3* pos=NULL,bool posbycid=false)const;
  void SaveDebugCsv(const double dt,const unsigned nstep
    ,const double timestep,const unsigned* idpc
    ,const tfloat4* velrho,const typecode* codec,const tfloat3* acec=NULL)const;
 
  void SetSaveData(const StSaveData& s); 
  void SaveVtkBeam(std::string fname,int fnum=-1)const;
  void SaveVtkNodeForces(unsigned part)const;
  void SaveVtkBlock()const;
  void SaveVtkNodes(unsigned part)const;


#ifdef _WITHGPU
  void ComputeSphGpu(const float3* aceg,const unsigned* ridpmotg);
#endif

public:
  JChronoObjectFea(const JXml* sxml,TiXmlElement* lis,word mkbound
    ,bool cpu,bool simulate2d,double dp,unsigned casenfixed
    ,tfloat3 g,bool savecsv,bool savevtknodes,bool savevtkgeometry,const StSaveData& s
    ,std::string path,bool usechrono=true,bool userot=true,bool debug=false);
  ~JChronoObjectFea();

  word        GetMkBound()   const{ return(Mkbound);} ///<Returns the Mkbound value. | Devuelve el valor de Mkbound
  std::string GetMkBoundTxt()const{ return(Mkbtxt); } ///<Returns the Mkbound value as a text. | Devuelve el valor de Mkbound como texto.
  unsigned    GetFtIdx()     const{ return(FtIdx); }  ///<Returns the index of the floating body in the  global array of StFloatingData. | Devuelve el indce del flotante in el array global de StFloatingData.
  
  void ConfigDomain(const JSphMkBlock* mkblock,const unsigned np,const unsigned* idp
    ,const typecode* code,const tdouble3* pos,const tfloat3* boundnor);

  void Init(DSPHChronoLib* chronolib,const double timemax
    ,const JSphMk* mkinfo,const StFloatingData ftobj
    ,const unsigned ftidx,const unsigned casnpb);
 
  unsigned GetNodeByPos(const tdouble3 pos) const;

  void SavePart(unsigned part)const;

  void VisuConfig()const;
    
  void ComputeForcesCpu(const tfloat3* acec,const unsigned* ftridp
    ,JDsFtForcePoints* ftpoints,const double timestep);

  void ConfigMooringForcePoints(JDsFtForcePoints* ftpoints);
  void SyncMooringForcePoints(JDsFtForcePoints* ftpoints);

  void RunMotionCpu(double dt,const JSphCpu* sphcpu,const unsigned* ftridp,const unsigned* idp
    ,tdouble3* pos,unsigned* dcell,tfloat4* velrho,typecode* code,tfloat3* boundnor
    ,unsigned nstep,double timestep);
#ifdef _WITHGPU

  void ComputeForcesGpu(const float3* aceg,const unsigned* ftridp
    ,JDsFtForcePoints* ftpoints,const double timestep);

  void RunMotionGpu(bool periactive,double dt,const unsigned* ftridp,const unsigned* idp,double2* posxy
    ,double* posz,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor
    ,unsigned nstep,double timestep);
#endif

  void GetStress(const unsigned np,const unsigned* idp,const tdouble3* pos,double* stress);

};
#endif //DISABLE_CHRONO
#endif //!_JChronoObjectsFea_
//<vs_chronofea_end>
