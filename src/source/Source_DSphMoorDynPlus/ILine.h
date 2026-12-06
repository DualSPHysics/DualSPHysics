/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by I. Martinez-Estevez

Ivan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)
Matt Hall (github.com/mattEhall)

This file is part of MoorDynPlus. MoorDynPlus is free software: you can
redistribute it and/or modify it under the terms of the GNU General Public
License as published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

Linking the MoorDynPlus library statically or dynamically with other modules is
making a combined work based on this library. Thus, the terms and conditions
of the GNU General Public License cover the whole combination. As a special
exception, the copyright holders of MoorDynPlus give you permission to dynamically
link this library with the program DualSPHysics to produce a combined model
featuring the capabilities of both DualSPHysics and MoorDynPlus. This exception
is strictly limited to linking between the compiled MoorDynPlus library and
DualSPHysics. It does not extend to other programs or the use of the MoorDynPlus
source code beyond the stipulations of the GPL. When the exception is used,
this paragraph must be included in the copyright notice.

MoorDynPlus is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.

You should have received a copy of the GNU General Public License along with
MoorDynPlus. If not, see <http://www.gnu.org/licenses/>.
===================================================================================*/

/// \file ILine.h \brief Defines the class \ref ILine.

#ifndef _Line_
#define _Line_

#include "Misc.h"
#include "TypesMoorDynPlus.h"

//-Tools from DualSPHysics
#include "JXml.h"
#include "JObject.h"
#include "JLog2.h"

//-Standard library
#include <limits.h>
#include <float.h>

class IBody;
class IConnection;
class IEnvironment;
class JLinearValue;
class IOutputNode;
class IQSlines;
class IWaves;

//********************************************************************************
/// Class ILineBase
//********************************************************************************
class ILineBase : protected JObject
{
private:
  void Reset(); /// Restores the attributes of the class
  void ReadXml(JXml* sxml,TiXmlElement* lis,const std::string& place); ///Reads the input file
 
protected:
  void ReadLineProps(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineStiffness(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineDiameter(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineMassDenInAir(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineDepth(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineDamping(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineCan(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineCat(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineCdn(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineCdt(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineBreakTension(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineBending(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineContact(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineLength(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);
  void ReadLineSegments(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL
    ,const unsigned lineid=UINT_MAX);
  void ReadLineOutputFlags(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef=NULL);

public:
  double E;            ///<Stiffness (Young's modulus) [N/m^2]
  double A;            ///<Area of ILine [m^2]
  double Ea;           ///<Stiffness of the line; product of elasticity modulus and cross-sectional area [N]
  double D;            ///<Diameter of ILine
  double Can;          ///<Default=1.0
  double Cat;          ///<Default=0.0
  double Cdn;          ///<Default=1.6
  double Cdt;          ///<Default=0.05
  double MassDenInAir; ///<Linear weight in air
  double Depth;        ///<Water depth
  double C;            ///<The line internal damping (Ns)
  double BkTension;    ///<Maximum value of tension allowed
  unsigned BreakNodeFirst; ///<First node considered for break tension.
  unsigned BreakNodeLast;  ///<Last node considered for break tension.
  bool UseBending;     ///<Enables bending forces.
  double BendStiff; ///<Bending stiffness coefficient.
  bool UseContact;     ///<Enables bottom contact forces.
  unsigned N;          ///<Number of line segments
  double UnstrLen;     ///<Length of line
  double Pretension;    ///<Initial target tension used to compute unstretched length [N]

  std::string Channels;///<Node output properties

  JLinearValue* EaTime;        ///<Variable EA along time.
  JLinearValue* ETime;         ///<Variable E along time.
  JLinearValue* CTime;         ///<Variable line damping along time.
  JLinearValue* CdnTime;       ///<Variable normal drag coefficient along time.
  JLinearValue* CdtTime;       ///<Variable tangential drag coefficient along time.
  JLinearValue* BendStiffTime; ///<Variable bending stiffness along time.
  JLinearValue* BkTensionTime; ///<Variable break tension along time.

  ILineBase();
  virtual ~ILineBase();

  void LoadXml(JXml* sxml,const std::string& place);
  static std::string GetXmlFormat();
  static std::string GetXmlFormatVariableValues();
  void CheckChannels(JXml* sxml,TiXmlElement*  elel);
};

//********************************************************************************
/// Class ILine
//********************************************************************************
class ILine : protected ILineBase
{
  friend class IOutputNode; ///<IOutputNode needs to access the private attributes of ILine to write the output files

  // here is the numbering scheme (N segments per line):
  // [connect (node 0)]  --- segment 0 --- [ node 1 ] --- seg 1 --- [node2] --- ... --- seg n-2 --- [node n-1] --- seg n-1 ---  [connect (node N)]
private:
  double DtOut;        ///<Time step for write
  bool SvOutputLine;     ///<Indticates if this line will be stored in the csv file. default=true
  bool SvOutputNode;     ///<Indticates if the nodes of this line will be stored in the csv files. default=true
  std::string DirOut;

  bool Disabled;       ///<Indicates if the line was broken
  bool Broken;         ///<Indicates if the line reached the break tension.
  unsigned BrokenNode; ///<Node where break tension was reached.
  unsigned BrokenSeg; ///<Segment disconnected after break tension was reached.
  bool WarnedICBreak;  ///<Indicates if break tension was reported during IC generation.
  double DragScale;     ///<Scale factor applied to drag coefficients during IC generation.
  bool CIsDampingRatio; ///<True when the current line damping was defined as a damping ratio.
  double CDampingRatio; ///<Original damping ratio used to recompute damping when stiffness varies.
  bool ConnectFlag;    ///<Indicates if the line has a connect connection
  bool FairFlag;       ///<Indicates if the line has a fair connection

  JLog2* Log;
  IQSlines* Qslines;
  IWaves* Waves;

  double Depth;          ///<Depth of the water (m).
  double Zmin;           ///<Gets the minimum position at z for contacts with ground
  std::string FileName; ///<Pointer to file output name
  IEnvironment* Env;      ///<Pointer to environmental settings
  unsigned* BodyId;      ///<Id of body and Floating object (used when there is a coupling with external software)

  std::vector<tdouble3> R;  ///<Node positions [i][x/y/z] [count: N+1]
  std::vector<tdouble3> Rd; ///<Node velocities [i][x/y/z] [count: N+1]
  std::vector<tdouble3> Q;  ///<Unit tangent vectors for each segment [count: N+1]

  std::vector<IConnection*> Connections; ///<Array of Connections
  IConnection* StartNode; ///<Start node connection (node 0).
  IConnection* EndNode;   ///<End node connection (node N).

  unsigned Idl;             ///<ILine "number" id
  unsigned ConnectionCount; ///<Total number of IConnection objects
  unsigned FairCount;       ///<Number of fairlead connections
  unsigned AnchCount;       ///<Number of anchor connections
  unsigned ConnCount;       ///<Number of "connect" connections
  unsigned StartIndex;      ///<Start index for each node for States array
  bool UseWaves;            ///<Flag indicating whether wave kinematics will be considered for this line

  double TimeStep; ///<Simulation time
  double T0;       ///<Simulation time current integration was started at (used for BC function)

  // forces
  std::vector<tdouble3> T;  ///< Line tension [count: N]
  std::vector<tdouble3> Td; ///< Line internal damping force [count: N]
  //std::vector<double> Tmag; ///<Segment tension magnitude [count: N]
  std::vector<tdouble3> W;  ///<Node weight [count: N+1]

  std::vector<tdouble3> Dp; ///<Node drag (transverse) [count: N+1]
  std::vector<tdouble3> Dq; ///<Node drag (axial) [count: N+1]
  std::vector<tdouble3> Ap; ///<Node added mass forcing (transverse) [count: N+1]
  std::vector<tdouble3> Aq; ///<Node added mass forcing (axial) [count: N+1]
  std::vector<tdouble3> B;  ///<Node bottom contact force [count: N+1]
  std::vector<tdouble3> Bm; ///<Node bending force [count: N+1]

  std::vector<tdouble3> Fnet; ///<total force on node [count: N+1]

  std::vector<tdouble3> Fvel;  ///<Fluid velocities [count: N+1]

  std::vector<tmatrix3d> S; ///<Inverse mass matrices (3x3) for each node [count: N+1]
  std::vector<tmatrix3d> M; ///<Node mass+added mass matrix [count: N+1]

  std::vector<double> F;    ///<VOF scalar for each segment (1=fully submerged,0=out of water) [count: N+1]
  std::vector<double> L;    ///< ILine unstretched segment lengths [count: N]
  std::vector<double> Lstr; ///<Stretched lengths (m)  [count: N]
  std::vector<double> Ldstr;///<Rate of stretch (m/s) [count: N]

  double Rho;    ///<line density
  double ReFac;  ///<
  std::vector<double> V; ///<ILine segment volume

  //-set up output arrays,at each node i:
  std::vector<tdouble3> U;  ///<Wave velocities [count: N+1]
  std::vector<tdouble3> Ud; ///<Wave accelerations [count: N+1]
  std::vector<double> Zeta; ///<Free surface elevation [count: N+1]

  //-file stuff
  //-new additions for handling waves in-object and precalculating them  (not necessarily used right now)
  int WaveMod;   ///<
  int WaveStMod; ///<
  double Hs;     ///<
  double Tp;     ///<
  double Gamma;  ///<
  float Beta;    ///<Wave heading

  int Nw;               ///<Number of wave frequency components considered    //OK AS INT???
  std::vector<float> w; ///<
  std::vector<float> k; ///<
  float Dw;             ///<FAST's dw (really small typically)

  std::vector<misc::floatC> ZetaC0;           ///<Fourier transform of wave elevation at origin
  std::vector<misc::floatC> ZetaC;            ///<Fourier transform of wave elevation
  std::vector<std::vector<misc::floatC>> UC;  ///<Fourier transform of wave velocities
  std::vector<std::vector<misc::floatC>> UdC; ///<Fourier transform of wave accelerations

  std::vector<misc::doubleC> WGNC;///<
  std::vector<double> WaveS2Sdd;  ///<
  misc::doubleC WGNC_Fact;        ///<This factor is needed by the discrete time inverse Fourier transform to ensure that the time series WGN process has unit variance // sqrt( PI/(dw*WaveDT) );
  double S2Sd_Fact;               ///<This factor is also needed by the discrete time inverse Fourier transform // 1.0/WaveDT;
  double* Ucurrent;               ///<Constant uniform current to add (three components)

  // new additions for precalculating wave quantities
  std::vector<std::vector<double>> zetaTS;             ///<Time series of wave elevations above each node
  std::vector<std::vector<double>> FTS;                ///<
  std::vector<std::vector< std::vector<double>> > UTS; ///<
  std::vector<std::vector< std::vector<double>> > UdTS;///<
  int Nt;          ///<Number of wave time steps
  double WaveDT;   ///<Wave time step size (s)
  int Ts0;         ///<Time step index used for interpolating wave kinematics time series data (put here so it's persistent)
  std::vector<double> tTS; ///<Time step vector

  void Reset();
  void ReadXml(JXml* sxml,const std::string& place,TiXmlElement* eleL
    ,const unsigned lineid,std::vector<IConnection*> connects,ILineBase* linedef=NULL);
  void AllocateMemoryVectors();
  void CalculateMassMatrix(bool calculateInverse=true);
  void CheckInputParameters();
  void CheckDtMRelationship();
  void ApplyPretensionLength();
  void ConfigLine(std::vector<IConnection*> connections);
  void CopyFrom(const ILineBase* linedef);
  void ApplyVariableLineValues(double time);
  double CalculateVOFSeg(double n1z,double n2z,double hswl)const;
  void ComputeBendingForces();

  IConnection* SearchConnect(const unsigned ref,std::vector<IConnection*> connects);

public:
  ILine(JLog2* log);
  virtual ~ILine();

  void LoadXml(JXml* sxml,const std::string& place,TiXmlElement* eleL
    ,const unsigned num_tag,std::vector<IConnection*> connects,ILineBase* linedef=NULL);
  static std::string GetXmlFormat();
  double EstimateDtM(double time);
  void Setup(std::string& dir,IEnvironment* env_in,IWaves* waves_in,IBody* body=NULL);
  void SetupWaves(double* Ucurrent_in,float dt_in);
  void Initialize(double* X);

  tdouble3 GetNodePos       (unsigned n)const;
  tdouble3 GetNodeVel       (unsigned n)const;
  tdouble3 GetNodeForce     (unsigned n)const;
  tdouble3 GetNodeBendingForce(unsigned n)const;
  double   GetNodeTen       (unsigned n)const;
  double   GetNodeStrain    (unsigned n)const;
  double   GetTensionOutput (unsigned n)const;
  tdouble3 GetPositionOutput(unsigned n)const;
  tdouble3 GetVelocityOutput(unsigned n)const;
  tdouble3 GetForceOutput   (unsigned n)const;
  tdouble3 GetNodeFluidVel  (unsigned n)const;
  unsigned GetNConns        (unsigned ref)const;

  std::vector<IConnection*> GetConnections(const TpConnection type)const;
  std::vector<IConnection*> GetFairs(unsigned ref)const;

  std::vector<IConnection*> GetConnConnects()const;
  std::vector<IConnection*> GetConnConnects(unsigned ref)const;

  void ScaleDrag(double scaler);
  void DoRHS(const double* X,double* Xd,double time,double dt,bool icgen=false
    ,bool checkBreakTension=true,bool updateDerivatives=true);
  void GetFASTtens(float* FairHTen,float* FairVTen,float* AnchHTen,float* AnchVTen);
  void GetAnchStuff(tdouble3 & fnet,tmatrix3d& mass);
  void GetFairStuff(tdouble3 & fnet,tmatrix3d& mass);
  void BreakLine(unsigned node=UINT_MAX);
  void CheckTension(bool icgen=false);
  double GetMaxTension(unsigned& maxnode)const;
  void ConfigDepth(const IEnvironment* env, const IBody* b);
  void VisuConfig()const;
  void VisuIniTen()const;

  IConnection* GetStartNode()const {return StartNode;} ///<Returns start node connection
  IConnection* GetEndNode()const   {return EndNode;}   ///<Returns end node connection
  IConnection* GetAnchConnect()const  {return StartNode;} ///<Compatibility: returns start connect
  IConnection* GetFairConnect()const  {return EndNode;}   ///<Compatibility: returns end connect

  double   GetRho()const                 { return Rho;             } ///<Returns the density
  unsigned GetNConnections()const        { return ConnectionCount; } ///<Returns the number of connections
  unsigned GetNFairs()const              { return FairCount;       } ///<Returns the number of Fairleads
  unsigned GetNAnchs()const              { return AnchCount;       } ///<Returns the number of Anchors
  unsigned GetNConns()const              { return ConnCount;       } ///<Returns the number of Connects
  unsigned GetId()const                  { return Idl;             } ///<Returns the number of ILine
  unsigned GetN()const                   { return N;               } ///<Returns N (number of segments)
  unsigned GetIndex()const               { return StartIndex;      } ///<Returns the Start Index
  double   GetLength()const              { return UnstrLen;        } ///<Returns the length
  bool     GetDisabled()const            { return Disabled;        } ///<Returns the break tension value
  bool     GetBroken()const              { return Broken;          } ///<Returns true when a segment is broken
  unsigned GetBrokenNode()const          { return BrokenNode;      } ///<Returns the broken node.
  unsigned GetBrokenSeg()const           { return BrokenSeg;       } ///<Returns the broken segment.
  double   GetBreakTension()const        { return BkTension;       } ///<Returns true if the line is broken,else returns false
  bool     GetUseConnect()const          { return ConnectFlag;     } ///<Returns true if this line has a connect connection
  bool     GetUseFair()const             { return FairFlag;        } ///<Returns true if this line has a fair connection
  bool     GetUseOutputLine()const       { return SvOutputLine;    } ///<Returns true if will store data of this line
  bool     GetUseOutputNode()const       { return SvOutputNode;    } ///<Returns true if node output will be stored
  double   GetM(const unsigned seg)const { return M[seg].a11;      } ///<Returns the Mass of one segment
  double   GetV(const unsigned seg)const { return V[seg];          } ///<Returns the Volumn of one segment
  bool     IsSegmentBroken(const unsigned seg)const { return Broken && seg==BrokenSeg; } ///<Returns true when segment is broken

  std::vector<tdouble3> GetNodePos()     const{ return R;             } ///<Returns node positions
  std::vector<tdouble3> GetNodeVel()     const{ return Rd;            } ///<Returns node velocities
  std::vector<tdouble3> GetNodeForce()   const{ return Fnet;          } ///<Returns node forces
  std::vector<tdouble3> GetNodeBendingForce()const{ return Bm;         } ///<Returns node bending forces
  std::vector<tdouble3> GetNodeFluidVel()const{ return Fvel;          } ///<Returns node forces

  void SetNodeFluidVel(unsigned n,tdouble3 vel); ///<Sets node velocities
  void SetNodeFluidVel(std::vector<tdouble3> vvel); ///<Sets node velocities


  void SetIndex(const unsigned index){ StartIndex=index; } ///<Stores the new Index
  void SetDisabled(const bool b)     { Disabled=b;       } ///<Stores the new value for Disabled variable
  void SetRestartState(bool disabled,bool broken,unsigned brokennode,unsigned brokenseg,double timestep);
  void SetDtOut(const double d)      { DtOut=d;          } ///<Stores the new value for time step to write node properties
  void SetTime(double time)          { TimeStep=time;    } /// Function to reset time after IC generation

  std::vector<IConnection*> GetConnections()const{return Connections;} ///<Returns the array of Connections

  void VisuProperties(unsigned ini=0,unsigned end=UINT_MAX)const;
};

#endif


