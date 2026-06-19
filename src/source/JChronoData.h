/*
 <DSPHCHRONOLIB> Copyright (c) 2026 by I. Martinez Estevez et al. (see https://doi.org/10.1016/j.cpc.2022.108581). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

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
//:# - Clase creada para almacenar la configuracion de los distintos cuerpos y
//:#   sus uniones para usar con Chrono. (05-05-2016).
//:# - Nuevo enumerado para elegir el tipo de Solver (23-12-2019).
//:# - Funciones para incorporar los parametros Young's Modulus y Poisson Ration
//:#   a los objetos de Chrono (16-01-2020).
//:# - Nuevo objeto link_pulley (24-02-2020).
//:# - Nuevo objeto link_coulombdamping (27-02-2020).
//:# - Nuevos objetos para simular Finite Element Analysis (FEA) en Chrono 
//:#   [JChBodyFea,JChCable,JChBeamANCF,JChBeamEuler,JChBeamIGA] (24-04-2020).
//:# - Modificacion del tipo de array que contienen informacion de los nodos
//:#   de JChBodyFea (14-05-2020).
//:# - Se incorporta un array con los deplazamientos de los nodos para objetos 
//:#   FEA. (15-05-2020).
//:# - Se modifica el tipo de datos del array Forces de JChBodyFea (11-06-2020).
//:# - Se crea una structura StPoints para la gestion de los extremos de
//:#   los objetos JChBodyFea (15-07-2020).
//:# - Se incorpora la posibilidad de establecer extremos fijos para los
//:#   objetos JChBodyFea (15-07-2020).
//:# - Permite la simulacion de ChLinks con coeficientes variables de stiffness 
//:#   y damping (04-10-2020).
//:# - Variable density para objetos JChBodyFea (09-10-2020).
//:# - Se utilizan los parametros DVI y DEM para la definicion de superficies
//:#   en objetos JChBodyFea (09-10-2020).
//:# - Variable booleana UseCollision para habilitar/deshabilitar colisiones 
//:#   en Chrono (13-10-2020).
//:# - Se renombra las variables Positions y Forces por Pos y Force respectivamente 
//:#   en los objetos JChBodyFea (13-10-2020).
//:# - Variable Torque para aplicar fuerzas de torsion en los nodos de los
//:#   objetos JChBodyFea (13-10-2020).
//:# - Variable ImposedFric para indicar que se usara el valor de Kfric
//:#   de un objeto en la colision entre dos objetos (30-10-2020).
//:# - Enumerado TpCollisionFea en objetos JChronoFEA para indicar el modo
//:#   de colision en objetos deformables (06-11-2020).
//:# - Nueva clase para administrar links tipo JChLinkPointFrame 
//:#   para conectar FEA nodos a objetos rigidos (09-11-2020).
//:# - Funcion ResetForces() para restablecer a 0 las fuerzas del array de los
//:#   objetos FEA (06-12-2020).
//:# - Se incorpora un vector de coeficientes de fuerzas para escalar las fuerzas
//:#   para cada objeto (10-03-2021).
//:#############################################################################

/// \file JChronoData.h \brief Declares the class \ref JChronoData.

#ifndef _JChronoData_
#define _JChronoData_

#include "TypesDef.h"
#include "RunExceptionDef.h"
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <cstdlib>
#include <cmath>
#include <climits>
#include <cfloat>

class JChBody;
class JChLink;

//##############################################################################
//# JChBase
//##############################################################################
/// \brief Defines objects with methods that throw exceptions.
class JChBase
{
protected:
  std::string ClassName;  ///<Name of the class.
  void RunExceptioon(const std::string &srcfile,int srcline
    ,const std::string &classname,const std::string &method
    ,const std::string &msg,const std::string &file="")const;
public:
  JChBase() : ClassName("JChBase"){} ///<Constructor of objects.
};

//##############################################################################
//# JChValues
//##############################################################################
/// \brief Manages the info stored in values section.
class JChValues : protected JChBase
{
public:
  ///<Types of value.
  typedef enum{ TP_Text,TP_Int,TP_Uint,TP_Double,TP_Int3,TP_Uint3,TP_Double3 }TpValue;

  ///Structure that describes the information of a value.
  typedef struct{
    std::string name;
    TpValue type;
    std::string vtext;
    union{
      int vint;
      unsigned vuint;
      double vdouble;
      tint3 vint3;
      tuint3 vuint3;
      tfloat3 vfloat3;
      tdouble3 vdouble3;   ///<The largest element to set zero.
    };
  }StValue;

  static std::string TypeToStr(TpValue type);

private:
  std::vector<StValue> LisValue;

  StValue GetValueVoid(TpValue type=TP_Int,const std::string name="")const;
  void AddValue(const StValue &va);
  unsigned CheckValueType(const std::string &name,TpValue type,bool optional)const;

public:
  JChValues();
  ~JChValues();
  void Reset();

  unsigned GetCount()const{ return(unsigned(LisValue.size())); }
  unsigned IndexByName(const std::string &name)const;

  void AddValueStr    (const std::string &name,std::string v);
  void AddValueInt    (const std::string &name,int         v);
  void AddValueUint   (const std::string &name,unsigned    v);
  void AddValueDouble (const std::string &name,double      v);
  void AddValueInt3   (const std::string &name,tint3       v);
  void AddValueUint3  (const std::string &name,tuint3      v);
  void AddValueDouble3(const std::string &name,tdouble3    v);

  bool ExistsValue(const std::string &name)const;
  bool ExistsValue(const std::string &name,TpValue type)const;

  std::string GetValueStr    (const std::string &name,bool optional=false,std::string v=""         )const;
  int         GetValueInt    (const std::string &name,bool optional=false,int         v=0          )const;
  unsigned    GetValueUint   (const std::string &name,bool optional=false,unsigned    v=0          )const;
  double      GetValueDouble (const std::string &name,bool optional=false,double      v=0          )const;
  tint3       GetValueInt3   (const std::string &name,bool optional=false,tint3       v=TInt3(0)   )const;
  tuint3      GetValueUint3  (const std::string &name,bool optional=false,tuint3      v=TUint3(0)  )const;
  tdouble3    GetValueDouble3(const std::string &name,bool optional=false,tdouble3    v=TDouble3(0))const;

  const StValue* GetValue(unsigned ipos)const;

};

//##############################################################################
//# JChObject
//##############################################################################
/// \brief Defines objects with methods that throw exceptions.
class JChObject : protected JChBase
{
protected:
  JChValues Values;

public:
  JChObject(){ ClassName="JChBase"; } ///<Constructor of objects.

  JChValues* GetValuesPtr()const{ return((JChValues*)&Values); }

  bool ExistsValue(const std::string &name)const{ return(Values.ExistsValue(name)); }
  bool ExistsValue(const std::string &name,JChValues::TpValue type)const{ return(Values.ExistsValue(name,type)); }

  std::string GetValueStr    (const std::string &name,bool optional=false,std::string v=""         )const{ return(GetValueStr    (name,optional,v)); }
  int         GetValueInt    (const std::string &name,bool optional=false,int         v=0          )const{ return(GetValueInt    (name,optional,v)); }
  unsigned    GetValueUint   (const std::string &name,bool optional=false,unsigned    v=0          )const{ return(GetValueUint   (name,optional,v)); }
  double      GetValueDouble (const std::string &name,bool optional=false,double      v=0          )const{ return(GetValueDouble (name,optional,v)); }
  tint3       GetValueInt3   (const std::string &name,bool optional=false,tint3       v=TInt3(0)   )const{ return(GetValueInt3   (name,optional,v)); }
  tuint3      GetValueUint3  (const std::string &name,bool optional=false,tuint3      v=TUint3(0)  )const{ return(GetValueUint3  (name,optional,v)); }
  tdouble3    GetValueDouble3(const std::string &name,bool optional=false,tdouble3    v=TDouble3(0))const{ return(GetValueDouble3(name,optional,v)); }
};


//##############################################################################
//# JChBody
//##############################################################################
/// \brief Manages the info of each body.
class JChBody : public JChObject
{
public:
  ///<Types of body.
  typedef enum{ BD_Floating,BD_Moving,BD_Fixed }TpBody;
  typedef enum{ NorNull,NorOriginal,NorInvert,NorTwoFace }TpModelNormal;

  static std::string TypeToStr(TpBody type);
  static std::string NormalToStr(TpModelNormal tnor);

private:
  std::vector<JChLink*> LinkRefs;

protected:
  bool UseFea;
  double Mass;
  tdouble3 Center;
  tmatrix3d Inertia;
  bool MotionFree;
  tint3 TranslationFree;
  tint3 RotationFree;
  tfloat3 LinearVelini;
  tfloat3 AngularVelini;
  std::string ModelFile;
  TpModelNormal ModelNormal;
  tfloat3 ScaleForce; ///<Scale the forces of each object in all directions.
  bool VarScaleForce; ///<Indicates if it is using a variable scaling forces along time.

  //-Parameters for collisions.
  bool ImposeFric; ///< Indicates that its Sfric and Kfric coefficients will be used in collisions between two bodies.
  float Kfric; ///< Kinetic friction coefficient
  float Sfric; ///< Static friction coefficient
  float Restitu; ///< Restitution coefficient
  //-Extra parameters for collisions using Smooth Contacts.
  float Young; ///< Young modulus
  float Poisson; ///< Poisson ratio

  void CopyFrom(const JChBody &src);

public:
  const unsigned Idb;
  const std::string IdName;
  const TpBody Type;
  const word MkBound;
  JChBody(unsigned idb,std::string idname,TpBody type,word mkbound);
  virtual ~JChBody();
  virtual void Reset();

  void ResetRefs(){ LinkRefs.clear(); }
  void AddLinkRef(const JChLink* link);
  unsigned GetLinkRefCount()const{ return(unsigned(LinkRefs.size())); };
  const JChLink* GetLinkRef(unsigned ipos)const;

  double      GetMass()       const{ return(Mass);        } 
  tdouble3    GetCenter()     const{ return(Center);      } 
  tmatrix3d   GetInertia()    const{ return(Inertia);     } 

  bool        GetMotionFree()     const{ return(MotionFree);      }
  tint3       GetTranslationFree()const{ return(TranslationFree); }
  tint3       GetRotationFree()   const{ return(RotationFree);    }

  tfloat3     GetLinearVelini()   const{ return(LinearVelini);    }
  tfloat3     GetAngularVelini()  const{ return(AngularVelini);   }

  std::string   GetModelFile()   const{ return(ModelFile);  }
  TpModelNormal GetModelNormal() const{ return(ModelNormal); }
  float         GetYoung()       const{ return(Young);       }
  float         GetPoisson()     const{ return(Poisson);     }
  float         GetKfric()       const{ return(Kfric);       }
  float         GetSfric()       const{ return(Sfric);       }
  float         GetRestitu()     const{ return(Restitu);     }
  bool          GetUseFea()      const{ return(UseFea);      } 

  bool          GetImposeFric()  const{ return(ImposeFric);  } 
  void          SetImposeFric(const bool i)  { ImposeFric=i; } 

  void SetModel(const std::string &file,TpModelNormal normal){ ModelFile=file; ModelNormal=normal; }
  void SetUseFea(const bool u){ UseFea=u; } 
  void SetCollisionData(float kfric,float sfric,float restitu,float young,float poisson);
  
  void SetVelIni(tfloat3 linvelini,tfloat3 angvelini);
  
  void SetUseVarScaleForce(bool s){VarScaleForce=s;}
  bool GetUseVarScaleForce()const{return(VarScaleForce); }
  
  void    SetScaleForce(tfloat3 s){        ScaleForce=s;}
  tfloat3 GetScaleForce()    const{ return(ScaleForce); }
};

//##############################################################################
//# JChBodyFloating
//##############################################################################
/// \brief Manages the info of a floating body.
class JChBodyFloating : public JChBody
{
protected:
  bool InputData;
  tfloat3 InputFace;
  tfloat3 InputFomegaAce;
  tfloat3 InputLinearVel;
  tfloat3 InputAngularVel;

  tdouble3 OutputCenter;
  tfloat3 OutputVel;
  tfloat3 OutputOmega;

public:
  JChBodyFloating(unsigned idb,std::string idname,word mkbound);
  JChBodyFloating(const JChBodyFloating &src);
  void Reset();
  void SetFloatingData(double mass,tdouble3 center,tmatrix3d inertia
    ,tint3 translationfree,tint3 rotationfree,tfloat3 linvelini,tfloat3 angvelini);

  void ResetInputData(){ InputData=false; }
  void SetInputData(const tfloat3 &face,const tfloat3 &fomegaace)  { InputData=true; InputFace=face; InputFomegaAce=fomegaace; }
  void SetInputDataVel(const tfloat3 &vlin,const tfloat3 &vang)    { InputLinearVel=vlin; InputAngularVel=vang; }
  void SetOutputData(const tdouble3 &center,const tfloat3 &vel,const tfloat3 &omega){ OutputCenter=center; OutputVel=vel; OutputOmega=omega; }

  bool     GetInputData()        const{ return(InputData);        }
  tfloat3  GetInputFace()        const{ return(InputFace);        }
  tfloat3  GetInputFomegaAce()   const{ return(InputFomegaAce);   }
  tfloat3  GetInputLinearVel()   const{ return(InputLinearVel);   }
  tfloat3  GetInputAngularVel()  const{ return(InputAngularVel);  }
  tdouble3 GetOutputCenter()     const{ return(OutputCenter);     }
  tfloat3  GetOutputVel()        const{ return(OutputVel);        }
  tfloat3  GetOutputOmega()      const{ return(OutputOmega);      }
};

//##############################################################################
//# JChBodyMoving
//##############################################################################
/// \brief Manages the info of a moving body.
class JChBodyMoving : public JChBody
{
public:
  typedef enum{ MV_None,MV_Simple,MV_Matrix }TpMotion;

protected:
  TpMotion MotionType;    ///<Type of motion: linear or rotational.
  tdouble3 MotionSimple;  ///<Linear displacement during dt.
  tmatrix4d MotionMatrix; ///<Transformation matrix for displacement during dt.
  double MotionDt;        ///<Stores the total dt even a predictor-corrector is used.

public:
  JChBodyMoving(unsigned idb,std::string idname,word mkbound,double mass);
  JChBodyMoving(const JChBodyMoving &src);
  void Reset();
  void SetInitialCenter(const tdouble3  &center){ Center=center; }

  void ResetMotion(){ MotionType=MV_None; }
  void SetMotionSimple(double dt,const tdouble3  &msimple){ MotionType=MV_Simple; MotionDt=dt; MotionSimple=msimple; }
  void SetMotionMatrix(double dt,const tmatrix4d &mmatrix){ MotionType=MV_Matrix; MotionDt=dt; MotionMatrix=mmatrix; }

  TpMotion GetMotionType()    const{ return(MotionType);    } 
  tdouble3 GetMotionSimple()  const{ return(MotionSimple);  }
  tmatrix4d GetMotionMatrix() const{ return(MotionMatrix);  }
  double GetMotionDt()        const{ return(MotionDt);      }
};


//<vs_chronofea_ini>
//##############################################################################
//# JChNodeFEA
//##############################################################################
/// \brief Manages the info of a JChNodeFEA.
class JChNodeFea: public JChBase{
private:
    unsigned Ref;     ///<Identifier
    tdouble3 Pos;     ///<Position
    bool Fixed;       ///<True if it is fixed (default=false)
    double Mass;      ///<Atomic mass [kg] (default=0)
    //-Initial conditions 
    tfloat3 LinearVelini;   ///<Initial linear velocities [m/s].    | Velocidades lineales iniciales [m/s].
    tfloat3 AngularVelini;  ///<Initial angular velocities [rad/s]. | Velocidades angulates iniciales [rad/s].

    void Reset();
    virtual void CopyFrom(const JChNodeFea &src);///<Copy all data from another object.

public:
    JChNodeFea(unsigned ref,tdouble3 pos,double mass,bool fixed,tfloat3 linvelini,tfloat3 angvelini);
    JChNodeFea(const JChNodeFea &src);
    JChNodeFea();

   unsigned GetRef()const{return (Ref);}
   void SetRef(unsigned r){Ref=r;}

   tdouble3 GetPos()const{return (Pos);}
   void SetPos(tdouble3 p){Pos=p;}

   bool GetFixed()const{return (Fixed);}
   void SetFixed(bool f){Fixed=f;  }

   double GetMass()const{return (Mass); }
   void SetMass(double m){Mass=m;  }

   tfloat3 GetLinearVelini()const{return (LinearVelini);}
   void SetLinearVelini(tfloat3 p){LinearVelini=p;}

   tfloat3 GetAngularVelini()const{return (AngularVelini);}
   void SetAngularVelini(tfloat3 p){AngularVelini=p;}

   void VisuConfig()const;

   bool operator <(const JChNodeFea& other)const{return Ref<other.Ref;}
   void operator =(const JChNodeFea& other);
};

//##############################################################################
//# JChBodyFea
//##############################################################################
/// \brief Manages the info of a JChBodyFea.
class JChBodyFea : public JChBodyFloating
{
public:
  typedef enum { Cable,BeamANCF,BeamEuler,BeamIGA } TpBodyFea;
  typedef enum { Mesh_RigidBody, Mesh_Mesh }        TpCollisionFea;
  typedef enum { Circular,Rectangular }             TpShape;  ///Shape of the beam
  typedef enum { Linear=1,Quadratic=2,Cubic=3 }     TpOrder;  ///User-defined order n (NodeCount=Segments+TpOrder)
  typedef enum { Auto=1,Manual=2 }                  TpBuild;  ///Mode of beam building

  typedef struct {
    TpCollisionFea collisionMode;
    double overlap;
  } StCollision;

protected:
  JChNodeFea PointA;
  JChNodeFea PointB;

  StCollision Collision;
  TpBodyFea TypeFea;
  TpShape Shape;  ///<Shape of beam (Circular or Rectangular)
  TpOrder Order;  ///<User-defined order (NodeCount=Segments*TpOrder)
  TpBuild Build;  ///Mode of beam building

  unsigned SegCount;
  unsigned NodeCount;
  bool UseLinLoads;
  tdouble3 Curvature;
  bool UseGravity;
  bool Fixed;

  double  YoungMod;
  tdouble3 Size;
  double Radius;

  //-Arrays
  tdouble3 *Pos;      ///<Node positions
  tdouble3 *Force;    ///<Forces to apply to each node
  tdouble3 *Torque;   ///<Torques to apply to each node
  tdouble3 *Vel;      ///<Node velocities
  tdouble3 *Ace;      ///<Node accelerations
  tdouble3 *Load;     ///<Linear loads to apply along each beam
  tdouble4 *Rot;      ///<Node rotations as quaternions (e0,e1,e2,e3)

  void Reset();
  void AllocateMemory();
  virtual void CopyFrom(const JChBodyFea &src);

public:
  JChBodyFea(unsigned idb,std::string idname,TpBodyFea typefea,word mkbound);
  JChBodyFea(const JChBodyFea &src);
  ~JChBodyFea();
  //virtual void Reset();
  void CalculateNodes(const double dp=0.0);	
  void RelocateNodes();

  //-Setters
  void SetNodeA(JChNodeFea pa)          { PointA=pa;      }
  void SetNodeB(JChNodeFea pb)          { PointB=pb;      }
  void SetSegmentCount(const unsigned s){ SegCount=s; }
  void SetTypeFea(const TpBodyFea tp)	  { TypeFea=tp;     }
  void SetCurvature(const tdouble3 c)   { Curvature=c;    }
  void SetUseLinLoads(bool u)           { UseLinLoads=u;  }
  void SetShape(const TpShape &s)       { Shape=s;        }
  void SetOrder(const TpOrder &o)       { Order=o;        }
  void SetBuild(const TpBuild &b)       { Build=b;        }
  void SetFixed(bool f)                 { Fixed=f;        }

  void SetOrder(const unsigned o);
  void SetBuild(const unsigned b);
  void SetShape(const unsigned s);

  void SetCollisionMode(const unsigned c);
  void SetCollisionMode(const TpCollisionFea tp){ Collision.collisionMode=tp; }
  void SetCollisionOverlap(const double o)      { Collision.overlap=o;        }

  //-Getters
  const JChNodeFea GetNodeA() const { return (PointA);           }
  const JChNodeFea GetNodeB() const { return (PointB);           }
  tdouble3 GetPointA()				const { return (PointA.GetPos());  }
  tdouble3 GetPointB()				const { return (PointB.GetPos());  }
  unsigned GetSegmentCount()	const { return (SegCount);         }
  unsigned GetNodeCount()			const { return (NodeCount);        }
  TpBodyFea GetTypeFea()			const { return (TypeFea);          }
  tdouble3* GetPosArray()		  const { return (Pos);              }
  tdouble3* GetForceArray()   const { return (Force);            }
  tdouble3* GetTorqueArray()  const { return (Torque);           }
  tdouble3* GetVelArray()     const { return (Vel);              }
  tdouble3* GetAceArray()     const { return (Ace);              }
  tdouble3* GetLoadArray()    const { return (Load);             }
  tdouble4* GetRotArray()     const { return (Rot);              }
  tdouble3 GetCurvature()			const	{ return (Curvature);        }
  bool GetUseLinLoads ()		  const { return (UseLinLoads);      }
  bool GetUseGravity()        const { return UseGravity;         }
  TpShape GetShape()          const { return (Shape);            }
  TpOrder GetOrder()          const { return (Order);            }
  TpBuild GetBuild()          const { return (Build);            }
  bool    GetFixed()          const { return (Fixed);            }

  double GetYoungMod()        const { return (YoungMod);         }
  tdouble3 GetSize()          const { return (Size);             }
  double GetRadius()          const { return (Radius);           }

  TpCollisionFea GetCollisionMode()const { return (Collision.collisionMode);   }
  double GetCollisionOverlap()     const { return (Collision.overlap);         }

  tdouble3 GetPos   (const unsigned n);
  tdouble3 GetForce (const unsigned n);
  tdouble3 GetTorque(const unsigned n);
  tdouble3 GetVel   (const unsigned n);
  tdouble3 GetAce   (const unsigned n);
  tdouble3 GetLoad  (const unsigned n);
  tdouble4 GetRot   (const unsigned n);

  tdouble3 GetFirstPos()const{ return(Pos[0]);           }; ///<Return the first node position.
  tdouble3 GetLastPos ()const{ return(Pos[NodeCount-1]); }; ///<Return the last node position.

  //-Update arrays
  void UpdatePos   (const tdouble3 p,const unsigned n);
  void UpdatePos   (const tdouble3 *p);
  void UpdateForce (const tdouble3 f,const unsigned n);
  void UpdateForce (const tdouble3 *f);
  void UpdateTorque(const tdouble3 t,const unsigned n);
  void UpdateTorque(const tdouble3 *t);
  void UpdateVel   (const tdouble3 v,const unsigned n);
  void UpdateVel   (const tdouble3 *v);
  void UpdateAce   (const tdouble3 a,const unsigned n);
  void UpdateAce   (const tdouble3 *a);
  void UpdateLoad  (const tdouble3 l,const unsigned n);
  void UpdateLoad  (const tdouble3 *l);
  void UpdateRot   (const tdouble4 r,const unsigned n);
  void UpdateRot   (const tdouble4 *r);

  //-Reset arrays
  void ResetForce(){ if(NodeCount && Force  )std::memset(Force ,0,sizeof(tdouble3)*NodeCount);   }; ///<Set the array of forces to 0.
  void ResetTorque(){ if(NodeCount && Torque)std::memset(Torque,0,sizeof(tdouble3)*NodeCount);   }; ///<Set the array of torques to 0.
  void ResetAce  (){ if(NodeCount && Ace    )std::memset(Ace   ,0,sizeof(tdouble3)*NodeCount);   }; ///<Set the array of accelerations to 0.
  void ResetVel  (){ if(NodeCount && Vel    )std::memset(Vel   ,0,sizeof(tdouble3)*NodeCount);   }; ///<Set the array of velocities to 0.
  void ResetLoad (){ if(SegCount  && Load   )std::memset(Load  ,0,sizeof(tdouble3)*SegCount );   }; ///<Set the array of loads to 0.
  void ResetRot  (){ if(NodeCount && Rot    )for(unsigned n=0;n<NodeCount;n++)Rot[n]=TDouble4(1,0,0,0); }; ///<Set node rotations to identity.
  
  //-Data to string
  std::string TypeFeaToStr()const;
  std::string ShapeToStr  ()const;
  std::string OrderToStr  ()const;
  std::string BuildToStr  ()const;
};

//##############################################################################
//# JChBeamEuler
//##############################################################################
/// \brief Manages the info of a JChBeamEuler.
class JChBeamEuler : public JChBodyFea
{
public:
  typedef struct {
    //double Alpha;           // Rotation of Izz Iyy respect to reference line x
    //tdouble3 Centroid;      // Centroid (elastic center, tension center) (For Y and Z)
    //tdouble3 ShearCenter;   // ShearCenter center (For Y and Z)
    tdouble3 Size;
    double Radius;
    double Stiffness;
    double Poisson;
    double Young;
    double RaleyghDamping;
    double Density;
    double Ghear;
    double AxRigMul; ///<Axial rigidity multiplier to avoid the compressibility of the beam
  }StSectionAdv;//Section properties for the beam

private:
  tfloat3 Direction;
  StSectionAdv *Section;
  void Reset();
  
  virtual void CopyFrom(const JChBeamEuler &src);

public:
  JChBeamEuler(unsigned idb,std::string idname,word mkbound);
  void SetSection(const StSectionAdv &s);

  StSectionAdv* GetSection()  const{ return (Section); }
};

//##############################################################################
//# JChBeamIGA
//##############################################################################
/// \brief Manages the info of a JChBeamIGA.
class JChBeamIGA : public JChBodyFea
{
public:

  typedef struct {
    double Iyy;             ///<Iyy moment of inertia of the beam (for flexion about y axis)
    double Izz;             ///<Izz moment of inertia of the beam (for flexion about z axis)
    double Poisson;
    double Young;
    double RaleyghDamping;
    double Density;
    tdouble3 Size;
    double Radius;
  }StSection;//Section properties for the beam

private:

  StSection *Section;
  void Reset();

public:
  JChBeamIGA(unsigned idb,std::string idname,word mkbound);
  JChBeamIGA(const JChBeamIGA &src);
  virtual ~JChBeamIGA();

  virtual void CopyFrom(const JChBeamIGA &src);

  void SetSection(const StSection &s);
  StSection*  GetSection()    const{ return (Section); }
};
//<vs_chronofea_end>

//##############################################################################
//# JChBodyFixed
//##############################################################################
/// \brief Manages the info of a fixed body.
class JChBodyFixed : public JChBody
{
public:
  JChBodyFixed(unsigned idb,std::string idname,word mkbound);
  JChBodyFixed(const JChBodyFixed &src);
  void Reset();
};

//##############################################################################
//# JChLink
//##############################################################################
/// \brief Manages the info of each link between bodies.

class JChLink : public JChObject
{
public:
  ///<Types of link.
  typedef enum{ LK_Free,LK_Hinge,LK_Spheric,LK_PointLine,LK_LinearSpring,LK_CoulombDamping,LK_Pulley,LK_PointFrame,LK_FeaHinge }TpLink;
  
  /// Structure with parameters to create VTK of spring.
  typedef struct StrSaveSpring{
    float radius;    ///<Spring radius.
    float length;    ///<Length for each revolution.
    int nside;       ///<Number of sections for each revolution.

    StrSaveSpring(){ reset(); }
    StrSaveSpring(float xradius,float xlength,int xnside)
    {
      reset(); radius=xradius; length=xlength; nside=xnside;
    }
    void reset(){
      radius=3;
      length=1.f;
      nside=16;
    }
  }StSaveSpring;

  static std::string TypeToStr(TpLink type);

protected:
  std::vector<JChBody*> BodyRefs;

  bool VariableK; ///<Indicates if it is using a variable stiffness coefficient along time.
  bool VariableC; ///<Indicates if it is using a variable damping coefficient along time.

  bool UseLinConst; ///<Indicates if it uses linear constraint.
  bool UseRotConst; ///<Indicates if it uses rotational constraint.

  double Stiffness;	///<Rotational Stiffness.
  double Damping;	///<Rotational Damping.

  tdouble3 RotPoint;	///<Point for rotation.
  tdouble3 RotVector;	///<Vector for rotation.  

  tdouble3 Pointfb0;	///<Point from fb0
  tdouble3 Pointfb1;	///<Point from fb1

  tdouble3 SlidingVector; ///<Vector direction for sliding axis (for pointline).  
  tdouble3 RotVector2;    ///<Second vector for rotation (for pointline).  

  double RestLength;      ///<Rest length for spring.
  StSaveSpring SvSpring;  ///<Configuration to save vtk spring.
  double CoulombDamping;  ///<Coulomb damping value. Not applied when it is zero. (default=0).

protected:
  void CopyFrom(const JChLink &src);
  void Reset();

public:
  const unsigned IdBody1;
  const unsigned IdBody2;
  const std::string Name;
  const TpLink Type;

  JChLink(std::string name,TpLink type,unsigned idbody1,unsigned idbody2);
  virtual ~JChLink();

  void ResetRefs(){ BodyRefs.clear(); }
  void AddBodyRef(const JChBody* body);
  unsigned GetBodyRefCount()const{ return(unsigned(BodyRefs.size())); };
  const JChBody* GetBodyRef(unsigned ipos)const;
  
  double GetStiffness()const{ return(Stiffness); } 
  double GetDamping()  const{ return(Damping);   }
  
  bool GetVariableK()  const{ return(VariableK); } 
  bool GetVariableC()  const{ return(VariableC); }

  void SetStiffness(double v){ Stiffness=v; } 
  void SetDamping  (double v){ Damping=v;   } 
  
  void SetVariableK(bool v){ VariableK=v; } 
  void SetVariableC(bool v){ VariableC=v; } 

  bool GetUseLinConst()const{ return(UseLinConst); } 
  bool GetUseRotConst()const{ return(UseRotConst);   }

  void SetUseLinConst(bool v){ UseLinConst=v; } 
  void SetUseRotConst(bool v){ UseRotConst=v; } 
};

//##############################################################################
//# JChLinkLock
//##############################################################################
/// \brief Manages the info of a link with lock formulation.
class JChLinkLock : public JChLink
{
protected:
  void CopyFrom(const JChLinkLock &src);
  void Reset();
public:
  JChLinkLock(std::string name,TpLink type,unsigned idbody1,unsigned idbody2);
  JChLinkLock(const JChLinkLock &src);

  double LinStiffness;	///<Linear Stiffness.
  double LinDamping;	///<Linear Damping.

  double GetLinStiffness()const{ return(LinStiffness); } 
  double GetLinDamping()  const{ return(LinDamping);   }

  void SetLinStiffness(double v){ LinStiffness=v; } 
  void SetLinDamping(double v)  { LinDamping=v;   } 
};

//##############################################################################
//# JChLinkFree
//##############################################################################
/// \brief Manages the info of a link-lock.
class JChLinkFree : public JChLinkLock
{
public:
  JChLinkFree(std::string name,unsigned idbody1,unsigned idbody2);
  JChLinkFree(const JChLinkFree &src);

  tdouble3 GetSlidingVector() const{ return(SlidingVector); }  
  tdouble3 GetRotPoint()      const{ return(RotPoint);      } 

  void SetSlidingVector(tdouble3 v){  SlidingVector=v;  }  
  void SetRotPoint (tdouble3 v){      RotPoint=v;       }
};

//##############################################################################
//# JChLinkHinge
//##############################################################################
/// \brief Manages the info of a link-lock.
class JChLinkHinge : public JChLinkLock
{
public:
  JChLinkHinge(std::string name,unsigned idbody1,unsigned idbody2);
  JChLinkHinge(const JChLinkHinge &src);

  tdouble3 GetRotPoint() const{ return(RotPoint);   } 
  tdouble3 GetRotVector()const{ return(RotVector);  }  

  void SetRotPoint (tdouble3 v){ RotPoint =v; }
  void SetRotVector(tdouble3 v){ RotVector=v; }  
};

//##############################################################################
//# JChLinkSpheric
//##############################################################################
/// \brief Manages the info of a link-lock.
class JChLinkSpheric : public JChLinkLock
{
public:
  JChLinkSpheric(std::string name,unsigned idbody1,unsigned idbody2);
  JChLinkSpheric(const JChLinkSpheric &src);

  tdouble3 GetRotPoint()const{ return(RotPoint); }

  void SetRotPoint(tdouble3 v){ RotPoint=v; }
};

//##############################################################################
//# JChPointLine
//##############################################################################
/// \brief Manages the info of a link-lock.
class JChLinkPointLine : public JChLinkLock
{
public:
  JChLinkPointLine(std::string name,unsigned idbody1,unsigned idbody2);
  JChLinkPointLine(const JChLinkPointLine &src);

  tdouble3 GetSlidingVector() const{ return(SlidingVector); }  
  tdouble3 GetRotPoint()      const{ return(RotPoint);      } 
  tdouble3 GetRotVector()     const{ return(RotVector);     }  
  tdouble3 GetRotVector2()    const{ return(RotVector2);    }  

  void SetSlidingVector(tdouble3 v){  SlidingVector=v;  }  
  void SetRotPoint (tdouble3 v){      RotPoint=v;       }
  void SetRotVector(tdouble3 v){      RotVector=v;      }  
  void SetRotVector2(tdouble3 v){     RotVector2=v;     }  
};

//##############################################################################
//# JChLinearSpring
//##############################################################################
/// \brief Manages the info of a link.
class JChLinkLinearSpring : public JChLink
{
public:
  JChLinkLinearSpring(std::string name,unsigned idbody1,unsigned idbody2);
  JChLinkLinearSpring(const JChLinkLinearSpring &src);

  tdouble3 GetPointfb0()const{ return(Pointfb0); }
  tdouble3 GetPointfb1()const{ return(Pointfb1); }
  double GetRestLength()const{ return(RestLength); }
  StSaveSpring GetSvSpring()const{ return(SvSpring); }

  void SetPointfb0  (tdouble3 v){ Pointfb0 =v; }
  void SetPointfb1  (tdouble3 v){ Pointfb1 =v; }
  void SetRestLength(double   v){ RestLength=v; }
  void SetSvSpring  (const StSaveSpring &v){ SvSpring=v; }
};

//##############################################################################
//# JChLinkCoulombDamping
//##############################################################################
/// \brief Manages the info of a link.
class JChLinkCoulombDamping : public JChLink
{
public:
  JChLinkCoulombDamping(std::string name,unsigned idbody1,unsigned idbody2);
  JChLinkCoulombDamping(const JChLinkCoulombDamping &src);

  tdouble3 GetPointfb0()const{ return(Pointfb0); }
  tdouble3 GetPointfb1()const{ return(Pointfb1); }
  double GetRestLength()const{ return(RestLength); }
  double GetCoulombDamping()const{ return(CoulombDamping); }
  StSaveSpring GetSvSpring()const{ return(SvSpring); }

  void SetPointfb0  (tdouble3 v){ Pointfb0 =v; }
  void SetPointfb1  (tdouble3 v){ Pointfb1 =v; }
  void SetRestLength(double   v){ RestLength=v; }
  void SetCoulombDamping(double v){ CoulombDamping=v; }
  void SetSvSpring  (const StSaveSpring &v){ SvSpring=v; }

};

//##############################################################################
//# JChLinkPulley
//##############################################################################
/// \brief Manages the info of a link.
class JChLinkPulley : public JChLinkLock
{
private:
  float Radius;
  float Radius2;
  void CopyFrom(const JChLinkPulley &src);
public:
  JChLinkPulley(std::string name,unsigned idbody1,unsigned idbody2);
  JChLinkPulley(const JChLinkPulley &src);

  tdouble3 GetRotPoint() const{ return(RotPoint);  } 
  tdouble3 GetRotVector()const{ return(RotVector); }  
  float    GetRadius()   const{ return(Radius);    } 
  float    GetRadius2()  const{ return(Radius2);   }  

  void SetRotPoint  (tdouble3 v){ RotPoint =v; }
  void SetRotVector (tdouble3 v){ RotVector=v; }  
  void SetRadius    (float r)   { Radius=r;    }
  void SetRadius2   (float r)   { Radius2=r;   }  
};

//<vs_chronofea_ini>
//##############################################################################
//# JChLinkPointFrame
//##############################################################################
/// \brief Manages the info of a link.
class JChLinkPointFrame : public JChLink
{
private:
  void CopyFrom(const JChLinkPointFrame &src);
public:
  unsigned NodeRef;
  JChLinkPointFrame(std::string name,unsigned idbody1,unsigned noderef);
  JChLinkPointFrame(const JChLinkPointFrame &src);
  
  tdouble3 GetRotPoint()const{ return(RotPoint);} 
  void SetRotPoint(tdouble3 v){ RotPoint =v; }

  unsigned GetNodeRef()  const{ return(NodeRef);} 
  void SetNodeRef(unsigned n){ NodeRef=n;} 
};

//##############################################################################
//# JChLinkFeaHinge
//##############################################################################
/// \brief Manages a revolute constraint between a FEA node and the inertial frame.
class JChLinkFeaHinge : public JChLinkLock
{
private:
  void CopyFrom(const JChLinkFeaHinge &src);
public:
  unsigned NodeRef;
  JChLinkFeaHinge(std::string name,unsigned idbody1,unsigned noderef);
  JChLinkFeaHinge(const JChLinkFeaHinge &src);
  tdouble3 GetRotPoint() const{ return(RotPoint);  }
  tdouble3 GetRotVector()const{ return(RotVector); }
  unsigned GetNodeRef()  const{ return(NodeRef);   }

  void SetRotPoint (tdouble3 v){ RotPoint =v; }
  void SetRotVector(tdouble3 v){ RotVector=v; }
  void SetNodeRef  (unsigned n){ NodeRef=n;   }
};
//<vs_chronofea_end>

//##############################################################################
//# JChronoData
//##############################################################################
/// \brief Manages the info of Chrono from the input XML file.
class JChronoData : protected JChBase
{
public:
  typedef enum{ NSC,SMC }                  TpContactMethod;
  typedef enum{ BB=0,MINRES=1}  TpSolverType;     //Allowed Solvers
  typedef enum{ EULER_IL=0,HHT=1}          TpTStepperType;   //Allowed timesteppers
  typedef enum{ BULLET=0,MULTICORE=1}      TpCollisionSystem; //Allowed collision systems
  typedef enum{ POSITION=0,ACCELERATION=1} TpModeHHT;         //Allowed HHT modes

  typedef struct StSubstep{
    bool Enabled;        ///< Enables Chrono internal substeps.
    bool Adaptive;       ///< Calculates substeps from velocity and rotation limits.
    double MaxDt;        ///< Maximum Chrono internal dt. <=0 disables this limit.
    unsigned MaxSteps;   ///< Maximum number of internal Chrono steps. 1 preserves old behaviour.
    double MaxDispDp;    ///< Maximum linear displacement per substep expressed as Dp. <=0 disables this limit.
    double MaxRot;       ///< Maximum angular displacement per substep [rad]. <=0 disables this limit.

    StSubstep(){
      Reset();
    }

    void Reset(){
      Enabled=false;
      Adaptive=true;
      MaxDt=0;
      MaxSteps=1;
      MaxDispDp=0;
      MaxRot=0;
    }
  }StSubstep;

  typedef struct StMatCoef {
    float Young;       ///< Default Young modulus.
    float Poisson;     ///< Default Poisson ratio.
    float Kfric;       ///< Default kinetic/sliding friction when body value is not defined.
    float Sfric;       ///< Default static friction when body value is not defined.
    float Restitution; ///< Default restitution when body value is not defined.

    StMatCoef(){
      Reset();
    }
    void Reset(){
      Young=FLT_MAX;
      Poisson=FLT_MAX;
      Kfric=FLT_MAX;
      Sfric=FLT_MAX;
      Restitution=FLT_MAX;
    }
  }StMatCoef;

    typedef struct StSmcParams{
    float Kn;        ///< Optional SMC normal stiffness override.
    float Gn;        ///< Optional SMC normal damping override.
    float Adhesion;  ///< Optional SMC adhesion.

    StSmcParams(){
      Reset();
    }

    void Reset(){
      Kn=FLT_MAX;
      Gn=FLT_MAX;
      Adhesion=FLT_MAX;
    }
  }StSmcParams;

  typedef struct StNscParams{
    float RollingFriction;     ///< Optional rolling friction.
    float SpinningFriction;    ///< Optional spinning friction.
    float DampingF;            ///< Optional NSC contact damping factor.
    float Compliance;          ///< Optional normal compliance.
    float ComplianceT;         ///< Optional tangential compliance.
    float ComplianceRolling;   ///< Optional rolling compliance.
    float ComplianceSpinning;  ///< Optional spinning compliance.

    StNscParams(){
      Reset();
    }

    void Reset(){
      RollingFriction=FLT_MAX;
      SpinningFriction=FLT_MAX;
      DampingF=FLT_MAX;
      Compliance=FLT_MAX;
      ComplianceT=FLT_MAX;
      ComplianceRolling=FLT_MAX;
      ComplianceSpinning=FLT_MAX;
    }
  }StNscParams;

private:
  std::string ExecMode;         ///<Chrono execution mode
  std::string DataDir;
  bool UseChronoNsc;
  std::vector<JChBody*> LisBody;
  std::vector<JChLink*> LisLink;
  //<vs_chronofea_ini>
  std::vector<JChNodeFea*> LisNode;
  //<vs_chronofea_end>

  double Dp;
  float CollisionDp;
  unsigned Solver;
  bool SolverAuto;
  unsigned SolverMaxIterations;
  double SolverTolerance;
  unsigned TimeStepper;
  unsigned CollisionSystem;
  double MaxPenetrationRecoverySpeed;
  StSubstep Substep;
  StMatCoef MatCoef;
  StSmcParams SmcParams;
  StNscParams NscParams;
  int OmpThreads;
  bool UseFea; //<vs_chronofea>
  TpContactMethod ContactMethod;
  bool UseVarLinkCoeff;
  bool UseVarScaleForce;
  bool UseCollision;
  bool UseGravity;
  tfloat3 Gravity;
  double FtPause;

public:
  JChronoData();
  JChronoData(const JChronoData &src);
  ~JChronoData();
  JChronoData& operator=(const JChronoData &src);
  void Reset();
  void Prepare();
  void CheckData();

  void SetDataDir(const std::string &datadir){ DataDir=datadir; }
  std::string GetDataDir()const{ return(DataDir); }

  void SetUseCollision(bool c){ UseCollision=c; }
  bool GetUseCollision()const{ return(UseCollision); }

  void SetUseChronoNsc(bool usensc){ UseChronoNsc=usensc; }
  bool GetUseNSCChrono()const{ return(UseChronoNsc); }

  void SetDp(double v){ Dp=v; }
  double GetDp()const{ return(Dp); }

  void SetCollisionDp(float v){ CollisionDp=v; }
  float GetCollisionDp()const{ return(CollisionDp); }

  void SetSolver(unsigned s){ Solver=s; SolverAuto=false; }
  void SetSolverAuto(){ SolverAuto=true; }
  unsigned GetSolver()const{ return(Solver); }
  bool GetSolverAuto()const{ return(SolverAuto); }
  void SetSolverMaxIterations(unsigned v){ SolverMaxIterations=v; }
  unsigned GetSolverMaxIterations()const{ return(SolverMaxIterations); }
  void SetSolverTolerance(double v){ SolverTolerance=v; }
  double GetSolverTolerance()const{ return(SolverTolerance); }

  void SetTimeStepper(unsigned t){ TimeStepper=t; }
  unsigned GetTimeStepper()const{ return(TimeStepper); }
  void SetCollisionSystem(unsigned v){ CollisionSystem=v; }
  unsigned GetCollisionSystem()const{ return(CollisionSystem); }
  void SetMaxPenetrationRecoverySpeed(double v){ MaxPenetrationRecoverySpeed=v; }
  double GetMaxPenetrationRecoverySpeed()const{ return(MaxPenetrationRecoverySpeed); }
  void SetSubstep(const StSubstep &v){ Substep=v; }
  StSubstep GetSubstep()const{ return(Substep); }
  void SetMatCoef(const StMatCoef &v){ MatCoef=v; }
  StMatCoef GetMatCoef()const{ return(MatCoef); }
  void SetSmcParams(const StSmcParams &v){ SmcParams=v; }
  StSmcParams GetSmcParams()const{ return(SmcParams); }
  void SetNscParams(const StNscParams &v){ NscParams=v; }
  StNscParams GetNscParams()const{ return(NscParams); }
  
  void SetOmpThreads(unsigned th){ OmpThreads=th; }
  int GetOmpThreads()const{ return(OmpThreads); }

  void SetExecMode(std::string m){ ExecMode=m; }
  std::string GetExecMode()const{ return(ExecMode); }
 
  void SetGravity(const tfloat3 g){ Gravity=g; UseGravity=true;}
  tfloat3 GetGravity()const { return (Gravity);}

  void SetFtPause(const double f){ FtPause=f;}
  double GetFtPause()const { return (FtPause);}

  bool GetUseGravity()const{ return(UseGravity); }

  void SetContactMethod(TpContactMethod c){ ContactMethod=c; }
  TpContactMethod GetContactMethod()const{ return(ContactMethod); }

  std::string SolverToStr()const;
  std::string TimeStepperToStr()const;
  std::string CollisionSystemToStr()const;
  std::string ContactMethodToStr()const;

  std::string CheckAddBodyError(unsigned idb,std::string idname,word mkbound)const;
 
  std::string CheckAddNodeError(const unsigned ref)const;

  JChBodyFloating* AddBodyFloating(unsigned idb,std::string idname,word mkbound,std::string fileinfo="");
  JChBodyMoving*   AddBodyMoving  (unsigned idb,std::string idname,word mkbound,double mass,std::string fileinfo="");
  JChBodyFixed*    AddBodyFixed   (unsigned idb,std::string idname,word mkbound,std::string fileinfo="");

  JChLinkFree*           AddLinkFree          (std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo="");
  JChLinkHinge*          AddLinkHinge         (std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo="");
  JChLinkPulley*         AddLinkPulley        (std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo="");
  JChLinkSpheric*        AddLinkSpheric       (std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo="");
  JChLinkPointLine*      AddLinkPointLine     (std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo="");
  JChLinkLinearSpring*   AddLinkLinearSpring  (std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo="");
  JChLinkCoulombDamping* AddLinkCoulombDamping(std::string name,unsigned idbody1,unsigned idbody2,std::string fileinfo="");

  unsigned GetBodyCount()const{ return(unsigned(LisBody.size())); }
  unsigned GetLinkCount()const{ return(unsigned(LisLink.size())); }

  unsigned BodyIndexById(unsigned idb)const;
  unsigned BodyIndexByMkBound(word mkbound)const;
  unsigned BodyIndexByName(const std::string &name)const;
  unsigned LinkIndexByName(const std::string &name)const;

  JChBody* GetBody(unsigned ipos)const;
  const JChBody* GetBodyByMk(word mkbound)const;
  unsigned GetPosBody(const JChBody* body)const;
  JChLink* GetLink(unsigned ipos)const;
  unsigned GetPosLink(const JChLink *link)const;

  std::vector<const JChLink*> GetLinkByTp(JChLink::TpLink type)const;
  bool BodyBelongsLink(unsigned idbody1,JChLink::TpLink type)const;

  const JChBodyFloating* GetBodyFloating(word mkbound)const;
  const JChBodyMoving*   GetBodyMoving  (word mkbound)const;
  const JChBodyFixed*    GetBodyFixed   (word mkbound)const;

  bool GetUseVarLinkCoeff()const{return(UseVarLinkCoeff);}
  void SetUseVarLinkCoeff(bool v){UseVarLinkCoeff=v;}  
  
  bool GetUseVarScaleForce()const{return(UseVarScaleForce);}
  void SetUseVarScaleForce(bool v){UseVarScaleForce=v;}

  //<vs_chronofea_ini>
  unsigned GetNodeCount()const{ return(unsigned(LisNode.size())); } ///Get number of nodes
  const JChNodeFea* GetNode(unsigned ipos)const;
  const JChNodeFea* GetNodeFeaByRef(unsigned ref)const;
  
  unsigned NodeIndexByRef(unsigned ref)const;
  unsigned GetNextNodeRef();
  
  JChLinkPointFrame* AddLinkPointFrame(std::string name,unsigned idbody1,unsigned noderef,std::string fileinfo="");
  JChLinkFeaHinge* AddLinkFeaHinge(std::string name,unsigned idbody1,unsigned noderef,std::string fileinfo="");
  JChBeamEuler* AddBeamEulerFloating(unsigned idb,std::string idname,word mkbound,std::string fileinfo="");
  JChNodeFea* AddNodeFea(std::string fileinfo,unsigned ref,tdouble3 pos,double mass,bool fixed,tfloat3 linvelini,tfloat3 angvelini);
  
  void SetUseFea(bool e){ UseFea=e; }      /// Set if it uses FEA elements.
  bool GetUseFea()const{ return(UseFea); } /// Get if it uses FEA elements.
  //<vs_chronofea_end>
};
#endif
