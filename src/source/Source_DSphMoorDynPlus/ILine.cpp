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

/// \file ILine.cpp \brief Implements the class \ref ILine.

#include "ILine.h"
#include "IEnvironment.h"
#include "IConnection.h"
#include "IBody.h"
#include "IQSlines.h" // the c++ version of quasi-static model Catenary
#include "IWaves.h"
#include "FunMoorDynPlus.h"

//-Tools From DualSPHysics
#include "JLinearValue.h"
#include "Functions.h"
#include "FunGeo3d.h"
#include "FunctionsMath.h"

//-Standard libraries
#include <string>
#include <algorithm>
#include <cmath>

namespace{

//==============================================================================
/// Deletes a variable time series and clears its pointer.
//==============================================================================
void FreeLinearValue(JLinearValue*& value){
  delete value;
  value=NULL;
}

//==============================================================================
/// Clones a variable time series.
//==============================================================================
JLinearValue* CloneLinearValue(const JLinearValue* value){
  return(value? new JLinearValue(*value): NULL);
}

//==============================================================================
/// Reads a variable scalar time series when element <name> has no value attribute.
//==============================================================================
JLinearValue* ReadVariableValue(JXml* sxml,TiXmlElement* ele,const std::string& name
  ,const std::string& subname,const std::string& subnamealt="")
{
  if(!sxml->ExistsElement(ele,name))return NULL;
  TiXmlElement* xele=sxml->GetFirstElement(ele,name);
  if(!xele || sxml->ExistsAttribute(xele,"value"))return NULL;
  std::string subread=subname;
  if(!subnamealt.empty() && !sxml->CountElements(xele,subread) && sxml->CountElements(xele,subnamealt))
    subread=subnamealt;
  JLinearValue* value=new JLinearValue(1,false);
  value->ReadXmlValues(sxml,ele,name,subread,"time:value");
  if(!value->GetFile().empty())
    value->LoadFile(fun::GetCanonicalPath(fun::GetParentPath(sxml->GetFileReading()),value->GetFile()));
  if(!value->GetCount()){
    delete value;
    const std::string msg=(subnamealt.empty()?
      fun::PrintStr("Variable <%s> needs a file or at least one <%s time=\"...\" value=\"...\"/> value.",name.c_str(),subname.c_str()):
      fun::PrintStr("Variable <%s> needs a file or at least one <%s time=\"...\" value=\"...\"/> or <%s time=\"...\" value=\"...\"/> value.",name.c_str(),subname.c_str(),subnamealt.c_str()));
    fun::Run_ExceptioonFun(msg);
  }
  return value;
}

//==============================================================================
/// Checks that two mutually exclusive line elements are not defined together.
//==============================================================================
void CheckOneLineElement(JXml* sxml,TiXmlElement* ele,const std::string& first
  ,const std::string& second,const std::string& scope)
{
  if(sxml->ExistsElement(ele,first) && sxml->ExistsElement(ele,second))
    fun::RunExceptioonFun(__FILE__,__LINE__,__func__
      ,"Define only one of <"+first+"> or <"+second+"> in <"+scope+">.",sxml->ErrGetFileRow(ele));
}

//==============================================================================
/// Reads a time-variable scalar from <name>, or the scalar value when present.
//==============================================================================
void ReadLineVariableDouble(JXml* sxml,TiXmlElement* ele,const std::string& name
  ,const std::string& subname,JLinearValue*& timevalue,double& value
  ,const std::string& subnamealt="")
{
  if(!sxml->ExistsElement(ele,name))return;
  FreeLinearValue(timevalue);
  timevalue=ReadVariableValue(sxml,ele,name,subname,subnamealt);
  value=(timevalue? timevalue->GetValue(0):
    sxml->ReadElementDouble(ele,name,"value",false));
}

}

//==============================================================================
/// Reads stiffness from <ea> or <e>.
//==============================================================================
void ILineBase::ReadLineStiffness(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  const std::string scope=(linedef? "line": "linedefault");
  if(linedef){
    E=linedef->E;
    Ea=linedef->Ea;
    FreeLinearValue(EaTime);
    FreeLinearValue(ETime);
    EaTime=CloneLinearValue(linedef->EaTime);
    ETime =CloneLinearValue(linedef->ETime);
  }
  const bool useea=sxml->ExistsElement(ele,"ea");
  const bool usee=sxml->ExistsElement(ele,"e");
  
  CheckOneLineElement(sxml,ele,"ea","e",scope);

  if(useea){
    FreeLinearValue(ETime);
    E=DBL_MAX;
    ReadLineVariableDouble(sxml,ele,"ea","c",EaTime,Ea);
  }
  else if(usee){
    FreeLinearValue(EaTime);
    Ea=DBL_MAX;
    ReadLineVariableDouble(sxml,ele,"e","c",ETime,E);
  }
}

//==============================================================================
/// Reads volume-equivalent diameter.
//==============================================================================
void ILineBase::ReadLineDiameter(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef)D=linedef->D;
  if(sxml->ExistsElement(ele,"diameter"))
    D=sxml->ReadElementDouble(ele,"diameter","value",false);
}

//==============================================================================
/// Reads line mass per unit length in air.
//==============================================================================
void ILineBase::ReadLineMassDenInAir(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef)MassDenInAir=linedef->MassDenInAir;
  if(sxml->ExistsElement(ele,"massDenInAir"))
    MassDenInAir=sxml->ReadElementDouble(ele,"massDenInAir","value",false);
}

//==============================================================================
/// Reads water depth for the line.
//==============================================================================
void ILineBase::ReadLineDepth(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef)Depth=linedef->Depth;
  if(sxml->ExistsElement(ele,"depth"))
    Depth=sxml->ReadElementDouble(ele,"depth","value",false);
}

//==============================================================================
/// Reads internal damping.
//==============================================================================
void ILineBase::ReadLineDamping(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef){
    C=linedef->C;
    FreeLinearValue(CTime);
    CTime=CloneLinearValue(linedef->CTime);
  }
  ReadLineVariableDouble(sxml,ele,"ba","c",CTime,C);
}

//==============================================================================
/// Reads transverse added mass coefficient.
//==============================================================================
void ILineBase::ReadLineCan(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef)Can=linedef->Can;
  if(sxml->ExistsElement(ele,"can"))Can=sxml->ReadElementDouble(ele,"can","value",false);
}

//==============================================================================
/// Reads tangential added mass coefficient.
//==============================================================================
void ILineBase::ReadLineCat(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef)Cat=linedef->Cat;
  if(sxml->ExistsElement(ele,"cat"))Cat=sxml->ReadElementDouble(ele,"cat","value",false);
}

//==============================================================================
/// Reads transverse drag coefficient.
//==============================================================================
void ILineBase::ReadLineCdn(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef){
    Cdn=linedef->Cdn;
    FreeLinearValue(CdnTime);
    CdnTime=CloneLinearValue(linedef->CdnTime);
  }
  ReadLineVariableDouble(sxml,ele,"cdn","c",CdnTime,Cdn);
}

//==============================================================================
/// Reads tangential drag coefficient.
//==============================================================================
void ILineBase::ReadLineCdt(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef){
    Cdt=linedef->Cdt;
    FreeLinearValue(CdtTime);
    CdtTime=CloneLinearValue(linedef->CdtTime);
  }
  ReadLineVariableDouble(sxml,ele,"cdt","c",CdtTime,Cdt);
}

//==============================================================================
/// Reads break tension and optional active node range.
//==============================================================================
void ILineBase::ReadLineBreakTension(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  const bool hasbreak=sxml->ExistsElement(ele,"breaktension");
  if(linedef){
    BkTension=linedef->BkTension;
    BreakNodeFirst=linedef->BreakNodeFirst;
    BreakNodeLast=linedef->BreakNodeLast;
    FreeLinearValue(BkTensionTime);
    BkTensionTime=CloneLinearValue(linedef->BkTensionTime);
  }
  if(!hasbreak)return;
  TiXmlElement* eleBk=sxml->GetFirstElement(ele,"breaktension");
  FreeLinearValue(BkTensionTime);
  ReadLineVariableDouble(sxml,ele,"breaktension","c",BkTensionTime,BkTension);
  if(BkTensionTime)BkTension=BkTensionTime->GetValue(0);
  else BkTension=sxml->GetAttributeDouble(eleBk,"value");
  if(eleBk) {
    BreakNodeFirst=sxml->GetAttributeUnsigned(eleBk,"firstnode",true,0);
    BreakNodeLast =sxml->GetAttributeUnsigned(eleBk,"lastnode" ,true,UINT_MAX);
  }
}

//==============================================================================
/// Reads bending definition when present.
//==============================================================================
void ILineBase::ReadLineBending(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef){
    UseBending=linedef->UseBending;
    BendStiff=linedef->BendStiff;
    FreeLinearValue(BendStiffTime);
    BendStiffTime=CloneLinearValue(linedef->BendStiffTime);
  }
  if(sxml->ExistsElement(ele,"bending")){
    TiXmlElement* eleb=sxml->GetFirstElement(ele,"bending");
    FreeLinearValue(BendStiffTime);
    BendStiffTime=ReadVariableValue(sxml,ele,"bending","c");
    BendStiff=(BendStiffTime? BendStiffTime->GetValue(0): sxml->GetAttributeDouble(eleb,"value",true,DBL_MAX));
    UseBending=(BendStiff!=DBL_MAX && BendStiff>0);
  }
}

//==============================================================================
/// Reads bottom contact definition when present.
//==============================================================================
void ILineBase::ReadLineContact(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef)UseContact=linedef->UseContact;
  if(sxml->ExistsElement(ele,"contact")){
    TiXmlElement* elec=sxml->GetFirstElement(ele,"contact");
    UseContact=sxml->GetAttributeBool(elec,"activate",true,true);
  }
}

//==============================================================================
/// Reads line length or pretension.
//==============================================================================
void ILineBase::ReadLineLength(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef){
    UnstrLen=linedef->UnstrLen;
    Pretension=linedef->Pretension;
  }
  CheckOneLineElement(sxml,ele,"length","pretension", linedef? "line": "linedefault");
  if(sxml->ExistsElement(ele,"length")){
    UnstrLen=sxml->ReadElementDouble(ele,"length","value",true,DBL_MAX);
    Pretension=DBL_MAX;
  }
  if(sxml->ExistsElement(ele,"pretension")){
    Pretension=sxml->ReadElementDouble(ele,"pretension","value",true,DBL_MAX);
    UnstrLen=DBL_MAX;
  }
}

//==============================================================================
/// Reads number of line segments.
//==============================================================================
void ILineBase::ReadLineSegments(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef,const unsigned lineid)
{
  if(linedef)N=linedef->N;
  if(sxml->ExistsElement(ele,"segments")){
    N=sxml->ReadElementUnsigned(ele,"segments","value",true,0);
    if(N==0)fun::RunExceptioonFun(__FILE__,__LINE__,__func__,fun::PrintStr("The number of segments cannot be 0 (line=%d)",lineid));
  }
}

//==============================================================================
/// Reads node output flags.
//==============================================================================
void ILineBase::ReadLineOutputFlags(JXml* sxml,TiXmlElement* ele
  ,const ILineBase* linedef)
{
  if(linedef)Channels=linedef->Channels;
  if(sxml->ExistsElement(ele,"outputFlags"))Channels=sxml->ReadElementStr(ele,"outputFlags","value",false);
}


//*******************************************************************************
//************************** ILineBase Section ***********************************
//*******************************************************************************

//==============================================================================
/// Constructor
//==============================================================================
ILineBase::ILineBase()
  :EaTime(NULL),ETime(NULL),CTime(NULL),CdnTime(NULL),CdtTime(NULL)
  ,BendStiffTime(NULL),BkTensionTime(NULL)
{
  Reset();
  ClassName="ILineBase";
}
//==============================================================================
/// Destructor
//==============================================================================
ILineBase::~ILineBase() {
  //Reset();
  FreeLinearValue(EaTime);
  FreeLinearValue(ETime);
  FreeLinearValue(CTime);
  FreeLinearValue(CdnTime);
  FreeLinearValue(CdtTime);
  FreeLinearValue(BendStiffTime);
  FreeLinearValue(BkTensionTime);
  A=0;
  E=0;
  Ea=0;
  D=0;
  Can=0;
  Cat=0;
  Cdn=0;
  Cdt=0;
  MassDenInAir=0;
  UnstrLen=0;
  Pretension=0;
  UseBending=false;
  BendStiff=0;
  UseContact=true;
  N=0;
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void ILineBase::Reset() {
  FreeLinearValue(EaTime);
  FreeLinearValue(ETime);
  FreeLinearValue(CTime);
  FreeLinearValue(CdnTime);
  FreeLinearValue(CdtTime);
  FreeLinearValue(BendStiffTime);
  FreeLinearValue(BkTensionTime);
  A=DBL_MAX;
  E=DBL_MAX;
  Ea=DBL_MAX;
  D=DBL_MAX;
  Can=1.0;
  Cat=0.0;
  Cdn=1.6;
  Cdt=0.05;
  MassDenInAir=DBL_MAX;
  C=-0.8;
  Channels="-";
  BkTension=0.0;
  BreakNodeFirst=0;
  BreakNodeLast=UINT_MAX;
  UseBending=false;
  BendStiff=1.0e6;
  UseContact=true;
  UnstrLen=DBL_MAX;
  Pretension=DBL_MAX;
  N=0;
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void ILineBase::LoadXml(JXml* sxml,const std::string& place) {
  std::string function="LoadXml";
  TiXmlNode* node=sxml->GetNode(place,false);
  if(!node )Run_Exceptioon("Cannot find the element \'"+place+"\'.");
  ReadXml(sxml,node->ToElement(),place);
}

//==============================================================================
/// Returns XML format options handled by ILineBase.
//==============================================================================
std::string ILineBase::GetXmlFormat(){
  std::string fmt=R"xml(
<!-- --------------------------------------------------------------------------- -->
<!-- *** Default line properties in <moordynplus>.<lines>.<linedefault>.	   *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <lines>
    <!-- Shared defaults used by every <line> unless a line overrides a property. Only one <linedefault> block is allowed. -->
    <linedefault comment="Shared properties for each line.">
        <e value="2.76246e+08" comment="Young's modulus. Alternative to <ea>; EA is calculated as E*Area." units_comment="N/m^2"/>
        <diameter value="3.656e-3" comment="Volume-equivalent diameter of the line." units_comment="m"/>
        <massDenInAir value="0.0607" comment="Mass per unit length of the line." units_comment="kg/m"/>
        <ba value="-0.8" comment="Line internal damping (BA/-zeta). (default=-0.8)" units_comment="Ns"/>
        <can value="1.0" comment="Transverse added mass coefficient. (default=1.0)"/>
        <cat value="0.0" comment="Tangential added mass coefficient. (default=0.0)"/>
        <cdn value="1.6" comment="Transverse drag coefficient. (default=1.6)"/>
        <cdt value="0.05" comment="Tangential drag coefficient. (default=0.05)"/>
        <contact activate="true" comment="Enable bottom contact forces for this line. (default=true)"/>
        <bending value="0" comment="Bending stiffness. Values less than or equal to zero disable bending. (default=disabled)" units_comment="N*m^2"/>
        <segments value="15" comment="Number of line segments."/>
        <length value="0.2" comment="Unstretched length. Define only <length> or <pretension>." units_comment="m"/>
        <breaktension value="120" comment="Maximum tension before breaking. value=0 disables breaking." units_comment="N"/>
        <outputFlags value="pv" comment="Common node output flags. Use the zoom block below for all flags."/>
    </linedefault>

    <!-- Material alternatives, use EA directly and E will be calculated -->
    <linedefault comment="Shared properties for each line.">
        <ea value="2.9e3" comment="Line stiffness EA. Alternative to <e>." units_comment="N"/>
    </linedefault>

    <!-- Pretensioned lines. Use <pretension> instead of <length> and the line will be generated with the initial tension (N) . -->
    <linedefault comment="Shared properties for each line.">
        <pretension value="20" comment="Initial target tension used to compute unstretched length." units_comment="N"/>
    </linedefault>

    <!-- Disable line-bottom contact for lines.-->
    <linedefault comment="Shared properties for each line.">
        <contact activate="false" comment="Line ignores bottom contact forces."/>
    </linedefault>

    <!-- Break tension. It can be defined for the whole line or within a range of nodes. -->
    <linedefault comment="Shared properties for each line.">
        <breaktension value="120" comment="Maximum tension before breaking. value=0 disables breaking." units_comment="N"/> % This applies to the whole line.
        <!-- Alternative (use instead of the previous breaktension):   -->
        <breaktension value="150" firstnode="4" lastnode="14" comment="Maximum tension before breaking. value=0 disables breaking. Applies only to nodes 4..14." units_comment="N"/>
    </linedefault>

    <!-- Full output properties for nodes. -->
    <linedefault comment="Shared properties for each line.">
        <outputFlags value="pvUDtcbsfdm" comment="[-:None|p:Positions|v:Velocities|U:Wave Velocities|D:Hydrodynamic Drag Force|t:Tension|c:Internal Damping|b:Bottom contact force|s:Strain|f:Fluid velocity|d:Segment strain rate|m:Bending force]"/>
    </linedefault>
    </lines>
</moordynplus>
)xml";
  return fmt;
}

//==============================================================================
/// Returns XML format options for scalar values that can vary in time.
//==============================================================================
std::string ILineBase::GetXmlFormatVariableValues(){
  std::string fmt=R"xml(
<!-- --------------------------------------------------------------------------- -->
<!-- *** Variable line properties definition in <moordynplus>.<lines>.<line>.*** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <lines>
        <!-- Inline time-variable values. Use either <ea> or <e>, not both in the same line.-->
        <line comment="Inline variable values using EA.">
            <vessel bodyref="45" x="0.25" y="0.75" z="-1.8" comment="Fairlead linked to body ref=45." units_comment="m"/>
            <fix x="-1.2" y="0.75" z="-2.5" comment="Fixed anchor." units_comment="m"/>

            <!-- Variable EA -->
            <ea comment="Variable line stiffness EA. Interpolated linearly in time." units_comment="N">
                <c time="0" value="2.9e3" comment="Initial EA value." units_comment="time:s, value:N"/>
                <c time="5" value="3.4e3" comment="EA value at t=5 s." units_comment="time:s, value:N"/>
            </ea>

            <!-- Alternative variable E (use instead of EA):-->
            <e comment="Variable Young's modulus. Interpolated linearly in time." units_comment="N/m^2">
                <c time="0" value="2.76246e+08" comment="Initial Young's modulus." units_comment="time:s, value:N/m^2"/>
                <c time="5" value="3.00000e+08" comment="Young's modulus at t=5 s." units_comment="time:s, value:N/m^2"/>
            </e>

            <!-- Variable line internal damping -->
            <ba comment="Variable line internal damping. Negative values are interpreted as damping ratio." units_comment="Ns">
                <c time="0" value="-0.8" comment="Initial BA value or damping ratio." units_comment="time:s, value:Ns or ratio"/>
                <c time="5" value="-0.5" comment="BA value or damping ratio at t=5 s." units_comment="time:s, value:Ns or ratio"/>
            </ba>

            <!-- Variable transverse drag coefficient -->
            <cdn comment="Variable transverse drag coefficient.">
                <c time="0" value="1.6" comment="Initial transverse drag coefficient." units_comment="time:s"/>
                <c time="5" value="2.0" comment="Transverse drag coefficient at t=5 s." units_comment="time:s"/>
            </cdn>

            <!-- Variable tangential drag coefficient -->
            <cdt comment="Variable tangential drag coefficient.">
                <c time="0" value="0.05" comment="Initial tangential drag coefficient." units_comment="time:s"/>
                <c time="5" value="0.08" comment="Tangential drag coefficient at t=5 s." units_comment="time:s"/>
            </cdt>

            <!-- Variable bending stiffness -->
            <bending comment="Variable bending stiffness. value<=0 disables bending at that time." units_comment="N*m^2">
                <c time="0" value="1.0e6" comment="Initial bending stiffness." units_comment="time:s, value:N*m^2"/>
                <c time="5" value="5.0e5" comment="Bending stiffness at t=5 s." units_comment="time:s, value:N*m^2"/>
            </bending>

            <!-- Variable break tension -->
            <breaktension firstnode="1" lastnode="14" comment="Variable break tension. Omit firstnode/lastnode to apply it to the whole line. value=0 disables breaking at that time." units_comment="N">
                <c time="0" value="500" comment="Initial break tension." units_comment="time:s, value:N"/>
                <c time="5" value="350" comment="Break tension at t=5 s." units_comment="time:s, value:N"/>
            </breaktension>
        </line>

        <!-- File-based time-variable values. File paths are relative to the MoorDynPlus XML file; columns: time value.-->
        <line comment="File-based variable values using EA.">
            <vessel bodyref="50" x="0.25" y="0.75" z="-1.8" comment="Fairlead linked to body ref=50." units_comment="m"/>
            <fix x="-1.2" y="0.75" z="-2.5" comment="Fixed anchor." units_comment="m"/>
            <ea file="LineEA_Time.csv" comment="Variable line stiffness EA. columns: time value." units_comment="time:s, value:N"/>
            <!-- Alternative to EA: -->
            <e file="LineE_Time.csv" comment="Variable Young's modulus. columns: time value." units_comment="time:s, value:N/m^2"/>
            <ba file="LineBA_Time.csv" comment="Variable line internal damping. Negative values are interpreted as damping ratio. columns: time value." units_comment="time:s, value:Ns or ratio"/>
            <cdn file="LineCDN_Time.csv" comment="Variable transverse drag coefficient. columns: time value." units_comment="time:s, value:-"/>
            <cdt file="LineCDT_Time.csv" comment="Variable tangential drag coefficient. columns: time value." units_comment="time:s, value:-"/>
            <bending file="LineBending_Time.csv" comment="Variable bending stiffness. value<=0 disables bending at that time. columns: time value." units_comment="time:s, value:N*m^2"/>
            <breaktension file="LineBreakTension_Time.csv" comment="Variable break tension. columns: time value." units_comment="time:s, value:N"/>
        </line>
    </lines>
</moordynplus>
)xml";
  return fmt;
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void ILineBase::ReadXml(JXml* sxml,TiXmlElement* lis,const std::string& place) {
  //-Loads linedefault zone.
  TiXmlElement* elinedef=lis->FirstChildElement("linedefault");

  sxml->CheckElementNames(elinedef,false,"ea e diameter massDenInAir ba can cat cdn cdt breaktension bending contact length pretension segments outputFlags");

  ReadLineProps(sxml,elinedef);

  if(Ea==DBL_MAX && E==DBL_MAX) Run_ExceptioonFile(fun::PrintStr("The parameter <ea> or <e> should be introduced. Just define one of them."),sxml->ErrGetFileRow(elinedef));
  if(Ea!=DBL_MAX && E!=DBL_MAX) Run_ExceptioonFile(fun::PrintStr("The parameters <ea> and <e> cannot be defined at the same time. Just define one of them."),sxml->ErrGetFileRow(elinedef));

  CheckChannels(sxml,elinedef);
}

//==============================================================================
/// Reads line properties from the XML element, using linedef for default values when present.
//==============================================================================
void ILineBase::ReadLineProps(JXml* sxml,TiXmlElement* ele,const ILineBase* linedef){
  ReadLineStiffness(sxml,ele,linedef);
  ReadLineDiameter(sxml,ele,linedef);
  ReadLineMassDenInAir(sxml,ele,linedef);
  ReadLineDepth(sxml,ele,linedef);
  ReadLineDamping(sxml,ele,linedef);
  ReadLineCan(sxml,ele,linedef);
  ReadLineCat(sxml,ele,linedef);
  ReadLineCdn(sxml,ele,linedef);
  ReadLineCdt(sxml,ele,linedef);
  ReadLineBreakTension(sxml,ele,linedef);
  ReadLineBending(sxml,ele,linedef);
  ReadLineContact(sxml,ele,linedef);
  ReadLineLength(sxml,ele,linedef);
  ReadLineSegments(sxml,ele,linedef);
  ReadLineOutputFlags(sxml,ele,linedef);
}

//==============================================================================
/// Check if the output flag is in the list of possibilities.
//==============================================================================
void ILineBase::CheckChannels(JXml* sxml,TiXmlElement* eleLine) {
  std::string function="CheckChannels";

  bool equals=false;
  std::string chandef=OutChannels;
  std::string chaninp=Channels;

  for(unsigned i=0; i<chaninp.length(); i++) { //for each input channels insert by user
    for(unsigned j=0; j<chandef.length(); j++) { //for each char of nodes
      if(chandef[j]==chaninp[i]) { //If both of them are equals
        equals=true;
        break;
      }
    }
    if(!equals)Run_Exceptioon(fun::PrintStr("Value \'%c\' in <ouputsFlags> is not allowed.",chaninp[i]));
    equals=false;
  }
}

//*******************************************************************************
//****************************** ILine Section ***********************************
//*******************************************************************************

// here is the new numbering scheme (N segments per line)
//   [connect (node 0)]  --- segment 0 --- [ node 1 ] --- seg 1 --- [node2] --- ... --- seg n-2 --- [node n-1] --- seg n-1 ---  [connect (node N)]

//==============================================================================
/// Constructor
//==============================================================================
ILine::ILine(JLog2* log):Log(log) {
  Reset();
  Qslines=new IQSlines(log);
  ClassName="ILine";
}
//==============================================================================
/// Destructor.
//==============================================================================
ILine::~ILine() {
  Log=NULL;
  delete Qslines;
  Reset();
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void ILine::Reset() {
  Connections.clear();
  ConnectionCount=0; // total Idl of IConnection objects
  FairCount=0;       // Number of fairlead connections
  AnchCount=0;       // Number of anchor connections
  ConnCount=0;       // Number of "connect" connections
  UseWaves=false;    // start off with wave kinematics disabled.  Can be enabled after initial conditions are found and wave kinematics are calculated
  StartIndex=0;
  ConnectFlag=false;
  FairFlag=false;
  SvOutputLine=false;
  SvOutputNode=false;
  BodyId=NULL;
  FileName="";
  Env=NULL;
  StartNode=NULL;
  EndNode=NULL;
  Qslines=NULL;
  Waves=NULL;
  BkTension=0.0;
  Disabled=false;
  Broken=false;
  BrokenNode=UINT_MAX;
  BrokenSeg=UINT_MAX;
  WarnedICBreak=false;
  DragScale=1.0;
  CIsDampingRatio=false;
  CDampingRatio=0.0;
  DtOut=0.0;
  Zmin=0;
  Depth=DBL_MAX;
  DirOut="";
}

//==============================================================================
/// Allocates memory of vectors
//==============================================================================
void ILine::AllocateMemoryVectors() {
  // =============== size vectors =========================
  R.resize(N+1 ,TDouble3(0)); //< node positions [i][x/y/z]
  Rd.resize(N+1,TDouble3(0)); //< node velocities [i][x/y/z]
  Q.resize(N+1 ,TDouble3(0)); //< unit tangent vectors for each node

  // forces
  T.resize(N,TDouble3(0));  // line tensions
  Td.resize(N,TDouble3(0));   // line damping forces
  //  Tmag.resize(N,0.0);        // segment tension magnitudes << hardly used
  W.resize(N+1,TDouble3(0));  // node weights

  Dp.resize(N+1,TDouble3(0));    // node drag (transverse)
  Dq.resize(N+1,TDouble3(0));    // node drag (axial)
  Ap.resize(N+1,TDouble3(0));    // node added mass forcing (transverse)
  Aq.resize(N+1,TDouble3(0));    // node added mass forcing (axial)
  B.resize(N+1,TDouble3(0));    // node bottom contact force
  Bm.resize(N+1,TDouble3(0));  // node bending force
  Fnet.resize(N+1,TDouble3(0));  // total force on node
  Fvel.resize(N+1,TDouble3(0));  // fluid vel

  S.resize(N+1,TMatrix3d(0));  // inverse mass matrices (3x3) for each node
  M.resize(N+1,TMatrix3d(0));  // mass matrices (3x3) for each node

  L.resize(N,0.0);       // line unstretched segment lengths
  Lstr.resize(N,0.0);     // stretched lengths
  Ldstr.resize(N,0.0);     // rate of stretch
  V.resize(N,0.0);      // volume?

  Zeta.resize(N+1,0.0);          // wave elevation above each node
  F.resize(N+1,0.0);   // fixed 2014-12-07  // VOF scalar for each NODE (mean of two half adjacent segments) (1=fully submerged,0=out of water)
  U.resize(N+1,TDouble3(0));     // wave velocities
  Ud.resize(N+1,TDouble3(0));   // wave accelerations
}

//==============================================================================
/// Copy the parameters from ILineBase.
//==============================================================================
void ILine::CopyFrom(const ILineBase* linedef){
  D=linedef->D;
  E=linedef->E;
  Ea=linedef->Ea;
  C=linedef->C;
  Can=linedef->Can;
  Cat=linedef->Cat;
  Cdn=linedef->Cdn;
  Cdt=linedef->Cdt;
  Channels=linedef->Channels;
  MassDenInAir=linedef->MassDenInAir;
  Depth=linedef->Depth;
  BkTension=linedef->BkTension;
  BreakNodeFirst=linedef->BreakNodeFirst;
  BreakNodeLast=linedef->BreakNodeLast;
  UseBending=linedef->UseBending;
  BendStiff=linedef->BendStiff;
  UseContact=linedef->UseContact;
  UnstrLen=linedef->UnstrLen;
  Pretension=linedef->Pretension;
  N=linedef->N;
  FreeLinearValue(EaTime);        EaTime=CloneLinearValue(linedef->EaTime);
  FreeLinearValue(ETime);         ETime=CloneLinearValue(linedef->ETime);
  FreeLinearValue(CTime);         CTime=CloneLinearValue(linedef->CTime);
  FreeLinearValue(CdnTime);       CdnTime=CloneLinearValue(linedef->CdnTime);
  FreeLinearValue(CdtTime);       CdtTime=CloneLinearValue(linedef->CdtTime);
  FreeLinearValue(BendStiffTime); BendStiffTime=CloneLinearValue(linedef->BendStiffTime);
  FreeLinearValue(BkTensionTime); BkTensionTime=CloneLinearValue(linedef->BkTensionTime);
}

//==============================================================================
/// Applies line parameters that vary with time.
//==============================================================================
void ILine::ApplyVariableLineValues(double time){
  bool stiffnesschanged=false;
  if(EaTime){
    Ea=EaTime->GetValue(time);
    if(Ea<=0)Run_Exceptioon(fun::PrintStr("Variable <ea> must be greater than zero (line=%d, t=%g).",Idl,time));
    if(A!=DBL_MAX && A>0)E=Ea/A;
    stiffnesschanged=true;
  }
  if(ETime){
    E=ETime->GetValue(time);
    if(E<=0)Run_Exceptioon(fun::PrintStr("Variable <e> must be greater than zero (line=%d, t=%g).",Idl,time));
    if(A!=DBL_MAX && A>0)Ea=E*A;
    stiffnesschanged=true;
  }
  if(CTime){
    const double cvalue=CTime->GetValue(time);
    CIsDampingRatio=(cvalue<0);
    if(CIsDampingRatio){
      CDampingRatio=-cvalue;
      C=CDampingRatio*UnstrLen/N*sqrt(E*Rho);
    }
    else C=cvalue/A;
  }
  else if(CIsDampingRatio && stiffnesschanged)
    C=CDampingRatio*UnstrLen/N*sqrt(E*Rho);
  if(CdnTime){
    Cdn=CdnTime->GetValue(time)*DragScale;
    if(Cdn<0)Run_Exceptioon(fun::PrintStr("Variable <cdn> must be zero or positive (line=%d, t=%g).",Idl,time));
  }
  if(CdtTime){
    Cdt=CdtTime->GetValue(time)*DragScale;
    if(Cdt<0)Run_Exceptioon(fun::PrintStr("Variable <cdt> must be zero or positive (line=%d, t=%g).",Idl,time));
  }
  if(BendStiffTime){
    BendStiff=BendStiffTime->GetValue(time);
    UseBending=(BendStiff>0);
  }
  if(BkTensionTime){
    BkTension=BkTensionTime->GetValue(time);
    if(BkTension<0)Run_Exceptioon(fun::PrintStr("Variable <breaktension> must be zero or positive (line=%d, t=%g).",Idl,time));
  }
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void ILine::LoadXml(JXml* sxml,const std::string& place,TiXmlElement* eleL,const unsigned lineid,std::vector<IConnection*> connects,ILineBase* linedef) {
  std::string function="LoadXml";
  //TiXmlNode* node=sxml->GetNode(place,false);
  //if(!node)Run_Exceptioon("Cannot find the element \'"+place+"\'.");
  if(!eleL)Run_Exceptioon("Cannot find the element \'"+place+"\'.");
  ReadXml(sxml,place,eleL,lineid,connects,linedef);
}

//==============================================================================
/// Returns XML format options handled by ILine.
//==============================================================================
std::string ILine::GetXmlFormat(){
  std::string fmt=R"xml(
<!-- --------------------------------------------------------------------------- -->
<!-- *** Mooring lines structure in <moordynplus>.<lines>.					         *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <linedefault/> %Defines shared default properties for all lines.
    <line/> %Defines each line (one or more) with its own properties and connections.
</moordynplus>
)xml";

  fmt+=ILineBase::GetXmlFormat();

  fmt+=R"xml(
<!-- --------------------------------------------------------------------------- -->
<!-- *** Mooring line definition in <moordynplus>.<lines>.<line>.	           *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <lines>
        <!-- Body-to-anchor line. Exactly two active connection elements are required. -->
        <line>
            <vessel bodyref="45" x="-0.5" y="0.0" z="-2.0" comment="Fairlead linked to body." units_comment="m"/>
            <fix x="-0.5" y="0.0" z="-2.50" comment="Fixed anchor." units_comment="m"/>
        </line>

        <!-- Body-to-body line. Exactly two active connection elements are required. -->
        <line>
            <vessel bodyref="45" x="-0.5" y="0.0" z="-2.0" comment="Fairlead linked to body." units_comment="m"/>
            <vessel bodyref="50" x="0.5" y="0.0" z="-2.50" comment="Fairlead linked to body." units_comment="m"/>
        </line>

        <!-- Connect-to-connect line. Exactly two active connection elements are required. -->
        <line>
            <connect conref="0" comment="Connect connection."/>
            <connect conref="1" comment="Connect connection."/>
        </line>

        <!-- Body-to-connect line. Exactly two active connection elements are required. -->
        <line>
            <vessel bodyref="45" x="-0.5" y="0.0" z="-2.0" comment="Fairlead linked to body." units_comment="m"/>
            <connect conref="1" comment="Connect connection."/>
        </line>

        <!-- Connect-to-fix line. Exactly two active connection elements are required. -->
        <line>
            <connect conref="1" comment="Connect connection."/>
            <fix x="-0.5" y="0.0" z="-2.5" comment="Fixed anchor." units_comment="m"/>
        </line>

        <!-- Calculate Z-position automatically. It will set the Z-coordinate based on the floor (WaterDepth/depth/floorgeo). -->
        <line>
            <vessel bodyref="45" x="-0.5" y="0.0" z="-2.0" comment="Fairlead linked to body." units_comment="m"/>
            <fix x="-0.5" y="0.0" z="auto" comment="Fixed anchor." units_comment="m"/> %Use z="auto" to set the Z-coordinate based on the floor.
        </line>

        <!-- Line with local material and drag overrides. -->
        <line>
            <vessel bodyref="50" x="-0.55" y="0" z="-2.0" comment="Fairlead linked to body ref=50." units_comment="m"/>
            <fix x="-0.5" y="0.0" z="-2.5" comment="Fixed anchor." units_comment="m"/>
            <depth value="0.5" comment="Per-line water depth override when floorgeo is not used." units_comment="m"/>
            <length value="1.2" comment="Unstretched length." units_comment="m"/>
            <segments value="24" comment="Number of line segments."/>
            <ea value="3.1e3" comment="Per-line stiffness override. Define only <ea> or <e>." units_comment="N"/>
            <diameter value="2.956e-3" comment="Per-line diameter override." units_comment="m"/>
            <cdn value="1.8" comment="Per-line transverse drag coefficient override."/>
            <cdt value="0.08" comment="Per-line tangential drag coefficient override."/>
        </line>

        <!-- Shared dynamic connection and pretension instead of length.-->
        <line>
            <vesselconnection bodyref="45" x="0.7" y="0.0" z="-2.0" comment="Fairlead linked to body ref=45." units_comment="m"/>
            <connect conref="1" comment="Reference to a shared dynamic connection in <connects>."/>
            <pretension value="10" comment="Alternative to <length>; computes unstretched length from target axial tension." units_comment="N"/>
            <segments value="10" comment="Number of line segments."/>
        </line>

        <!-- Disable output data for a line.-->
        <line savedata="false">
            <vesselconnection bodyref="45" x="0.7" y="0.0" z="-2.0" comment="Fairlead linked to body ref=45." units_comment="m"/>
            <connect conref="1" comment="Reference to a shared dynamic connection in <connects>."/>
            <pretension value="10" comment="Alternative to <length>; computes unstretched length from target axial tension." units_comment="N"/>
            <segments value="10" comment="Number of line segments."/>
        </line>

        <!-- Disable bottom contact for one line.-->
        <line>
            <connect conref="1" comment="Reference to a shared dynamic connection in <connects>."/>
            <fixconnection x="0.7" y="0.0" z="-2.5" comment="Fixed anchor." units_comment="m"/>
            <length value="0.45" comment="Unstretched length." units_comment="m"/>
            <contact activate="false" comment="Disable bottom contact only for this line."/>
        </line>

        <!-- Bathymetry-aware anchor, bending and break tension. -->
        <line savedata="true">
            <vesselconnection bodyref="50" x="-0.75" y="0" z="-2.0" comment="Fairlead linked to body ref=50." units_comment="m"/>
            <fixconnection x="1.25" y="0.0" z="auto" comment="z=auto uses floorgeo/bathymetry when available." units_comment="m"/>
            <length value="1.6" comment="Unstretched length." units_comment="m"/>
            <segments value="32" comment="Number of line segments."/>
            <bending value="1.0e6" comment="Per-line bending stiffness override." units_comment="N*m^2"/>
            <breaktension value="500" firstnode="1" lastnode="31" comment="Break tension and active node range." units_comment="N"/>
            <outputFlags value="tbsdm" comment="Save tension, bottom contact, strain, strain rate and bending force."/>
        </line>
    </lines>
</moordynplus>
)xml";
  fmt+=ILineBase::GetXmlFormatVariableValues();
  return fmt;
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void ILine::ReadXml(JXml* sxml,const std::string& place_in,TiXmlElement* eleLine,const unsigned lineid,std::vector<IConnection*> connects,ILineBase* linedef) {
  std::string function="ReadXml";
  std::string place=place_in;

  Idl=lineid; // stores a secuencial Number of lines in the program for each body

  sxml->CheckElementNames(eleLine,false,"ea e diameter massDenInAir ba can cat cdn cdt breaktension bending contact outputFlags length pretension segments depth *fix *fixconnection *vessel *vesselconnection *connect");

  //-If there is line tag
  if(eleLine) {
    //-If exists,then overwrites the default parameters
    ReadLineProps(sxml,eleLine,linedef);

    //-Checks if the output Channels are right
    CheckChannels(sxml,eleLine);

    //-Stores the elements of the line
    SvOutputLine=sxml->GetAttributeBool(eleLine,"savedata",true,true);
    SvOutputNode=SvOutputLine && (Channels.length()>=1) && Channels[0]!='-';

    //-Reads the connections of the ILine
    std::vector<IConnection*> connections_temp;
    ConnectionCount=0;
    TiXmlElement* ele=eleLine->FirstChildElement();
    while(ele && ConnectionCount<=2){
      const std::string elename=ele->Value();
        if(elename.length()>2 && (fun::StrLower(elename.substr(0,3))=="fix") && sxml->CheckElementActive(ele)){
        IConnection* c=new IAnchor(Log);
        c->LoadXml(sxml,place,ele,(unsigned)connections_temp.size());//Build Fix IConnection
        connections_temp.push_back(c); //Pointer to Fix connection
        AnchCount++; ConnectionCount++;
      }else if(elename.length()>5 && (fun::StrLower(elename.substr(0,6))=="vessel") && sxml->CheckElementActive(ele)){
        IConnection* c=new IFairlead(Log);
        c->LoadXml(sxml,place,ele,(unsigned)connections_temp.size()); //Build VesselConnection
        connections_temp.push_back(c); //Pointer to Vessel connection
        FairFlag=true; FairCount++; ConnectionCount++;
      }else if(elename.length()>6 && (fun::StrLower(elename)=="connect") && sxml->CheckElementActive(ele)){
        if(connects.size()>0) {
          IConnection* c=SearchConnect(sxml->GetAttributeInt(ele,"conref",false),connects);
          connections_temp.push_back(c);
          ConnectFlag=true; ConnCount++;  ConnectionCount++;
        }else Run_Exceptioon("There are no \'connect\' connections declared. Define the section \'<connects>\' .");
      }
      ele=ele->NextSiblingElement();
    }

    //-Stores the number of connections read
    ConnectionCount=(unsigned)connections_temp.size();
    if(ConnectionCount!=2) Run_Exceptioon(fun::PrintStr("Only 2 connections are allowed. Found: %d (line=%d)",ConnectionCount,Idl));
    ConfigLine(connections_temp);

    if(UnstrLen==DBL_MAX && Pretension==DBL_MAX)
      Run_Exceptioon(fun::PrintStr("Define <length> or <pretension> for line %d.",Idl));

    connections_temp.clear();
  }
}
//==============================================================================
/// Configures the start and end IConnection
//==============================================================================
void ILine::ConfigLine(vector<IConnection*> connections){
  std::string function="ConfigLine";
  IConnection* con0=connections[0];
  IConnection* con1=connections[1];
  StartNode=NULL;
  EndNode=NULL;

  if(con0->IsVessel() && !con1->IsVessel()) {
    StartNode=con1;
    EndNode=con0;
  }
  else if(con1->IsVessel() && !con0->IsVessel()) {
    StartNode=con0;
    EndNode=con1;
  }
  else if(con0->IsFixed() && !con1->IsFixed()) {
    StartNode=con0;
    EndNode=con1;
  }
  else if(con1->IsFixed() && !con0->IsFixed()) {
    StartNode=con1;
    EndNode=con0;
  }
  else {
    if(con0->GetZ()<=con1->GetZ()) { StartNode=con0; EndNode=con1; }
    else                           { StartNode=con1; EndNode=con0; }
  }

  if(!StartNode || !EndNode) Run_Exceptioon(fun::PrintStr("A connection is missing (line=%d)",Idl));
  //-Sets the id number of connection
  //StartNode->SetId(0);
  //EndNode->SetId(1);

  //-Sets the node position
  StartNode->SetNode(0);
  EndNode->SetNode(N);
  //-Stores the Connections
  Connections.clear();
  Connections.push_back(StartNode); //assign Start IConnection to the array
  Connections.push_back(EndNode);   //assign End IConnection to the array
}

//====================================================================================
/// Checks if the connect IConnection selected in Lines was configurated previously
//====================================================================================
IConnection* ILine::SearchConnect(const unsigned ref,std::vector<IConnection*> connects){
  std::string function="SearchConnect";
  IConnection* conn=NULL;

  for(unsigned c=0;c<connects.size()&&!conn;c++)
    if(connects[c]->GetRef()==ref)conn=connects[c];

  if(!conn)Run_Exceptioon("The connect with ref: "+fmdp::ToString(ref)+" is missing in <connects>." );

  return (conn);
}

//==============================================================================
/// Computes unstretched length from the target initial pretension.
//==============================================================================
void ILine::ApplyPretensionLength() {
  if(Pretension==DBL_MAX)return;
  if(Pretension<0)Run_Exceptioon(fun::PrintStr("The pretension must be zero or positive (line=%d).",Idl));
  if(!StartNode || !EndNode)Run_Exceptioon(fun::PrintStr("Cannot compute pretension without two connections (line=%d).",Idl));

  const double dx=StartNode->GetX()-EndNode->GetX();
  const double dy=StartNode->GetY()-EndNode->GetY();
  const double dz=StartNode->GetZ()-EndNode->GetZ();
  const double distance=sqrt(dx*dx+dy*dy+dz*dz);
  if(!std::isfinite(distance))
    Run_Exceptioon(fun::PrintStr("Cannot compute pretension with non-finite connection positions (line=%d).",Idl));
  if(distance<=0)Run_Exceptioon(fun::PrintStr("Cannot compute pretension with zero distance between connections (line=%d).",Idl));

  double ea=Ea;
  if(ea==DBL_MAX) {
    if(E==DBL_MAX || D==DBL_MAX)Run_Exceptioon(fun::PrintStr("Cannot compute pretension length without <ea> or <e> and <diameter> (line=%d).",Idl));
    const double area=PI/4.*D*D;
    ea=E*area;
  }
  if(ea<=0)Run_Exceptioon(fun::PrintStr("The axial stiffness must be greater than zero to compute pretension (line=%d).",Idl));

  //-Calculates the unstretched length from the target pretension
  UnstrLen=distance/(1.0+Pretension/ea);

  if(Debug) {
    Log->Printf("Line %u pretension: target=%g [N], distance=%g [m], unstretched length=%g [m], EA=%g [N]",
      Idl,Pretension,distance,UnstrLen,ea);
    Log->Printf("Connections: StartNode=(%g,%g,%g) EndNode=(%g,%g,%g)",
      StartNode->GetX(), StartNode->GetY(), StartNode->GetZ(), EndNode->GetX(), EndNode->GetY(), EndNode->GetZ());
  }
}

//==============================================================================
/// Checks if the input parameters are into the range
//==============================================================================
void ILine::CheckInputParameters() {
  std::string function="CheckInputParameters";

  if(!StartNode || !EndNode)
    Run_Exceptioon(fun::PrintStr("The line needs two valid connections (line=%d).",Idl));
  if(!N)
    Run_Exceptioon(fun::PrintStr("The number of line segments must be greater than zero (line=%d).",Idl));
  if(D==DBL_MAX || D<=0 || !fmdp::IsFinite(D))
    Run_Exceptioon(fun::PrintStr("The line diameter must be greater than zero (line=%d).",Idl));
  if(MassDenInAir==DBL_MAX || MassDenInAir<=0 || !fmdp::IsFinite(MassDenInAir))
    Run_Exceptioon(fun::PrintStr("The line massDenInAir must be greater than zero (line=%d).",Idl));
  if((Ea==DBL_MAX && E==DBL_MAX) || (Ea!=DBL_MAX && Ea<=0) || (E!=DBL_MAX && E<=0))
    Run_Exceptioon(fun::PrintStr("Define a positive <ea> or <e> for the line (line=%d).",Idl));
  if(Ea!=DBL_MAX && E!=DBL_MAX && A==DBL_MAX)
    Run_Exceptioon(fun::PrintStr("Only one of <ea> or <e> should be defined before line setup (line=%d).",Idl));

  //-Checks distance between 2 points
  const double dx=StartNode->GetX()-EndNode->GetX();
  const double dy=StartNode->GetY()-EndNode->GetY();
  const double dz=StartNode->GetZ()-EndNode->GetZ();
  const double distance=sqrt(dx*dx+dy*dy+dz*dz); //distance between nodeAnch and nodeFair
  const double tol=max(1e-9,distance*1e-9);

  //-Checks the input parameters
  if(UnstrLen<=0)
    Run_Exceptioon(fun::PrintStr("The unstretched length must be greater than zero (line=%d).",Idl));
  if(Pretension==DBL_MAX && UnstrLen+tol<distance)
    Log->PrintfWarning(fun::PrintStr("The unstretched length should be at least of %g m (line=%d).",distance,Idl).c_str());
  if(BreakNodeFirst>N)
    Run_Exceptioon(fun::PrintStr("The first break node %u is out of range (line=%d).",BreakNodeFirst,Idl));
  if(BreakNodeLast!=UINT_MAX && BreakNodeLast<BreakNodeFirst)
    Run_Exceptioon(fun::PrintStr("The last break node %u is lower than the first break node %u  (line=%d).",BreakNodeLast,BreakNodeFirst,Idl));
  if(UseBending && BendStiff<=0)
    Run_Exceptioon(fun::PrintStr("The bending stiffness must be greater than zero when bending is enabled (line=%d).",Idl));

}

//==============================================================================
/// Returns a pointer to Connections by type
//==============================================================================
std::vector<IConnection*> ILine::GetConnections(const TpConnection type)const{
  std::vector<IConnection*> conns;
  for(unsigned c=0; c<ConnectionCount; c++) {
    if(Connections[c]->GetType()==type) {
      conns.push_back(Connections[c]);
    }
  }
  return conns;
}

//==============================================================================
/// Returns the array of Connections by type
//==============================================================================
std::vector<IConnection*> ILine::GetFairs(const unsigned ref)const{
  std::vector<IConnection*> conns;
  for(unsigned c=0; c<ConnectionCount; c++) {
    if( (Connections[c]->IsVessel())
      &&(Connections[c]->GetRef()==ref) ) {
      conns.push_back(Connections[c]);
    }
  }
  return conns;
}

//==============================================================================
/// Returns a pointer to Connecs connect
//==============================================================================
std::vector<IConnection*> ILine::GetConnConnects()const{
  std::vector<IConnection*> conns;
  for(unsigned c=0; c<ConnectionCount; c++) {
    if(Connections[c]->IsConnect()) {
      conns.push_back(Connections[c]);
    }
  }
  return conns;
}

//==============================================================================
/// Returns the number of Connects by reference
//=============================================================================
unsigned ILine::GetNConns(unsigned ref)const{
  std::vector<IConnection*> conns=GetConnConnects();
  int nc=0;
  for(unsigned c=0; c<conns.size(); c++) {
    if(conns[c]->GetRef()==ref) nc++;
  }
  return nc;
}

//==============================================================================
/// Returns the "Connects" by reference
//==============================================================================
std::vector<IConnection*> ILine::GetConnConnects(unsigned ref) const{
  std::vector<IConnection*> conns;
  for(unsigned c=0; c<ConnectionCount; c++) {
    if(Connections[c]->GetRef()==ref) conns.push_back(Connections[c]);
  }
  return conns;
}

//==============================================================================
/// Check if the relationship between dtM, line discretization and stiffness is right
//==============================================================================
double ILine::EstimateDtM(double time){
  if(!Env || !N || UnstrLen<=0 || A<=0 || Rho<=0)return DBL_MAX;

  constexpr double safety_factor=30.0; // Number of time steps per highest line period.
  const double mu_line=Rho*A; // Inertial line mass per length [kg/m].
  const double mu_axial=std::max(mu_line+std::max(0.0,Cat)*Env->GetRho_w()*A,1e-12);
  //-Axial time step estimation
  double ecur=E;
  double eacur=Ea;
  if(EaTime){     eacur=EaTime->GetValue(time);  ecur=eacur/A; }
  else if(ETime){ ecur=ETime->GetValue(time);    eacur=ecur*A; }
  if(eacur<=0 || ecur<=0)Run_Exceptioon(fun::PrintStr("Variable line stiffness must be greater than zero (line=%d, t=%g).",Idl,time));
  const double wn_axial=((2.0*N)/UnstrLen)*sqrt(eacur/mu_axial);
  const double fn_axial=fmdp::RadToHertz(wn_axial);
  const double dtaxial=(fn_axial>0? 1.0/(fn_axial*safety_factor): DBL_MAX);

  //-Bending time step estimation
  double dtbend=DBL_MAX;
  const double bendcur=(BendStiffTime? BendStiffTime->GetValue(time): (UseBending? BendStiff: 0.0));
  if(bendcur>0) {
    //-Use the highest continuous bending wavenumber resolved by the segment length.
    const double lseg=UnstrLen/double(N);
    const double mu_bend=std::max(mu_line+std::max(0.0,Can)*Env->GetRho_w()*A,1e-12);
    const double wn_bend=(PI*PI/(lseg*lseg))*sqrt(bendcur/mu_bend);
    const double fn_bend=fmdp::RadToHertz(wn_bend);
    if(fn_bend>0)dtbend=1.0/(fn_bend*safety_factor);
  }

  //-Contact time step estimation
  double dtbottom=DBL_MAX;
  if(UseContact){
    const double lseg=UnstrLen/double(N);
    const double mnode=std::max((mu_line+std::max(0.0,Can)*Env->GetRho_w()*A)*lseg,1e-12);
    const double kbot=std::max(0.0,Env->GetKb())*D*lseg;
    const double cbot=std::max(0.0,Env->GetCb())*D*lseg;
    if(kbot>0){
      const double fn_bot=fmdp::RadToHertz(sqrt(kbot/mnode));
      if(fn_bot>0)dtbottom=std::min(dtbottom,1.0/(fn_bot*safety_factor));
    }
    if(cbot>0)dtbottom=std::min(dtbottom,0.5*mnode/cbot);
  }
  //-Return the minimum time step estimation
  return std::min(std::min(dtaxial,dtbend),dtbottom);
}

//==============================================================================
/// Check if the relationship between dtM, line discretization and stiffness is right
//==============================================================================
void ILine::CheckDtMRelationship() {
  const double dtini=Env->GetDtM0();
  const double dtnew=EstimateDtM(0.0);
  if(dtnew==DBL_MAX)return;

  if(Debug) {
    Log->Printf("Line %u dtM auto: dtmax=%g dtini=%g N=%u L=%g",
      Idl,dtini,dtnew,N,UnstrLen);
  }
  if(dtnew<dtini*1e-4)
    Log->PrintfWarning("Line %u automatic dtM estimate is very small: %g s (requested max dtM=%g s). Bending/contact stiffness may make the simulation slow.",Idl,dtnew,dtini);
}

//==============================================================================
///  Makes the setup for this ILine. Initializes this and creates output file
//==============================================================================
void ILine::Setup(std::string& dir,IEnvironment* env_in,IWaves* waves_in
  ,IBody* body_in) {
  Env=env_in;
  BodyId=NULL;
  Waves=waves_in;
  DirOut=dir;
  //-If this line is connected to a body
  if(body_in)BodyId=body_in->GetPtrRef();

  if(Env->GetUseFloorGeo()){
    if(Depth==DBL_MAX && Env->GetDepth()!=DBL_MAX)
      Depth=Env->GetDepth();
  }
  else{
    ConfigDepth(env_in,body_in);
    Zmin=(Env->GetFreeSurface()-(Depth)); ///<Gets the minimum position at z for contacts with ground
  }

  if(!N)
    Run_Exceptioon(fun::PrintStr("The number of line segments must be greater than zero (line=%d).",Idl));
  if(D==DBL_MAX || D<=0 || !fmdp::IsFinite(D))
    Run_Exceptioon(fun::PrintStr("The line diameter must be greater than zero (line=%d).",Idl));
  if(MassDenInAir==DBL_MAX || MassDenInAir<=0 || !fmdp::IsFinite(MassDenInAir))
    Run_Exceptioon(fun::PrintStr("The line massDenInAir must be greater than zero (line=%d).",Idl));
  if(Ea==DBL_MAX && E==DBL_MAX)
    Run_Exceptioon(fun::PrintStr("Define <ea> or <e> for the line (line=%d).",Idl));

  A=(PI/4.*D*D); //<Area

  // ================== set up properties ===========

  if(Waves)UseWaves=true;

  //-Configures ILine parameters
  Rho=MassDenInAir/A;
  if     (E==DBL_MAX) E =Ea/A; //<Stiffness per area (Young's modulus) [N/m^2]
  else if(Ea==DBL_MAX)Ea=E *A; //<Stiffness of the line; product of elasticity modulus and cross-sectional area [N]

  //-Connection setup resolves automatic Z coordinates before pretension needs the end distance.
  ApplyPretensionLength();

  //-Checks for input parameters and consistency of the line configuration
  CheckInputParameters();

  const double temp_c=C; //Stores BA/-Zeta – the line internal damping (Ns)
  C=C/A;

  if(Env->GetDtMauto()) CheckDtMRelationship();
  AllocateMemoryVectors();

  //- Sets the wave elevation at the free surface
  std::fill(Zeta.begin(),Zeta.end(),Env->GetFreeSurface());

  //- Automatic internal damping option (if negative BA provided,as damping ratio)
  CIsDampingRatio=(temp_c<0);
  if(CIsDampingRatio) {
    CDampingRatio=-temp_c;
    C=CDampingRatio*UnstrLen/N*sqrt(E*Rho);   // Rho=w/A
  }

  for(unsigned i=0; i<N; i++) {
    L[i]=UnstrLen/double(N);  // distribute line length evenly over segments
    V[i]=L[i]*0.25*PI*D*D;
  }
}

//==============================================================================
/// Initialize wave parameters for no waves situation
//==============================================================================
void ILine::SetupWaves(double* Ucurrent_in,float dt_in) {
  Ucurrent=Ucurrent_in;
  WaveDT=dt_in; // new variable for wave time step (should be same as WaveDT I think...)

  if(Env->GetWaveKin()>0) Log->PrintWarning("Dummy function called when waves are supposed to be enabled!");

  Nw=0; // use no components since not worrying about wave kinematics
  Nt=2; // this is a new variable containing the Number of wave time steps to be calculated

  WGNC_Fact=1.0;
  S2Sd_Fact=1.0;
  // resize the new time series vectors
  zetaTS.resize(N+1,vector<double>(Nt,0.));
  FTS.resize(N+1,vector<double>(Nt,0.));
  UTS.resize(N+1,vector<vector< double>>(Nt,vector<double>(3,0.)));
  UdTS.resize(N+1,vector<vector< double>>(Nt,vector<double>(3,0.)));
  tTS.resize(Nt,0.);
}

//==============================================================================
/// Get ICs for line using quasi-static approach
//==============================================================================
void ILine::Initialize(double* X) {
  std::string function="Initialize";

  // set end node positions and velocities from connect objects
  StartNode->GetConnectState(R[0],Rd[0]);
  EndNode->GetConnectState(R[N],Rd[N]);

  //  cout << "IT: " << Zmin << ";  X= "<< R[0].x<< " ; Y= "<< R[0].y << " ; Z= "<< R[0].z << "-I: " <<0 <<endl ;
  if(!Env->GetUseFloorGeo() && -(Depth)>R[0].z)
    Run_Exceptioon(fun::PrintStr("The depth is less than the anchor Z-position (line=%d)",Idl));

  // try to calculate initial line profile using catenary routine (from FAST v.7)
  // note: much of this function is adapted from the FAST source code
  //*
  // input variables for the Catenary function
  const double XF=sqrt(std::pow(std::abs((R[N].x-R[0].x)),2.0)+std::pow(std::abs((R[N].y-R[0].y)),2.0)); // quasi-static body line coordinate system (vertical plane with corners at anchor and fairlead)
  const double Zdist=R[N].z-R[0].z;
  const double ZF=std::abs(Zdist);
  const double Zsign=(Zdist<0? -1.0: 1.0);
  const double W=((Rho-Env->GetRho_w())*A)*(Env->GetGMagnitude());
  const double CB=0.;
  const double Tol=0.00001;
  const double Distance=sqrt(XF*XF+ZF*ZF);
  const double DistTol=max(Tol,Distance*1e-9);

  if(Pretension==DBL_MAX && UnstrLen+DistTol<Distance)
    Log->PrintfWarning("The unstretched length of the line %u should be at least of %gm.",Idl,Distance);

  vector<double> snodes(N+1,0.0);             // locations of line nodes along line length-evenly distributed here
  for(unsigned i=1; i<=N; i++) { snodes[i]=snodes[i-1]+L[i-1]; }
  snodes[N]=UnstrLen;                 // double check to ensure the last node does not surpass the line length

  // output variables
  double HF,VF,HA,VA,COSPhi,SINPhi;
  vector<double> Xl(N+1,0.0); // x location of line nodes
  vector<double> Zl(N+1,0.0);
  vector<double> Te(N+1,0.0);

  // For now, we will just check if both ends are connected (which is the case for connect-connect) and if so,
  // skip the catenary calculation and just do linear spacing.
  // We will also skip the catenary calculation if the distance between the endpoints is very close to the unstretched length
  // (since in that case the solution is basically a straight line and the catenary solution can be ill-conditioned).
  const bool linearic=((StartNode->IsConnect() && EndNode->IsConnect()) || UnstrLen<=Distance+DistTol);

  if(XF==0.0) {  // if the current body line is exactly vertical; thus, the solution below is ill-conditioned because the orientation is undefined; so set it such that the tensions and nodal positions are only vertical
    COSPhi=0.0;
    SINPhi=0.0;
  }
  else {   // The current body line must not be vertical; use simple trigonometry
    COSPhi=(R[N].x-R[0].x)/XF;
    SINPhi=(R[N].y-R[0].y)/XF;
  }

  const int success=(linearic? -1: Qslines->Catenary(XF,ZF,UnstrLen,Ea,W,CB,Tol,&HF,&VF,&HA,&VA,N,snodes,Xl,Zl,Te,Idl));
  if(success >= 0) {  // assign the resulting line positions to the model
    for(unsigned i=1; i<N; i++) {
      R[i].x=R[0].x+Xl[i]*COSPhi;
      R[i].y=R[0].y+Xl[i]*SINPhi;
      R[i].z=R[0].z+Zl[i]*Zsign;
    }
  }
  else {  // otherwise just stretch the nodes between the endpoints linearly and hope for the best
    if(Debug)Log->Printf("Using linear node spacing for ILine %u.",Idl);
    for(unsigned i=1; i<N; i++) {
      R[i].x=R[0].x+(R[N].x-R[0].x)*(float(i)/float(N));
      R[i].y=R[0].y+(R[N].y-R[0].y)*(float(i)/float(N));
      R[i].z=R[0].z+(R[N].z-R[0].z)*(float(i)/float(N));
    }
  }
  // also assign the resulting internal node positions to the integrator initial state vector! (velocities leave at 0)
  for(unsigned i=1; i<N; i++) {
    const unsigned vidx=3*i-3;
    const unsigned pidx=3*N-3+vidx;
    X[pidx+0]=R[i].x; X[pidx+1]=R[i].y; X[pidx+2]=R[i].z; // positions
    X[vidx+0]=0.0;    X[vidx+1]=0.0;    X[vidx+2]=0.0;    // velocities=0
  }
  // now we need to return to the integrator for the dynamic relaxation stuff
  return;
}

//==============================================================================
/// Store the deoth for this line
//==============================================================================
void ILine::ConfigDepth(const IEnvironment* env,const IBody* b) {
  if (Depth==DBL_MAX) {
    if(env)Depth=env->GetDepth();
    if(b)  Depth=b->GetDepth()!=DBL_MAX?b->GetDepth():Depth;
  }
  if(Depth==DBL_MAX)Run_Exceptioon(fun::PrintStr("The depth for the line %d is missing.", Idl));
}

//==============================================================================
/// Smart (selective) function to get tension at any node including fairlead or anchor
/// (accounting for weight in these latter cases)
//==============================================================================
double ILine::GetNodeTen(unsigned n)const {
  double NodeTen=0.0;
  if (n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  const unsigned i=n;
  if (i==0 || i==N) NodeTen=sqrt(Fnet[i].x*Fnet[i].x+Fnet[i].y*Fnet[i].y+(Fnet[i].z+M[i].a11*(-Env->GetGMagnitude()))*(Fnet[i].z+M[i].a11*(-Env->GetGMagnitude())));
  else {
    tdouble3 Tmag_squared=(T[i]+T[i-1])*(T[i]+T[i-1])*0.25;  // take average of tension in adjacent segments
    NodeTen=sqrt(Tmag_squared.x+Tmag_squared.y+Tmag_squared.z);    //     previously used: NodeTen=0.5*(Tmag[i-1]+Tmag[i]); // should add damping in here too <<<<<<<<<<<<<
  }
  return NodeTen;
}

//==============================================================================
/// Function to return the position of any node along the line
//==============================================================================
tdouble3 ILine::GetNodePos(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return TDouble3(R[n].x,R[n].y,R[n].z);
}

//==============================================================================
/// Function to return the velocity of any node along the line
//==============================================================================
tdouble3 ILine::GetNodeVel(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return TDouble3(Rd[n].x,Rd[n].y,Rd[n].z);
}

//==============================================================================
/// Function to return the velocity of any node along the line
//==============================================================================
tdouble3 ILine::GetNodeForce(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return TDouble3(Fnet[n].x,Fnet[n].y,Fnet[n].z);
}

//==============================================================================
/// Function to return the bending force of any node along the line
//==============================================================================
tdouble3 ILine::GetNodeBendingForce(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return TDouble3(Bm[n].x,Bm[n].y,Bm[n].z);
}

//==============================================================================
/// Function to return the fluid velocity of any node along the line
//==============================================================================
tdouble3 ILine::GetNodeFluidVel(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return TDouble3(Fvel[n].x,Fvel[n].y,Fvel[n].z);
}

//==============================================================================
/// Function to get strain rate of each node
//==============================================================================
double ILine::GetNodeStrain(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  double strain=0;
  if     (n==0)strain=Ldstr[n  ]; //Set strain at the first node
  else if(n==N)strain=Ldstr[n-1]; //Set strain at the last node
  else
    strain=0.5*(Ldstr[n-1]+Ldstr[n]); // Set strain at intermediate nodes as average of adjacent segment strains
  return (strain);
}

//==============================================================================
/// FASTv7 style line tension outputs
//==============================================================================
void ILine::GetFASTtens(float* FairHTen,float* FairVTen,float* AnchHTen,float* AnchVTen){
  *FairHTen=float(sqrt(Fnet[N].x*Fnet[N].x+Fnet[N].y*Fnet[N].y));
  *FairVTen=float((Fnet[N].z+M[N].a11*(-Env->GetGMagnitude())));
  *AnchHTen=float(sqrt(Fnet[0].x*Fnet[0].x+Fnet[0].y*Fnet[0].y));
  *AnchVTen=float((Fnet[0].z+M[0].a11*(-Env->GetGMagnitude())));
}

//==============================================================================
/// Writes Forces and Mass into the vectors, which are passed how parameters
//==============================================================================
void ILine::GetAnchStuff(tdouble3& fnet,tmatrix3d& mass) {
  if(Broken && BrokenSeg==0) {
    fnet=TDouble3(0);
    mass=TMatrix3d(0);
  }
  else {
    fnet=Fnet[0];
    mass=M[0];
  }
}

//==============================================================================
/// Writes Forces and Mass into the vectors, which are passed how parameters
//==============================================================================
void ILine::GetFairStuff(tdouble3& fnet,tmatrix3d& mass) {
  if(Broken && BrokenSeg==N-1) {
    fnet=TDouble3(0);
    mass=TMatrix3d(0);
  }
  else {
    fnet=Fnet[N];
    mass=M[N];
  }
}

//==============================================================================
/// Returns the position (X,Y,Z) of one IConnection of this ILine
//==============================================================================
tdouble3 ILine::GetPositionOutput(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return R[n];
}

//==============================================================================
/// Returns the velocity (X,Y,Z)
//==============================================================================
tdouble3 ILine::GetVelocityOutput(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return Rd[n];
}

//==============================================================================
/// Returns the force (X,Y,Z)
//==============================================================================
tdouble3 ILine::GetForceOutput(unsigned n)const {
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  return TDouble3(Fnet[n].x,Fnet[n].y,Fnet[n].z);
}

//==============================================================================
/// Returns the Tension
//==============================================================================
double ILine::GetTensionOutput(unsigned n)const {
  return GetNodeTen(n);
}

//==============================================================================
/// Sets node fluid velocity
//==============================================================================
void ILine::SetNodeFluidVel(unsigned n,tdouble3 vel){
  if(n>N) Run_Exceptioon(fun::PrintStr("The node %d is out of range for the line %d.",n,Idl));
  Fvel[n]=vel;
}

//==============================================================================
/// Sets node fluid velocity
//==============================================================================
void ILine::SetNodeFluidVel(std::vector<tdouble3> vvel){
  if(vvel.size()!=N+1)
    Run_Exceptioon(fun::PrintStr("The fluid velocity vector size must be %u for the line %d (received %u).",N+1,Idl,unsigned(vvel.size())));
  Fvel=std::move(vvel);
}

//==============================================================================
/// Restores line status for restart.
//==============================================================================
void ILine::SetRestartState(bool disabled,bool broken,unsigned brokennode
  ,unsigned brokenseg,double timestep)
{
  Disabled=disabled;
  Broken=broken;
  BrokenNode=brokennode;
  BrokenSeg=brokenseg;
  TimeStep=timestep;
}

//==============================================================================
/// Function for boosting drag coefficients during IC generation
//==============================================================================
void ILine::ScaleDrag(double scaler) {
  if(CdnTime || CdtTime)DragScale*=scaler;
  if(!CdnTime)Cdn=Cdn*scaler;
  if(!CdtTime)Cdt=Cdt*scaler;
}

//==============================================================================
/// Computes discrete bending forces on nodes.
//==============================================================================
void ILine::ComputeBendingForces(){
  std::fill(Bm.begin(),Bm.end(),TDouble3(0));
  if(!UseBending || BendStiff<=0 || N<2)return;

  const double ltol=std::max(1e-9,(N? UnstrLen/double(N): UnstrLen)*1e-9);
  for(unsigned i=1;i<N;i++){
    if(Broken && (BrokenSeg==i-1 || BrokenSeg==i))continue;
    const double l0=std::max(Lstr[i-1],ltol);
    const double l1=std::max(Lstr[i  ],ltol);
    const double lmean=std::max(0.5*(l0+l1),ltol);
    const tdouble3 q0=(R[i  ]-R[i-1])*(1.0/l0);
    const tdouble3 q1=(R[i+1]-R[i  ])*(1.0/l1);
    const tdouble3 f=(q1-q0)*(BendStiff/(lmean*lmean));

    Bm[i  ]=Bm[i  ]+f;
    Bm[i-1]=Bm[i-1]-f*0.5;
    Bm[i+1]=Bm[i+1]-f*0.5;
  }
}

//==============================================================================
// This is the big function that updates the States
//==============================================================================
void ILine::DoRHS(const double* X,double* Xd,double time,double dt,bool icgen
  ,bool checkBreakTension,bool updateDerivatives) {
  std::string function="DoRHS";

  TimeStep=time;
  ApplyVariableLineValues(TimeStep);
  const double ltol=max(1e-9,(N? UnstrLen/double(N): UnstrLen)*1e-9);

  StartNode->GetConnectState(R[0],Rd[0]);
  EndNode->GetConnectState(R[N],Rd[N]);

  //-Set interior node positions and velocities
  for(unsigned i=1; i<N; i++) {
    const unsigned vidx=3*i-3;
    const unsigned pidx=3*N-3+vidx;

    R[i] =TDouble3(X[pidx+0],X[pidx+1],X[pidx+2]); // get positions
    Rd[i]=TDouble3(X[vidx+0],X[vidx+1],X[vidx+2]); // get velocities
  }
  //-Checks for non-finite states
  if(!fmdp::IsFinite(R) || !fmdp::IsFinite(Rd)) {
    for(unsigned i=0; i<=N; i++) {
      if(!fmdp::IsFinite(R[i]) || !fmdp::IsFinite(Rd[i])) {
        Run_Exceptioon(fun::PrintStr(
          "A non-finite state was detected in the line %d at node %u (t=%gs): R=(%g,%g,%g), Rd=(%g,%g,%g)."
          ,Idl,i,TimeStep,R[i].x,R[i].y,R[i].z,Rd[i].x,Rd[i].y,Rd[i].z));
      }
    }
    Run_Exceptioon(fun::PrintStr("A non-finite state was detected in the line %d (t=%gs).",Idl,TimeStep));
  }

  //-Calculate current (Stretched) segment lengths
  for(unsigned i=0; i<N; i++) {
    const tdouble3 lstr=(R[i+1]-R[i])*(R[i+1]-R[i]);
    const double lstr_squared=lstr.x+lstr.y+lstr.z;
    if(!fmdp::IsFinite(lstr_squared)) {
      Run_Exceptioon(fun::PrintStr("A non-finite stretched length was detected in segment %d in the line %d (t=%gs).",i,Idl,TimeStep));
    }
    Lstr[i]=sqrt(max(lstr_squared,ltol*ltol));   // stretched segment length
    const tdouble3 ldstr=(R[i+1]-R[i])*(Rd[i+1]-Rd[i]);
    const double ldstr_top=ldstr.x+ldstr.y+ldstr.z;
    if(!fmdp::IsFinite(ldstr_top)) {
      Run_Exceptioon(fun::PrintStr("A non-finite strain rate was detected in segment %d in the line %d (t=%gs).",i,Idl,TimeStep));
    }
    Ldstr[i]=ldstr_top/Lstr[i];   // strain rate of segment
    V[i]=PI/4.* (D*D*L[i]);    // volume attributed to segment
  }
  //-Calculate unit tangent vectors (Q) for each node (including ends)  note: I think these are pointing toward 0 rather than N!
  tdouble3 qfallback=TDouble3(0,0,-1);
  for(unsigned i=0; i<=N; i++) {
    if     (i==0) fmdp::UnitVector(Q[i],R[i+1],R[i  ],qfallback,ltol); // compute unit vector Q
    else if(i==N) fmdp::UnitVector(Q[i],R[i  ],R[i-1],qfallback,ltol); // compute unit vector Q
    else          fmdp::UnitVector(Q[i],R[i+1],R[i-1],qfallback,ltol); // compute unit vector Q ... using adjacent two nodes!
    qfallback=Q[i];
  }

  //============================================================================================
  // --------------------------------- apply wave kinematics ------------------------------------
  std::fill(U.begin()   ,U.end() ,TDouble3(0));
  std::fill(Ud.begin()  ,Ud.end(),TDouble3(0));
  std::fill(F.begin()   ,F.end() ,0);

  //-Apply wave kinematics if needed and if not in IC generation.
  if(!icgen && UseWaves){
    std::fill(Zeta.begin(),Zeta.end(),0);
    const double tstart=Waves->GetStart();
    if(tstart<=TimeStep) {  // if wave kinematics time series have been precalculated.
      //-Loop through nodes
      for(unsigned i=0; i<=N; i++) {
        double depth=(Env->GetUseFloorGeo()? Env->GetFloorGeoDepth(R[i]): Depth);
        Zeta[i]=Waves->CalculateEtaS(R[i],time,depth);
        U[i]   =Waves->CalculateWaveVel(Env->GetGMagnitude(),Zeta[i],depth,TimeStep-tstart,R[i]);
        //Ud[i]  =TDouble3(U[i].x/dt,0,U[i].z/dt);
      }
      if(Debug && Idl==1)  Log->Printf("t=%.f, U[4][0]= %.f\n",TimeStep,U[4].x);
    }
  }

  //-Loop through the segments to calculate the submerged volume for each node (for buoyancy force calculations)
  for(unsigned i=0; i<N; i++) {
    const double eta=0.5*(Zeta[i]+Zeta[i+1]);
    F[i]=CalculateVOFSeg(R[i].z,R[i+1].z,eta);
  }

  //-Calculate Mass matrix
  CalculateMassMatrix(updateDerivatives);

  //-Calculate internal forces for each segment (tension and damping)
  for(unsigned i=0; i<N; i++) {
    //-Line tension
    if(Lstr[i]/L[i]>1.0) T[i]=(R[i+1]-R[i])*Ea*(1./L[i]-1./Lstr[i]);
    else                 T[i]=TDouble3(0); // cable can't "push"
    //-Line internal damping force
    Td[i]=(R[i+1]-R[i])*C*A*(Ldstr[i]/L[i])/Lstr[i];
  }

  //-Checks for line for breaking tension
  if(checkBreakTension) CheckTension(icgen);
  else if(Broken && BrokenSeg<N) {
    T[BrokenSeg]=TDouble3(0);
    Td[BrokenSeg]=TDouble3(0);
  }

  //-Calculate bending forces if needed
  if(UseBending)ComputeBendingForces();

  //-Get environmental parameters for hydrodynamic force calculations
  const double rhow=Env->GetRho_w();
  const double g   =Env->GetGMagnitude();
  const tdouble3 gv=ToTDouble3(Env->GetG());
  const double kb  =Env->GetKb();
  const double cb  =Env->GetCb();
  const double d2  =D*D;

  //-Loop through nodes to calculate hydrodynamic forces and bottom contact forces
  for(unsigned i=0; i<=N; i++) {
    //-Submerged weight (including buoyancy)
    if     (i==0) W[i]=gv*PI/8.*(d2*L[i]  *(Rho-F[i]*rhow));
    else if(i==N) W[i]=gv*PI/8.*(d2*L[i-1]*(Rho-F[i-1]*rhow));
    else          W[i]=gv*PI/8.*(d2*L[i]  *(Rho-F[i]*rhow)+d2*L[i-1]*(Rho-F[i-1]*rhow));

    //-Relative velocity calculations
    const tdouble3 vi=(Fvel[i]+U[i])-Rd[i]; // relative flow velocity over node
    const tdouble3 vq=Q[i]*fgeo::ProductScalar(vi,Q[i]);
    const tdouble3 vp=vi-vq;          // transverse relative flow component

    //-Flow velocity calculations
    const tdouble3 vq_squared=vq*vq;
    const tdouble3 vp_squared=vp*vp;
    const double vp2=vp_squared.x+vp_squared.y+vp_squared.z;
    const double vq2=vq_squared.x+vq_squared.y+vq_squared.z;
    if(!fmdp::IsFinite(vp2) || !fmdp::IsFinite(vq2)) {
      Run_Exceptioon(fun::PrintStr("A non-finite relative velocity was detected in node %d in the line %d (t=%gs).",i,Idl,TimeStep));
    }
    const double vp_mag=sqrt(max(0.0,vp2));
    const double vq_mag=sqrt(max(0.0,vq2));

    //-Transverse drag
    if     (i==0) Dp[i]=vp*0.5*rhow*Cdn*(F[i]  *D*L[i])                /2.*vp_mag;
    else if(i==N) Dp[i]=vp*0.5*rhow*Cdn*(F[i-1]*D*L[i-1])              /2.*vp_mag;
    else          Dp[i]=vp*0.5*rhow*Cdn*(F[i]  *D*L[i]+F[i-1]*D*L[i-1])/2.*vp_mag;

    //-Tangential drag
    if     (i==0) Dq[i]=vq*0.5*rhow*Cdt*PI*(F[i]  *D*L[i])                /2.*vq_mag;
    else if(i==N) Dq[i]=vq*0.5*rhow*Cdt*PI*(F[i-1]*D*L[i-1])              /2.*vq_mag;
    else          Dq[i]=vq*0.5*rhow*Cdt*PI*(F[i]  *D*L[i]+F[i-1]*D*L[i-1])/2.*vq_mag;

    //-Acceleration calculations
    const tdouble3 aq=Q[i]*fgeo::ProductScalar(Ud[i],Q[i]); // tangential component of fluid acceleration
    const tdouble3 ap=Ud[i]-aq; // normal component of fluid acceleration

    //-Transverse Froude-Krylov force
    if     (i==0) Ap[i]=ap*rhow*(1.+Can)*0.5*(V[i]);
    else if(i==N) Ap[i]=ap*rhow*(1.+Can)*0.5*(V[i-1]);
    else          Ap[i]=ap*rhow*(1.+Can)*0.5*(V[i]+V[i-1]);

    //-Tangential Froude-Krylov force
    if     (i==0) Aq[i]=aq*rhow*(1.+Cat)*0.5*(V[i]);
    else if(i==N) Aq[i]=aq*rhow*(1.+Cat)*0.5*(V[i-1]);
    else          Aq[i]=aq*rhow*(1.+Cat)*0.5*(V[i]+V[i-1]);

    //-Bottom contact (stiffness and damping, vertical-only for now)-updated for general case of potentially anchor or fairlead end in contact
    B[i]=TDouble3(0); // initialize to 0 and then add forces if in contact with bottom
    const double zfloor=(UseContact? (Env->GetUseFloorGeo()? Env->GetFloorGeoZ(R[i].x,R[i].y): Zmin): -DBL_MAX);
    if(UseContact && R[i].z<zfloor) {
      if     (i==0) B[i].z=((zfloor-R[i].z)*kb-Rd[i].z*cb)*0.5*(D*L[i]);
      else if(i==N) B[i].z=((zfloor-R[i].z)*kb-Rd[i].z*cb)*0.5*(D*L[i-1]);
      else          B[i].z=((zfloor-R[i].z)*kb-Rd[i].z*cb)*0.5*(D*L[i]+D*L[i-1]);

      //-New rough-draft addition of seabed friction
      const double FrictionMax=abs(B[i].z)*(Env->GetFricCoeff()); // dynamic friction force saturation level based on bottom contact force
      //-Saturated damping approach to applying friction, for now
      double BottomVel=sqrt(Rd[i].x*Rd[i].x+Rd[i].y*Rd[i].y); // velocity of node along sea bed

      double FrictionForce=BottomVel*(Env->GetFricCoeff())*(Env->GetFricDamp()); // some arbitrary damping scaling thing at end
      if(FrictionForce>Env->GetStatDynFricScale()*FrictionMax) { FrictionForce=FrictionMax; }    // saturate (quickly) to static/dynamic friction force level
      //-Apply force in correct directions -- opposing direction of motion; could add ifs in here to handle end nodes
      if(BottomVel==double(0)) BottomVel=DBL_MIN;
      if(!fmdp::IsFinite(BottomVel)) {
        Run_Exceptioon(fun::PrintStr("A non-finite bottom velocity was detected in node %d in the line %d (t=%gs). Set dtM to 'auto' or reduce it.",i,Idl,TimeStep));
      }
      
      //-Apply friction force in the direction opposite to the velocity along the bottom
      B[i].x=-FrictionForce*Rd[i].x/BottomVel;
      B[i].y=-FrictionForce*Rd[i].y/BottomVel;
    }

    //-Total forces
    if     (i==0) Fnet[i]= T[i  ]        +Td[i  ]      +W[i]+(Dp[i]+Dq[i]+Ap[i]+Aq[i])+B[i]+Bm[i];
    else if(i==N) Fnet[i]=(T[i-1]*(-1))  -Td[i-1]      +W[i]+(Dp[i]+Dq[i]+Ap[i]+Aq[i])+B[i]+Bm[i];
    else          Fnet[i]= T[i  ]-T [i-1]+Td[i]-Td[i-1]+W[i]+(Dp[i]+Dq[i]+Ap[i]+Aq[i])+B[i]+Bm[i];

    //-If the line is broken, set forces in the broken segment to zero
    const bool broken_end=(Broken && ((i==0 && BrokenSeg==0) || (i==N && BrokenSeg==N-1)));
    if(broken_end) Fnet[i]=TDouble3(0);
    if(!broken_end && Fnet[i]==TDouble3(0)) Fnet[i]=TDouble3(-DBL_MIN);
    if(!fmdp::IsFinite(Fnet[i])) {
      Run_Exceptioon(fun::PrintStr("A non-finite force was detected in node %d in the line %d (t=%gs).",i,Idl,TimeStep));
    }
  }

  if(updateDerivatives) {
    //-Loop through internal nodes and update their States
    for(unsigned i=1; i<N; i++) {
      const unsigned vidx=3*i-3;
      const unsigned offset=3*N-3;
      fmdp::UpdateStates(offset,X+vidx,Xd+vidx,S[i],Fnet[i]);
      if(Debug)VisuProperties(i);
    }
  }
}

//============================================================================================
//Calculate the VOF of each segment
//============================================================================================
double ILine::CalculateVOFSeg(double n1z,double n2z,double hswl)const{
  const double dn1z=n1z-hswl;
  const double dn2z=n2z-hswl;
  double f=0;
  if      (dn1z<=0 && dn2z<0)f=1; //Sumerged
  else if (dn1z >0 && dn2z>0)f=0; //Above fluid
  else f=0.5; //Partially submerged
  return f;
}

//============================================================================================
/// Returns the maximum line tension and the node where it is reached.
//============================================================================================
double ILine::GetMaxTension(unsigned& maxnode)const {
  double maxten=0;
  maxnode=0;
  const unsigned first=min(BreakNodeFirst,N);
  const unsigned last =min(BreakNodeLast ,N);
  for(unsigned i=first; i<=last; i++) {
    double ten=0;
    if     (i==0) ten=fmdp::Length(T[0]+Td[0]);
    else if(i==N) ten=fmdp::Length(T[N-1]+Td[N-1]);
    else          ten=max(fmdp::Length(T[i-1]+Td[i-1]),fmdp::Length(T[i]+Td[i]));
    if(ten>maxten) {
      maxten=ten;
      maxnode=i;
    }
  }
  return maxten;
}

//============================================================================================
/// Checks if some IConnection reached the maximum allowed value of tension.
/// During IC generation it only reports a warning and does not break the line.
//============================================================================================
void ILine::CheckTension(bool icgen){

  //-Checks if the breaking tension is set and if there are segments in the line
  if(!BkTension || !N) return;

  //-Checks if the line is already broken and if so, set forces in the broken segment to zero and return
  if(Broken && BrokenSeg<N) {
    T[BrokenSeg]=TDouble3(0);
    Td[BrokenSeg]=TDouble3(0);
    return;
  }

  //-Get the maximum tension and the node where it is reached
  unsigned maxnode=0;
  const double maxten=GetMaxTension(maxnode);
  if(maxten>=BkTension) {
    if(icgen) {
      if(!WarnedICBreak) {
        WarnedICBreak=true;
        Log->PrintfWarning("The line %d reached the maximum tension (%gN) during IC generation at node %u (tension=%gN).",Idl,BkTension,maxnode,maxten);
      }
    }else BreakLine(maxnode);
  }
}

//============================================================================================
/// Breaks one segment when the maximum value of tension is reached. Throws a warning.
//============================================================================================
void ILine::BreakLine(unsigned node){
  if(Broken) return;
  Broken=true;
  BrokenNode=(node>N? N: node);
  if(!N) {
    BrokenSeg=UINT_MAX;
    Disabled=true;
    return;
  }
  if     (BrokenNode==0) BrokenSeg=0;
  else if(BrokenNode>=N) BrokenSeg=N-1;
  else {
    const double ten0=fmdp::Length(T[BrokenNode-1]+Td[BrokenNode-1]);
    const double ten1=fmdp::Length(T[BrokenNode  ]+Td[BrokenNode  ]);
    BrokenSeg=(ten0>=ten1? BrokenNode-1: BrokenNode);
  }
  T [BrokenSeg]=TDouble3(0);
  Td[BrokenSeg]=TDouble3(0);
  if(BrokenSeg==0)   Fnet[0]=TDouble3(0);
  if(BrokenSeg==N-1) Fnet[N]=TDouble3(0);
  Log->PrintfWarning("The line %d reached the maximum tension (%gN) at node %u. Segment %u is broken.",Idl,BkTension,BrokenNode,BrokenSeg);
}

//============================================================================================
/// Store in M the mass of nodes
//============================================================================================
void ILine::CalculateMassMatrix(bool calculateInverse) {
  // calculate mass matrix
  const double d2=D*D;
  for(unsigned i=0; i<=N; i++) {
    double m_i; // node mass
    double v_i; // node submerged volume

    if     (i==0) { m_i=PI/8.* d2*L[0]  *Rho;                v_i=0.5*F[i]   *V[i];              }
    else if(i==N) { m_i=PI/8.* d2*L[N-1]*Rho;                v_i=0.5*F[i-1] *V[i-1];            }
    else          { m_i=PI/8.*(d2       *Rho*(L[i]+L[i-1])); v_i=0.5*(F[i-1]*V[i-1]+F[i]*V[i]); }

    // make node mass matrix
    const tmatrix3d imat=TMatrix3d();//<identity 3x3
    const tmatrix3d qmat=fmath::ProductMatrix3x3(Q[i],Q[i]);
    M[i]=imat*m_i+((imat-qmat)*Can+qmat*Cat)*Env->GetRho_w()*v_i;
    if(calculateInverse)S[i]=fmath::InverseMatrix3x3(M[i]);// invert node mass matrix (written to S[i][3x3])
  }
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void ILine::VisuConfig()const{
  const char* stiffnessvar=(EaTime || ETime? " (variable)": "");
  Log->Printf("  Line %d:",Idl);
  Log->Printf("    UnstrLength...: %g [m]",UnstrLen);
  Log->Printf("    Segments......: %d",N);
  Log->Printf("    Depth.........: %g [m]",Depth);
  Log->Printf("    Diameter......: %g [m]",D);
  Log->Printf("    E (Stiffness).: %g [N/m^2]%s",E,stiffnessvar);
  Log->Printf("    Area..........: %g [m^2]",A);
  Log->Printf("    EA (E*Area)...: %g [N]%s",Ea,stiffnessvar);
  Log->Printf("    ba (Damping)..: %g [Ns]%s",C,CTime? " (variable)": "");
  Log->Printf("    MassDenInAir..: %g [kg/m]",MassDenInAir);
  Log->Printf("    Density.......: %g [kg/m^3]",Rho);
  if(BkTension>0) {
    Log->Printf("    Break Tension.: %g [N]%s",BkTension,BkTensionTime? " (variable)": "");
    if(BreakNodeFirst!=0 || BreakNodeLast!=UINT_MAX)
      Log->Printf("    Break Range...: nodes %u..%u",BreakNodeFirst,min(BreakNodeLast,N));
  }
  else Log->Printf("    Break Tension.: disabled%s",BkTensionTime? " (variable)": "");
  if(Pretension!=DBL_MAX)Log->Printf("    Pretension....: %g [N]",Pretension);
  else                  Log->Printf("    Pretension....: disabled");
  if(UseBending)Log->Printf("    Bending.......: true  stiffness=%g%s",BendStiff,BendStiffTime? " (variable)": "");
  else          Log->Printf("    Bending.......: false");
  Log->Printf("    Bottom contact: %s",UseContact? "true": "false");
  Log->Printf("    Can...........: %g",Can);
  Log->Printf("    Cat...........: %g",Cat);
  Log->Printf("    Cdn...........: %g%s",Cdn,CdnTime? " (variable)": "");
  Log->Printf("    Cdt...........: %g%s",Cdt,CdtTime? " (variable)": "");
  Log->Printf("    Save data.....: line=%s nodes=%s",SvOutputLine? "true": "false",SvOutputNode? "true": "false");
  Log->Printf("    Output flags..: %s",Channels.c_str());
  Log->Print ("    Connections...: ");
  Log->Printf("      Type:%s - Point(%s)",StartNode->GetTypeStr().c_str(),fun::Double3gStr(StartNode->GetPositions()).c_str());
  Log->Printf("      Type:%s - Point(%s)",EndNode->GetTypeStr().c_str(),fun::Double3gStr(EndNode->GetPositions()).c_str());
}

//==============================================================================
/// Shows initial tension in the nodes
//==============================================================================
void ILine::VisuIniTen()const{
  Log->Printf("  Line %d:",Idl);
  if(StartNode->GetType()!=TpConnection::connect)Log->Printf("    Point(%s): %g [N]",fun::Double3gStr(StartNode->GetPositions()).c_str(),GetTensionOutput(StartNode->GetNode()));
  if(EndNode->GetType()!=TpConnection::connect)Log->Printf("    Point(%s): %g [N]",fun::Double3gStr(EndNode->GetPositions()).c_str(),GetTensionOutput(EndNode->GetNode()));
}

//============================================================================================
/// Visualises the properties of the line
//============================================================================================
void ILine::VisuProperties(unsigned ini,unsigned end)const{
  unsigned endn=end==UINT_MAX?N:end+1;
  if(ini>=0 && ini<endn && endn>0&& endn<=N+1){
    printf("Line=%u:\n",Idl);
    //-Segments
    printf("  Lstr.:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g)\n"      ,i,Lstr[i]);
    printf("  Ldstr:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g)\n"      ,i,Ldstr[i]);
    printf("  L....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g)\n"      ,i,    L[i]);
    printf("  F....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g)\n"      ,i,    F[i]);
    printf("  Q....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,    Q[i].x,   Q[i].y,   Q[i].z);
    printf("  T....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,    T[i].x,   T[i].y,   T[i].z);
    printf("  Td...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Td[i].x,  Td[i].y,  Td[i].z);
    printf("  V....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g)\n"      ,i,    V[i]);
    //-Nodes
    endn=endn+1;
    printf("  R....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,    R[i].x,   R[i].y,   R[i].z);
    printf("  Rd...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Rd[i].x,  Rd[i].y,  Rd[i].z);
    printf("  Bm...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Bm[i].x,  Bm[i].y,  Bm[i].z);
    printf("  W....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,    W[i].x,   W[i].y,   W[i].z);
    printf("  U....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,    U[i].x,   U[i].y,   U[i].z);
    printf("  Ud...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Ud[i].x,  Ud[i].y,  Ud[i].z);
    printf("  Fnet.:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i, Fnet[i].x,Fnet[i].y,Fnet[i].z);
    printf("  B....:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,    B[i].x,   B[i].y,   B[i].z);
    printf("  Ap...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Ap[i].x,  Ap[i].y,  Ap[i].z);
    printf("  Aq...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Aq[i].x,  Aq[i].y,  Aq[i].z);
    printf("  Dp...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Dp[i].x,  Dp[i].y,  Dp[i].z);
    printf("  Dq...:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Dq[i].x,  Dq[i].y,  Dq[i].z);
    printf("  Fvel.:\n");for(unsigned i=ini; i<endn; i++) printf("    [%u]:(%g,%g,%g)\n",i,   Fvel[i].x,Fvel[i].y,Fvel[i].z);
    printf("\n");
  }
}
