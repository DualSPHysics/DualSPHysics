//HEAD_DSCODES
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

/// \file Functions.cpp \brief Implements basic/general functions for the entire application.

#include "Functions.h"
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cfloat>
#include <cmath>
#include <climits>
#include <stdarg.h>
#include <algorithm>
#include <fstream>
#include <climits>
#include <iostream>
//#include <sstream>

#ifdef WIN32
  #include <direct.h>
#else
  #include <unistd.h>
#endif

#pragma warning(disable : 4996) //Cancels sprintf() deprecated.

using namespace std;

namespace fun{

//==============================================================================
/// Throws an exception related to a file or not.
//==============================================================================
void RunExceptioonFun(const std::string& srcfile,int srcline
  ,const std::string& fun,const std::string& msg,const std::string& file)
{ // fun::RunExceptioonFun(__FILE__,__LINE__,__func__,"msg");
  string tx;
  tx=fun::PrintStr("\n*** Exception (%s::%s:%d)\n",GetPathLevels(srcfile,3).c_str(),fun.c_str(),srcline);
  if(!msg.empty())tx=tx+fun::PrintStr("Text: %s\n",msg.c_str());
  if(!file.empty())tx=tx+fun::PrintStr("File: %s\n",file.c_str());
  printf("%s\n",tx.c_str());
  fflush(stdout);
  throw string("#")+tx;
}

//==============================================================================
/// Returns host name or empty string when it is unknown.
//==============================================================================
std::string GetHostName(){
  string ret;
  #ifndef WIN32
    const int len=128; char hname[len];
    gethostname(hname,len);
    ret=hname;
  #endif
  return(ret);
}

//==============================================================================
/// Returns current date and time.
//==============================================================================
time_t GetDateTimet(){
  time_t rawtime;
  time(&rawtime);
  return(rawtime);
}

//==============================================================================
/// Returns current date and time according to user data.
/// day=1-31, month=1-12, hour=0-23, min=0-59, sec=0-59
//==============================================================================
time_t GetDateTimet(int day,int month,int year,int hour,int min,int sec){
  time_t rawtime;
  time(&rawtime);
  struct tm* timeinfo;
  timeinfo=gmtime(&rawtime);
  timeinfo->tm_year=year-1900;
  timeinfo->tm_mon=month - 1;
  timeinfo->tm_mday=day;
  timeinfo->tm_hour=hour;
  timeinfo->tm_min=min;
  timeinfo->tm_sec=sec;
  return(mktime(timeinfo));
}

//==============================================================================
/// Returns input date and time + nseg using the format.
//==============================================================================
std::string GetDateTimeFormat(time_t tt,const char* format,int nseg){
  time_t rawtime=tt;
  rawtime+=nseg;
  struct tm* timeinfo;
  timeinfo=localtime(&rawtime);
  //timeinfo=gmtime(&rawtime);
  char bufftime[256];
  strftime(bufftime,256,format,timeinfo);
  return(bufftime);
}

//==============================================================================
/// Returns date and time of the system + nseg using the format.
//==============================================================================
std::string GetDateTimeFormat(const char* format,int nseg){
  time_t rawtime;
  time(&rawtime);
  rawtime+=nseg;
  struct tm* timeinfo;
  timeinfo=localtime(&rawtime);
  //timeinfo=gmtime(&rawtime);
  char bufftime[256];
  strftime(bufftime,256,format,timeinfo);
  return(bufftime);
}

//==============================================================================
/// Returns date and time of the system + nseg using the format.
/// day=1-31, month=1-12, hour=0-23, min=0-59, sec=0-59
//==============================================================================
std::string GetDateTimeFormatUTC(const char* format,int day,int month,int year
  ,int hour,int min,int sec)
{
  time_t rawtime;
  struct tm* timeinfo;
  time(&rawtime);
  timeinfo=gmtime(&rawtime);
  timeinfo->tm_year=year-1900;
  timeinfo->tm_mon=month - 1;
  timeinfo->tm_mday=day;
  timeinfo->tm_hour=hour;
  timeinfo->tm_min=min;
  timeinfo->tm_sec=sec;
  mktime(timeinfo);
  char bufftime[256];
  strftime(bufftime,256,format,timeinfo);
  return(bufftime);
}

//==============================================================================
/// Returns weekday as a decimal number with Sunday as 0 (0-6).
/// day=1-31, month=1-12, hour=0-23, min=0-59, sec=0-59
//==============================================================================
int GetWeekDay(int day,int month,int year){
  time_t rawtime;
  struct tm* timeinfo;
  time(&rawtime);
  timeinfo=gmtime(&rawtime);
  timeinfo->tm_year=year-1900;
  timeinfo->tm_mon=month - 1;
  timeinfo->tm_mday=day;
  timeinfo->tm_hour=timeinfo->tm_min=timeinfo->tm_sec=0;
  mktime(timeinfo);
  return(timeinfo->tm_wday);
}

//==============================================================================
/// Returns days since January 1st).
/// day=1-31, month=1-12, hour=0-23, min=0-59, sec=0-59
//==============================================================================
int GetYearDay(int day,int month,int year){
  time_t rawtime;
  struct tm* timeinfo;
  time(&rawtime);
  timeinfo=gmtime(&rawtime);
  timeinfo->tm_year=year-1900;
  timeinfo->tm_mon=month - 1;
  timeinfo->tm_mday=day;
  timeinfo->tm_hour=timeinfo->tm_min=timeinfo->tm_sec=0;
  mktime(timeinfo);
  return(timeinfo->tm_yday);
}

//==============================================================================
/// Returns week number with the first Monday as the first day of week one (0-53).
/// day=1-31, month=1-12, hour=0-23, min=0-59, sec=0-59
//==============================================================================
int GetWeekNumber(int day,int month,int year){
  string tx=GetDateTimeFormatUTC("%W",day,month,year);
  int v=-1;
  if(tx.size()==2)v=int(unsigned(tx[0]-'0')*10+unsigned(tx[1]-'0'));
  return(v);
}

//==============================================================================
/// Returns day, month and year from text dd-mm-yyyy.
/// Returns 0 when input data is invalid.
//==============================================================================
void GetDateValuesDMY(std::string datetx,int& day,int& month,int& year){
  day=month=year=0;
  if(datetx.size()==10){
    day  =atoi(datetx.substr(0,2).c_str());
    month=atoi(datetx.substr(3,2).c_str());
    year =atoi(datetx.substr(6,4).c_str());
    if(day<1 || day>31 || month<1 || month>12 || year<0)day=month=year=0;
  }
}

//==============================================================================
/// Pause for ms milliseconds.
//==============================================================================
void Delay(int ms){
  const long pause=ms*(CLOCKS_PER_SEC/1000);
  clock_t now,then;
  now=then=clock();
  while((now-then)<pause)now=clock();
}

//==============================================================================
/// Returns the processor time (seconds) consumed by the program.
//==============================================================================
double GetRuntime(){
  return(clock()/double(CLOCKS_PER_SEC));
}

//==============================================================================
/// Returns duration in format xh ym zs.
//==============================================================================
std::string GetHoursOfSeconds(double s){
  const int hours=int(s/3600);
  s-=double(hours*3600);
  const int mins=int(s/60);
  s-=double(mins*60);
  char cad[64];
  sprintf(cad,"%dh %dm %.1fs",hours,mins,s);
  return(cad);
}

//==============================================================================
/// Returns text with the random code.
//==============================================================================
std::string GetTextRandomCode(unsigned length){
  const unsigned maxlength=1024;
  if(length<1)length=1;
  if(length>1024)length=1024;
  char code[maxlength+1];
  srand((unsigned)time(NULL));
  for(unsigned c=0;c<length;c++){
    char let=char(float(rand())/float(RAND_MAX)*36);
    code[c]=(let<10? let+48: let+87);
  } 
  code[length]=0;
  return(code);
}

//==============================================================================
/// Returns string using the same parameters used in printf().
//==============================================================================
std::string PrintStr(const char* format,...){
  string ret;
  const int SIZE=1022;
  int rsize=0;
  {
    char buffer[SIZE+2];
    va_list args;
    va_start(args,format);
    rsize=vsnprintf(buffer,SIZE,format,args); //ok
    if(rsize>=0 && rsize<SIZE)ret=buffer;
    va_end(args);
  }
  if(rsize>=SIZE){
    const int size2=rsize+10;
    char* buff2=new char[size2];
    va_list args;
    va_start(args,format);
    const int rsize2=vsnprintf(buff2,size2,format,args); //ok
    if(rsize2>=0 && rsize2<size2)ret=buff2;
    else Run_ExceptioonFun("Output text is too long.");
    va_end(args);
    delete[] buff2;
  }
  return(ret);
}
  
//==============================================================================
/// Returns string using the same parameters used in printf() and the CSV 
/// separator in format is corrected.
//==============================================================================
std::string PrintStrCsv(bool csvsepcoma,const char* format,...){
  const string format2=StrCsvSep(csvsepcoma,format);
  const char* formatok=format2.c_str();
  string ret;
  const int SIZE=1022;
  int rsize=0;
  {
    char buffer[SIZE+2];
    va_list args;
    va_start(args,format);
    rsize=vsnprintf(buffer,SIZE,formatok,args); //ok
    if(rsize>=0 && rsize<SIZE)ret=buffer;
    va_end(args);
  }
  if(rsize>=SIZE){
    const int size2=rsize+10;
    char* buff2=new char[size2];
    va_list args;
    va_start(args,format);
    const int rsize2=vsnprintf(buff2,size2,formatok,args); //ok
    if(rsize2>=0 && rsize2<size2)ret=buff2;
    else Run_ExceptioonFun("Output text is too long.");
    va_end(args);
    delete[] buff2;
  }
  return(ret);
}

//==============================================================================
/// Gets new string where the CSV separator is corrected.
//==============================================================================
std::string StrCsvSep(bool csvsepcoma,const std::string& cad){
  const char sep0=(csvsepcoma? ';': ',');
  const char sep1=(csvsepcoma? ',': ';');
  string str=cad;
  const unsigned size=unsigned(str.size());
  for(unsigned c=0;c<size;c++)if(str[c]==sep0)str[c]=sep1;
  return(str);
}

//==============================================================================
/// Returns format to obtain simplified number in a string.
//==============================================================================
std::string NaturalFmt(double v,unsigned ndigits,bool removezeros){
  const string fmt0=string("%.")+IntStr(ndigits)+"f";
  string tnat=DoubleStr(fabs(v),fmt0.c_str());
  int pp=int(tnat.find("."));
  int ne=(pp>=0? pp: int(tnat.length()));
  if(ne==1 && tnat[0]=='0')ne=0;
  //printf("----> tnat:[%s] ne:%d\n",tnat.c_str(),ne);
  if(ne==0){
    tnat=tnat.substr(pp+1);
    for(int c=0;c<int(tnat.size()) && tnat[c]=='0';c++)ne--;
    //printf("  --> tnat2:[%s] ne:%d\n",tnat.c_str(),ne);
  }
  int ndec=max(int(ndigits)-ne,0);
  string fmt=string("%.")+IntStr(ndec)+"f";
  if(removezeros){
    string txv=DoubleStr(v,fmt.c_str());
    for(int c=int(txv.size())-1;ndec>0 && c>=0 && txv[c]=='0';c--)ndec--;
    fmt=string("%.")+IntStr(ndec)+"f";
  }
  //string txv=DoubleStr(v,fmt.c_str());
  //printf("  --> fmt:[%s] v:%s \n",fmt.c_str(),txv.c_str());
  //string txv1=DoubleStr(v,"%.10E");
  //double v1=StrToDouble(txv1);
  //double v2=StrToDouble(txv);
  //printf("  --> Dif: v1:%s  v2:%s  dif:%g\n",txv1.c_str(),txv.c_str(),v2-v1);
  return(fmt);
}

//==============================================================================
/// Returns real number as string using normal format and scientific format for
/// very small numbers.
//==============================================================================
std::string RealStr(double v,unsigned ndigits,bool removezeros){
  ndigits=max(ndigits,1u);
  string fmt=NaturalFmt(v,ndigits,removezeros);
  string ret=PrintStr(fmt.c_str(),v);
  const int smax=ndigits+5+(v>=0? 0: 1);
  if(ret.size()>smax || fabs(v)>pow(10,ndigits))ret=PrintStr("%.*e",ndigits-1,v);
  return(ret);
}

//==============================================================================
/// Converts unsigned value to string filling with zeros.
//==============================================================================
std::string IntStrFill(int v,int vmax){
  unsigned len=unsigned(UintStr(vmax).length());
  string value=IntStr(v);
  while(unsigned(value.length())<len)value=string("0")+value;
  return(value);
}

//==============================================================================
/// Converts unsigned value to string filling with zeros or other character.
//==============================================================================
std::string UintStrFill(unsigned v,unsigned vmax,const char fillchar){
  unsigned len=unsigned(UintStr(vmax).length());
  string value=UintStr(v);
  string fill="."; fill[0]=fillchar;
  while(unsigned(value.length())<len)value=fill+value;
  return(value);
}

//==============================================================================
/// Converts long long value to string.
//==============================================================================
std::string LongStr(llong v){
  char cad[128];
  sprintf(cad,"%lld",v);
  return(string(cad));
}

//==============================================================================
/// Converts unsigned long long value to string.
//==============================================================================
std::string UlongStr(ullong v){
  char cad[128];
  sprintf(cad,"%llu",v);
  return(string(cad));
}

//==============================================================================
/// Converts unsigned value to string.
//==============================================================================
std::string UintStr(unsigned v,const char* fmt){
  char cad[128];
  sprintf(cad,fmt,v);
  return(string(cad));
}

//==============================================================================
/// Converts int value to string.
//==============================================================================
std::string IntStr(int v){
  char cad[128];
  sprintf(cad,"%d",v);
  return(string(cad));
}

//==============================================================================
/// Converts tint3 value to string.
//==============================================================================
std::string Int3Str(const tint3& v){
  char cad[128];
  sprintf(cad,"%d,%d,%d",v.x,v.y,v.z);
  return(string(cad));
}

//==============================================================================
/// Converts tuint3 value to string.
//==============================================================================
std::string Uint3Str(const tuint3& v){
  char cad[128];
  sprintf(cad,"%u,%u,%u",v.x,v.y,v.z);
  return(string(cad));
}

//==============================================================================
/// Converts integral or real value to string with thousands separator.
//==============================================================================
std::string KnumStr(const char* v){
  const unsigned s=unsigned(strlen(v));
  const bool neg=(s && v[0]=='-');
  const unsigned ci=(neg? 1: 0);
  unsigned cf=s;
  //-Looks for end of integral part.
  for(unsigned c=ci;c<s && cf==s;c++){
    if(v[c]<'0' || v[c]>'9')cf=c;
  }
  string num;
  if(cf-ci>3){
    //-Add thousands separators in integral part.
    num.reserve(s+(s/3)+7);
    if(neg)num.push_back('-');
    for(unsigned c=ci;c<cf;c++){
      num.push_back(v[c]);
      if(cf>c+1 && (cf-c-1)%3==0)num.push_back(',');
    }
    //-Add real part.
    for(unsigned c=cf;c<s;c++)num.push_back(v[c]);
  }
  else num=string(v);
  return(num);
}

//==============================================================================
/// Converts unsigned value to string with thousands separator.
//==============================================================================
std::string KintStr(unsigned v,bool thousep){
  char cad[128];
  sprintf(cad,"%u",v);
  return(thousep? KnumStr(cad): string(cad));
}

//==============================================================================
/// Converts integer value to string with thousands separator.
//==============================================================================
std::string KintStr(int v,bool thousep){
  char cad[128];
  sprintf(cad,"%d",v);
  return(thousep? KnumStr(cad): string(cad));
}

//==============================================================================
/// Converts ullong value to string with thousands separator.
//==============================================================================
std::string KintStr(ullong v,bool thousep){
  char cad[128];
  sprintf(cad,"%llu",v);
  return(thousep? KnumStr(cad): string(cad));
}

//==============================================================================
/// Converts llong value to string with thousands separator.
//==============================================================================
std::string KintStr(llong v,bool thousep){
  char cad[128];
  sprintf(cad,"%lld",v);
  return(thousep? KnumStr(cad): string(cad));
}

//==============================================================================
/// Converts real value to string.
//==============================================================================
std::string FloatStr(float v,const char* fmt){
  char cad[128];
  sprintf(cad,fmt,v);
  return(string(cad));
}

//==============================================================================
/// Converts real value to string (-FLT_MAX=MIN and FLT_MAX=MAX).
//==============================================================================
std::string FloatxStr(float v,const char* fmt){
  char cad[128];
  sprintf(cad,fmt,v);
  return(v==-FLT_MAX? string("MIN"): (v==FLT_MAX? string("MAX"): string(cad)));
}

//==============================================================================
/// Converts real value to string.
//==============================================================================
std::string Float2Str(const tfloat2& v,const char* fmt){
  char cad[1024];
  sprintf(cad,fmt,v.x,v.y);
  return(string(cad));
}

//==============================================================================
/// Converts real value to string.
//==============================================================================
std::string Float3Str(const tfloat3& v,const char* fmt){
  char cad[1024];
  sprintf(cad,fmt,v.x,v.y,v.z);
  return(string(cad));
}

//==============================================================================
/// Converts 4-real value to string.
//==============================================================================
std::string Float4Str(const tfloat4& v,const char* fmt){
  char cad[1024];
  sprintf(cad,fmt,v.x,v.y,v.z,v.w);
  return(string(cad));
}

//==============================================================================
/// Converts real value to string.
//==============================================================================
std::string DoubleStr(double v,const char* fmt){
  char cad[512];
  sprintf(cad,fmt,v);
  return(string(cad));
}

//==============================================================================
/// Converts real value to string (-DBL_MAX=MIN and DBL_MAX=MAX).
//==============================================================================
std::string DoublexStr(double v,const char* fmt){
  char cad[512];
  sprintf(cad,fmt,v);
  return(v==-DBL_MAX? string("MIN"): (v==DBL_MAX? string("MAX"): string(cad)));
}

//==============================================================================
/// Converts real value to string.
//==============================================================================
std::string Double2Str(const tdouble2 &v,const char* fmt){
  char cad[2048];
  sprintf(cad,fmt,v.x,v.y);
  return(string(cad));
}

//==============================================================================
/// Converts real value to string.
//==============================================================================
std::string Double3Str(const tdouble3& v,const char* fmt){
  char cad[2048];
  sprintf(cad,fmt,v.x,v.y,v.z);
  return(string(cad));
}

//==============================================================================
/// Converts real value to string.
//==============================================================================
std::string Double4Str(const tdouble4& v,const char* fmt){
  char cad[2048];
  sprintf(cad,fmt,v.x,v.y,v.z,v.w);
  return(string(cad));
}

//==============================================================================
/// Converts vector of strings to string list.
//==============================================================================
std::string VectorStr(const std::vector<std::string>& v){
  string ret;
  const unsigned n=unsigned(v.size());
  for(unsigned c=0;c<n;c++)ret=ret+(c? string(",")+v[c]: v[c]);
  return(ret);
}

//==============================================================================
/// Returns true when str is a valid integer number.
//==============================================================================
bool StrIsIntegerNumber(const std::string& str){
  bool valid=true;
  byte state=0;
  unsigned n=unsigned(str.size());
  //-Avoid decimal part when it is null.
  int point=int(str.find_last_of("."));
  if(point>0){
    for(unsigned c=point+1;c<n && valid;c++)valid=(str[c]=='0');
    if(valid)n=point;
  }
  //-Checks integer format.
  for(unsigned c=0;c<n && valid;c++){
    const char let=str[c];
    const bool num=('0'<=let && let<='9');
    const bool sp=(let==' ' || let=='\t');
    if(state==0){//-First character. Expected values:[\t, ,+,-,0-9].
      if(let=='+' || let=='-')state=1;
      else if(num)state=2;
      else if(!sp)valid=false;
    }
    else if(state==1){//-After +/-. Expected values:[0-9]
      if(num)state=2;
      else valid=false;
    }
    else if(state==2){//-After +/- and some number. Expected values:[0-9\t, ]
      if(sp)state=15;
      else if(!num)valid=false;
    }
    else if(state==15 && !sp)valid=false; //-After some space. Expected values:[\t, ]
  }
  if(state==1)valid=false;
  //printf("StrIsIntegerNumber(%s) => state:%d  %s  [%d]\n",str.c_str(),state,(valid? "Ok": "ERROR"),atoi(str.c_str()));
  return(valid);
}

//==============================================================================
/// Returns true when str is a valid real number.
//==============================================================================
bool StrIsRealNumber(const std::string& str){
  bool valid=true;
  byte state=0;
  const unsigned n=unsigned(str.size());
  for(unsigned c=0;c<n && valid;c++){
    const char let=str[c];
    const bool num=('0'<=let && let<='9');
    const bool sp=(let==' ' || let=='\t');
    if(state==0){//-First character. Expected values:[\t, ,+,-,0-9,.].
      if(let=='+' || let=='-')state=1;
      else if(num)state=2;
      else if(let=='.')state=3;
      else if(!sp)valid=false;
    }
    else if(state==1){//-After +/-. Expected values:[0-9,.]
      if(num)state=2;
      else if(let=='.')state=3;
      else valid=false;
    }
    else if(state==2){//-After +/- and some number. Expected values:[0-9,.,e,E,\t, ]
      if(let=='.')state=3;
      else if(let=='e' || let=='E')state=10;
      else if(sp)state=15;
      else if(!num)valid=false;
    }
    else if(state==3){//-After decimal point. Expected values:[0-9,e,E,\t, ]
      if(let=='e' || let=='E')state=10;
      else if(sp)state=15;
      else if(!num)valid=false;
    }
    else if(state==10){//-After e/E. Expected values:[+,-,0-9]
      if(let=='+' || let=='-')state=11;
      else if(num)state=12;
      else valid=false;
    }    
    else if(state==11){//-After e/E and +/-. Expected values:[0-9]
      if(num)state=12;
      else valid=false;
    }    
    else if(state==12){//-After e/E and +/- and some number. Expected values:[0-9,\t, ]
      if(sp)state=15;
      else if(!num)valid=false;
    }    
    else if(state==15 && !sp)valid=false; //-After some space. Expected values:[\t, ]
  }
  if(state==1 || state==10 || state==11)valid=false;
  //printf("StrIsRealNumber(%s) => state:%d  %s  [%g]\n",str.c_str(),state,(valid? "Ok": "ERROR"),atof(str.c_str()));
  return(valid);
}

//==============================================================================
/// Converts string to int value.
//==============================================================================
int StrToInt(const std::string& v){
  return(atoi(v.c_str()));
}

//==============================================================================
/// Converts string to tint3 value.
//==============================================================================
tint3 StrToInt3(std::string v){
  tint3 res=TInt3(0);
  if(!v.empty())res.x=atoi(fun::StrSplit(",",v).c_str());
  if(!v.empty())res.y=atoi(fun::StrSplit(",",v).c_str());
  if(!v.empty())res.z=atoi(fun::StrSplit(",",v).c_str());
  return(res);
}

//==============================================================================
/// Converts string to double value.
//==============================================================================
double StrToDouble(const std::string& v){
  return(atof(v.c_str()));
}

//==============================================================================
/// Converts string to tdouble3 value.
//==============================================================================
tdouble3 StrToDouble3(std::string v){
  tdouble3 res=TDouble3(0);
  if(!v.empty())res.x=atof(fun::StrSplit(",",v).c_str());
  if(!v.empty())res.y=atof(fun::StrSplit(",",v).c_str());
  if(!v.empty())res.z=atof(fun::StrSplit(",",v).c_str());
  return(res);
}

//==============================================================================
/// Gets string in uppercase.
//==============================================================================
std::string StrUpper(const std::string& cad){
  string ret;
  for(unsigned c=0;c<cad.length();c++)ret=ret+char(toupper(cad[c]));
  return(ret);
}

//==============================================================================
/// Gets string in lowercase.
//==============================================================================
std::string StrLower(const std::string& cad){
  string ret;
  for(unsigned c=0;c<cad.length();c++)ret=ret+char(tolower(cad[c]));
  return(ret);
}

//==============================================================================
/// Fills string on the begin with another string.
//==============================================================================
std::string StrFillBegin(const std::string& cad,const std::string rcad
  ,unsigned maxsize)
{
  string ret=cad;
  if(!rcad.empty() && unsigned(ret.size())<maxsize){
    while(unsigned(ret.size())<maxsize)ret=rcad+ret;
    if(unsigned(ret.size())>maxsize)ret=ret.substr(unsigned(ret.size())-maxsize);
  }
  return(ret);
}

//==============================================================================
/// Fills string on the end with another string.
//==============================================================================
std::string StrFillEnd(const std::string& cad,const std::string rcad
  ,unsigned maxsize)
{
  string ret=cad;
  if(!rcad.empty() && unsigned(ret.size())<maxsize){
    while(unsigned(ret.size())<maxsize)ret=ret+rcad;
    if(unsigned(ret.size())>maxsize)ret=ret.substr(0,maxsize);
  }
  return(ret);
}


//==============================================================================
/// Gets string without spaces at the beginning and end.
//==============================================================================
std::string StrTrim(const std::string& cad){
  string ret;
  int lsp=0,rsp=0;
  for(int c=0;c<int(cad.length())&&cad[c]==' ';c++)lsp++;
  for(int c=int(cad.length())-1;c<int(cad.length())&&cad[c]==' ';c--)rsp++;
  int size=int(cad.length())-(lsp+rsp);
  return(size>0? cad.substr(lsp,size): "");
}

//==============================================================================
/// Gets string without spaces at the beginning.
//==============================================================================
std::string StrTrimBegin(const std::string& cad){
  string ret;
  int lsp=0;
  for(int c=0;c<int(cad.length())&&cad[c]==' ';c++)lsp++;
  int size=int(cad.length())-(lsp);
  return(size>0? cad.substr(lsp,size): "");
}

//==============================================================================
/// Gets string without spaces at the end.
//==============================================================================
std::string StrTrimEnd(const std::string& cad){
  string ret;
  int rsp=0;
  for(int c=int(cad.length())-1;c<int(cad.length())&&cad[c]==' ';c--)rsp++;
  int size=int(cad.length())-(rsp);
  return(size>0? cad.substr(0,size): "");
}

//==============================================================================
/// Gets string without repeated spaces.
//==============================================================================
std::string StrTrimRepeated(const std::string& cad){
  string ret;
  bool lastsp=false;
  for(int c=0;c<int(cad.length());c++){
    const char let=cad[c];
    if(!lastsp || let!=' '){
      ret=ret+let;
      lastsp=(let==' ');
    }
  }
  return(ret);
}

//==============================================================================
/// Gets string without the character indicated.
//==============================================================================
std::string StrWithoutChar(const std::string& cad,char let){
  string ret;
  for(int c=0;c<int(cad.length());c++)if(cad[c]!=let)ret=ret+cad[c];
  return(ret);
}

//==============================================================================
/// Gets string with the string indicated n times.
//==============================================================================
std::string StrRepeat(const std::string& cad,unsigned count){
  string ret;
  for(unsigned c=0;c<count;c++)ret=ret+cad;
  return(ret);
}

//==============================================================================
/// Gets new string where all key substring was replaced by newcad.
//==============================================================================
std::string StrReplace(const std::string& cad,const std::string& key
  ,const std::string& newcad)
{
  string str=cad;
  int posini=0;
  int pos=int(str.substr(posini).find(key));
  int c=0;
  while(pos>=0){
    //:printf("Replace pos:%d substr[%s]\n",posini+pos,str.substr(posini).c_str());
    str=str.replace(posini+pos,key.length(),newcad);
    //:printf("  str[%s]\n",str.c_str());
    posini=posini+pos+int(newcad.length());
    pos=int(str.substr(posini).find(key));
    c++;
  }
  return(str);
}

//==============================================================================
/// Gets new string removing last part since key.
//==============================================================================
std::string StrRemoveAfter(const std::string& cad,const std::string& key){
  const int pos=int(cad.find(key));
  return(pos<0? cad: cad.substr(0,pos));
}

//==============================================================================
/// Gets new string removing first part until key.
//==============================================================================
std::string StrRemoveBefore(const std::string& cad,const std::string& key){
  const int pos=int(cad.find(key));
  return(pos<0? cad: cad.substr(pos+key.length()));
}

//==============================================================================
/// Replaces C-style escape sequences by normal text ("\n" -> "\\n").
/// Escape sequences: \a, \b, \f, \n, \r, \t, \v, \\, \', \".
//==============================================================================
std::string StrAddSlashes(const std::string& cad){
  string ret;
  const int len=int(cad.length());
  for(int c=0;c<len;c++){
    switch(cad[c]){
      case '\a': ret=ret+"\\a"; break;
      case '\b': ret=ret+"\\b"; break;
      case '\f': ret=ret+"\\f"; break;
      case '\n': ret=ret+"\\n"; break;
      case '\r': ret=ret+"\\r"; break;
      case '\t': ret=ret+"\\t"; break;
      case '\v': ret=ret+"\\v"; break;
      case '\\': ret=ret+"\\\\"; break;
      case '\'': ret=ret+"\\\'"; break;
      case '\"': ret=ret+"\\\""; break;
      default:   ret=ret+cad[c];
    }
  }
  return(ret);
}

//==============================================================================
/// Replaces text by C-style escape sequences ("\\n" -> "\n").
/// Escape sequences: \a, \b, \f, \n, \r, \t, \v, \\, \', \".
//==============================================================================
std::string StrStripSlashes(const std::string& cad){
  string ret;
  const int len=int(cad.length());
  for(int c=0;c<len;c++){
    if(cad[c]=='\\' && c+1<len){
      switch(cad[c+1]){
        case 'a':  ret=ret+"\a"; c++;  break;
        case 'b':  ret=ret+"\b"; c++;  break;
        case 'f':  ret=ret+"\f"; c++;  break;
        case 'n':  ret=ret+"\n"; c++;  break;
        case 'r':  ret=ret+"\r"; c++;  break;
        case 't':  ret=ret+"\t"; c++;  break;
        case 'v':  ret=ret+"\v"; c++;  break;
        case '\\': ret=ret+"\\"; c++;  break;
        case '\'': ret=ret+"\'"; c++;  break;
        case '\"': ret=ret+"\""; c++;  break;
        default:   ret=ret+cad[c];
      }
    }
    else ret=ret+cad[c];
  }
  return(ret);
}

//==============================================================================
/// Indicates if the string cad only contains characters in the string chars.
//==============================================================================
bool StrOnlyChars(const std::string& cad,const std::string& chars){
  bool ok=true;
  const unsigned nc=unsigned(chars.length());
  for(int c=0;c<int(cad.length()) && ok;c++){
    const char let=cad[c];
    unsigned c2=0;
    for(;c2<nc && chars[c2]!=let;c2++);
    if(c2>=nc)ok=false;
  }
  return(ok);
}

//==============================================================================
/// Loads lines from text file. Returns error code (0 no error).
//==============================================================================
int StrFileToVector(const std::string& file,std::vector<std::string>& lines){
  int error=0;
  ifstream pf;
  pf.open(file.c_str());
  if(pf){
    while(!pf.eof() && !error){
      char buff[2048];
      pf.getline(buff,2048);
      string tx=buff;
      lines.push_back(tx);
    } 
    if(!pf.eof()&&pf.fail())error=1; //-Error: Failure reading data from file.
    pf.close();
  }
  else error=2; //-Error: Cannot open the file.
  return(error);
}

//==============================================================================
/// Saves lines in a new text file. Returns error code (0 no error).
//==============================================================================
int StrVectorToFile(const std::string& file,const std::vector<std::string>& lines){
  int error=0;
  fstream pf;
  pf.open(file.c_str(),ios::binary|ios::out);
  if(!pf)error=3; //-Error: File could not be opened.
  else{
    const unsigned rows=unsigned(lines.size());
    for(unsigned r=0;r<rows && !error;r++){
      string tx=lines[r]+"\n";
      pf.write(tx.c_str(),tx.size());
      if(pf.fail())error=4; //-Error: File writing failure.
    }
    pf.close();
  }
  return(error);
}

//==============================================================================
/// Returns error code from StrFileToVector() or StrVectorToFile() in string.
//==============================================================================
std::string StrFileError(int error){
  switch(error){
    case 1: return("Error: Failure reading data from file.");
    case 2: return("Error: Cannot open the file.");
    case 3: return("Error: File could not be opened.");
    case 4: return("Error: File writing failure.");
  }
  return("Error: ???");
}

//==============================================================================
/// Returns the text until the indicated mark and saves the rest in text format.
//==============================================================================
std::string StrSplit(const std::string mark,std::string& text){
  const unsigned smark=unsigned(mark.size());
  int tpos=int(text.find(mark));
  string ret=(tpos>=0? text.substr(0,tpos): text);
  text=(tpos>=0? text.substr(tpos+smark): "");
  return(ret);
}

//==============================================================================
/// Returns the number of pieces of a string.
//==============================================================================
unsigned StrSplitCount(const std::string mark,std::string text){
  const unsigned smark=unsigned(mark.size());
  unsigned count=0;
  while(!text.empty()){
    int tpos=int(text.find(mark));
    //string ret=(tpos>=0? text.substr(0,tpos): text);
    text=(tpos>=0? text.substr(tpos+smark): "");
    count++;
  }
  return(count);
}

//==============================================================================
/// Returns the indicated piece of a string.
//==============================================================================
std::string StrSplitValue(const std::string mark,std::string text,unsigned value){
  const unsigned smark=unsigned(mark.size());
  string ret="";
  unsigned count=0;
  while(!text.empty()){
    int tpos=int(text.find(mark));
    if(count==value){
      ret=(tpos>=0? text.substr(0,tpos): text);
      text="";
    }
    else text=(tpos>=0? text.substr(tpos+smark): "");
    count++;
  }
  return(ret);
}

//==============================================================================
/// Loads string list in a vector and returns size of vector.
//==============================================================================
unsigned VectorSplitStr(const std::string mark,const std::string& text
  ,std::vector<std::string>& vec)
{
  string aux=text;
  while(!aux.empty()){
    string txv=StrSplit(mark,aux);
    if(!txv.empty())vec.push_back(txv.c_str());
  }
  return((unsigned)vec.size());
}

//==============================================================================
/// Loads unsigned list in a vector and returns size of vector.
//==============================================================================
unsigned VectorSplitInt(const std::string mark,const std::string& text
  ,std::vector<int>& vec)
{
  string aux=text;
  while(!aux.empty()){
    string txv=StrSplit(mark,aux);
    if(!txv.empty())vec.push_back(atoi(txv.c_str()));
  }
  return((unsigned)vec.size());
}

//==============================================================================
/// Loads double list in a vector and returns size of vector.
//==============================================================================
unsigned VectorSplitDouble(const std::string mark,const std::string& text
  ,std::vector<double>& vec)
{
  string aux=text;
  while(!aux.empty()){
    string txv=StrSplit(mark,aux);
    if(!txv.empty())vec.push_back(atof(txv.c_str()));
  }
  return((unsigned)vec.size());
}

//==============================================================================
/// Loads float list in a vector and returns size of vector.
//==============================================================================
unsigned VectorSplitFloat(const std::string mark,const std::string& text
  ,std::vector<float>& vec)
{
  string aux=text;
  while(!aux.empty()){
    string txv=StrSplit(mark,aux);
    if(!txv.empty())vec.push_back(float(atof(txv.c_str())));
  }
  return((unsigned)vec.size());
}

//==============================================================================
/// Set strings to lowercase.
//==============================================================================
void VectorLower(std::vector<std::string>& vec){
  const unsigned size=unsigned(vec.size());
  for(unsigned c=0;c<size;c++)vec[c]=StrLower(vec[c]);
}

//==============================================================================
/// Find string in a string vector vector since first position. 
/// Returns UINT_MAX when it was not found.
//==============================================================================
unsigned VectorFind(const std::string& key,const std::string mark
  ,const std::vector<std::string>& vec,unsigned first)
{
  unsigned c=first;
  const unsigned size=unsigned(vec.size());
  if(mark.empty())for(;c<size && vec[c]!=key;c++);
  else for(;c<size && StrRemoveAfter(vec[c],mark)!=key;c++);
  return(c<size? c: UINT_MAX);
}

//==============================================================================
/// Find string mask (using *, ?, |) in a string vector vector since first position. 
/// Returns UINT_MAX when it was not found.
//==============================================================================
unsigned VectorFindMask(const std::string& keymask,const std::string mark
  ,const std::vector<std::string>& vec,unsigned first)
{
  unsigned ret=UINT_MAX;
  const unsigned size=unsigned(vec.size());
  for(unsigned c=first;c<size && ret==UINT_MAX;c++){
    const string v=(mark.empty()? vec[c]: StrRemoveAfter(vec[c],mark));
    //printf("---> v:[%s]  keymask:[%s]\n",v.c_str(),keymask.c_str());
    const bool usemask=(int(keymask.find('?'))>=0 || int(keymask.find('*'))>=0 || int(keymask.find('|'))>=0);
    if(!usemask && v==keymask)ret=c;
    if(usemask && FileMask(v,keymask))ret=c;
    //printf("---> usemask:%d  FileMask:%d\n",(usemask?1:0),FileMask(v,keymask)?1:0);
  }
  return(ret);
}

//==============================================================================
/// Return the found value or empty string.
/// Removes first part of value until mark.
//==============================================================================
std::string GetVectorFind(const std::string& key,const std::string mark
  ,const std::vector<std::string>& vec,unsigned first)
{
  const unsigned c=VectorFind(key,mark,vec,first);
  return(c!=UINT_MAX? (mark.empty()? vec[c]: StrRemoveBefore(vec[c],mark)): string(""));
}


//==============================================================================
/// Find unsigned value in a vector since first position. 
/// Returns UINT_MAX when it was not found.
//==============================================================================
unsigned VectorFind(const unsigned key,const std::vector<unsigned>& vec
  ,unsigned first)
{
  unsigned c=first;
  const unsigned size=unsigned(vec.size());
  for(;c<size && vec[c]!=key;c++);
  return(c<size? c: UINT_MAX);
}

//==============================================================================
/// Find float value in a vector since first position. 
/// Returns UINT_MAX when it was not found.
//==============================================================================
unsigned VectorFind(const float key,const std::vector<float>& vec
  ,unsigned first)
{
  unsigned c=first;
  const unsigned size=unsigned(vec.size());
  for(;c<size && vec[c]!=key;c++);
  return(c<size? c: UINT_MAX);
}

//==============================================================================
/// Find double value in a vector since first position. 
/// Returns UINT_MAX when it was not found.
//==============================================================================
unsigned VectorFind(const double key,const std::vector<double>& vec
  ,unsigned first)
{
  unsigned c=first;
  const unsigned size=unsigned(vec.size());
  for(;c<size && vec[c]!=key;c++);
  return(c<size? c: UINT_MAX);
}


//==============================================================================
/// Returns first double value after "pretex".
//==============================================================================
double GetFirstValueDouble(std::string tex,std::string pretex){
  if(!pretex.empty()){//-Elimina texto previo si lo hubiera.
    int pre=int(tex.find(pretex));
    if(pre>=0)tex=tex.substr(pre);
  }
  int pini=int(strcspn(tex.c_str(),"0123456789-"));//-Localiza principio de numero.
  tex=tex.substr(pini);
  int len=int(strspn(tex.c_str(),"0123456789-."));//-Calcula longitud de numero.
  return(atof(tex.substr(0,len).c_str()));
}

//==============================================================================
/// Returns first double value after "pretex" and returns the remaining text.
//==============================================================================
double GetFirstValueDouble(std::string tex,std::string& endtex
  ,std::string pretex)
{
  if(!pretex.empty()){//-Elimina texto previo si lo hubiera.
    int pre=int(tex.find(pretex));
    if(pre>=0)tex=tex.substr(pre);
  }
  int pini=int(strcspn(tex.c_str(),"0123456789-"));//-Localiza principio de numero.
  tex=tex.substr(pini);
  int len=int(strspn(tex.c_str(),"0123456789-."));//-Calcula longitud de numero.
  endtex=tex.substr(len);
  return(atof(tex.substr(0,len).c_str()));
}

//==============================================================================
/// Returns first int value after "pretex".
//==============================================================================
int GetFirstValueInt(std::string tex,std::string pretex){
  if(!pretex.empty()){//-Elimina texto previo si lo hubiera.
    int pre=int(tex.find(pretex));
    if(pre>=0)tex=tex.substr(pre);
  }
  int pini=int(strcspn(tex.c_str(),"0123456789-"));//-Localiza principio de numero.
  tex=tex.substr(pini);
  int len=int(strspn(tex.c_str(),"0123456789-"));//-Calcula longitud de numero.
  return(atoi(tex.substr(0,len).c_str()));
}

//==============================================================================
/// Returns first int value after "pretex" and returns the remaining text.
//==============================================================================
int GetFirstValueInt(std::string tex,std::string& endtex,std::string pretex){
  if(!pretex.empty()){//-Elimina texto previo si lo hubiera.
    int pre=int(tex.find(pretex));
    if(pre>=0)tex=tex.substr(pre);
  }
  int pini=int(strcspn(tex.c_str(),"0123456789-"));//-Localiza principio de numero.
  tex=tex.substr(pini);
  int len=int(strspn(tex.c_str(),"0123456789-"));//-Calcula longitud de numero.
  endtex=tex.substr(len);
  return(atoi(tex.substr(0,len).c_str()));
}

//==============================================================================
/// Returns first text between "pretex" and "endtex" and returns the remaining text.
//==============================================================================
std::string GetFirstTextBetween(std::string tex,std::string& resttex
  ,std::string pretex,std::string endtex)
{
  string txv;
  if(!pretex.empty()){//-Elimina texto previo si lo hubiera incluyendo pretex.
    int pre=int(tex.find(pretex));
    if(pre>=0)tex=tex.substr(pre+int(pretex.size()));
    //printf("tex=[%s]\n",tex.c_str());
  }
  if(endtex.empty())txv=tex;
  else{
    int pos=int(tex.find(endtex));
    if(pos>=0){
      txv=tex.substr(0,pos);
      tex=tex.substr(pos);
    }
    else{//-Requested text not found.
      txv="";
    } 
  }
  resttex=tex;
  return(txv);
}


//==============================================================================
/// Returns key from "key=value".
//==============================================================================
unsigned Split2pVector(const std::string& text,std::vector<std::string>& vec){
  string aux=text;
  string keyval;
  while(!aux.empty()){
    string txv=StrSplit(":",aux);
    if(int(txv.find("="))>=0){
      if(!keyval.empty())vec.push_back(keyval);
      keyval=txv;
    }
    else if(!keyval.empty()){
      keyval=keyval+":"+txv;
    }
  }
  if(!keyval.empty())vec.push_back(keyval);
  return(unsigned(vec.size()));
}

//==============================================================================
/// Returns key from "key=value".
//==============================================================================
std::string Split2pKey(const std::string& text){
  return(StrRemoveAfter(text,"="));
}

//==============================================================================
/// Returns value from "key=value".
//==============================================================================
std::string Split2pValue(const std::string& text){
  return(StrRemoveBefore(text,"="));
}

//==============================================================================
/// Returns tdouble3 value from "float:float:float" or "key=float:float:float".
//==============================================================================
tdouble3 Split2pDouble3(std::string text){
  //printf("[%s]",text.c_str());
  string v1=StrRemoveAfter(text,":"); text=text.substr(v1.length()); text=StrRemoveBefore(text,":");
  v1=StrRemoveBefore(v1,"=");
  //printf("  v1:[%s] text=[%s]  ",v1.c_str(),text.c_str());
  string v2=StrRemoveAfter(text,":"); text=text.substr(v2.length()); text=StrRemoveBefore(text,":");
  string v3=StrRemoveAfter(text,":");
  //printf("=[%s]:[%s]:[%s]\n",v1.c_str(),v2.c_str(),v3.c_str());
  return(TDouble3(atof(v1.c_str()),atof(v2.c_str()),atof(v3.c_str())));
}

//==============================================================================
/// Returns true when some value is invalid.
//==============================================================================
bool Split2pDouble3Error(std::string text){
  string v1=StrRemoveAfter(text,":"); text=text.substr(v1.length()); text=StrRemoveBefore(text,":");
  v1=StrRemoveBefore(v1,"=");
  string v2=StrRemoveAfter(text,":"); text=text.substr(v2.length()); text=StrRemoveBefore(text,":");
  string v3=StrRemoveAfter(text,":");
  bool err=(v1.empty() || v2.empty() || v3.empty());
  err=(err || !StrIsRealNumber(v1) || !StrIsRealNumber(v2) || !StrIsRealNumber(v3));
  return(err);
}


//==============================================================================
/// Compares version numbers and returns -1:1<v2, 0:v1=v2, 1:v1>v2.
//==============================================================================
int CompareVersions(std::string v1,std::string v2){
  int ret=0;
  if(!v1.empty() && (v1[0]=='v' || v1[0]=='V'))v1=v1.substr(1);
  if(!v2.empty() && (v2[0]=='v' || v2[0]=='V'))v2=v2.substr(1);
  if(v1.empty() && v2.empty())ret=0;
  else if(v1.empty())ret=-1;
  else if(v2.empty())ret=1;
  else{
    vector<int> vv1,vv2;
    fun::VectorSplitInt(".",v1,vv1);
    fun::VectorSplitInt(".",v2,vv2);
    const unsigned n1=unsigned(vv1.size());
    const unsigned n2=unsigned(vv2.size());
    const unsigned n=max(n1,n2);
    for(unsigned c=0;c<n && !ret;c++){
      const int a1=(c<n1? vv1[c]: 0);
      const int a2=(c<n2? vv2[c]: 0);
      if(a1<a2)ret=-1;
      else if(a1>a2)ret=1;
    }
  }
  return(ret);
}


//==============================================================================
/// Returns variable and its value in text format.
//==============================================================================
std::string VarStr(const std::string& name,const char* value){
  return(name+"=\""+value+"\"");
}
//==============================================================================
std::string VarStr(const std::string& name,const std::string& value){
  return(name+"=\""+value+"\""); 
}
//==============================================================================
std::string VarStr(const std::string& name,float value){ 
  //return(name+"="+FloatStr(value)); 
  return(name+"="+RealStr(value));
}
//==============================================================================
std::string VarStr(const std::string& name,tfloat3 value){ 
  //return(name+"=("+FloatStr(value.x)+","+FloatStr(value.y)+","+FloatStr(value.z)+")"); 
  return(name+"=("+RealStr(value.x)+","+RealStr(value.y)+","+RealStr(value.z)+")"); 
}
//==============================================================================
std::string VarStr(const std::string& name,double value){ 
  //return(name+"="+DoubleStr(value)); 
  return(name+"="+RealStr(value)); 
}
//==============================================================================
std::string VarStr(const std::string& name,tdouble3 value){ 
  //return(name+"=("+DoubleStr(value.x)+","+DoubleStr(value.y)+","+DoubleStr(value.z)+")");
  return(name+"=("+RealStr(value.x)+","+RealStr(value.y)+","+RealStr(value.z)+")");
}
//==============================================================================
std::string VarStr(const std::string& name,bool value){ 
  return(name+"="+(value? "True": "False")+""); 
}
//==============================================================================
std::string VarStr(const std::string& name,int value){
  char cad[30];
  sprintf(cad,"=%d",value);
  return(name+cad);
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned value){
  char cad[30];
  sprintf(cad,"=%u",value);
  return(name+cad);
}
//==============================================================================
std::string VarKStr(const std::string& name,unsigned value){
  return(name+"="+KintStr(value));
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned n,const int* values
  ,std::string size)
{
  string tex=name+"["+(size=="?"? UintStr(n): size)+"]=[";
  for(unsigned c=0;c<n;c++)tex=tex+(c? ",": "")+fun::IntStr(values[c]);
  return(tex+"]");
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned n,const unsigned* values
  ,std::string size)
{
  string tex=name+"["+(size=="?"? UintStr(n): size)+"]=[";
  for(unsigned c=0;c<n;c++)tex=tex+(c? ",": "")+fun::UintStr(values[c]);
  return(tex+"]");
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned n,const ullong* values
  ,std::string size)
{
  string tex=name+"["+(size=="?"? UintStr(n): size)+"]=[";
  for(unsigned c=0;c<n;c++)tex=tex+(c? ",": "")+fun::UlongStr(values[c]);
  return(tex+"]");
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned n,const word* values
  ,std::string size)
{
  string tex=name+"["+(size=="?"? UintStr(n): size)+"]=[";
  for(unsigned c=0;c<n;c++)tex=tex+(c? ",": "")+fun::UintStr(values[c]);
  return(tex+"]");
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned n,const float* values
  ,std::string size,const char* fmt)
{
  string tex=name+"["+(size=="?"? UintStr(n): size)+"]=[";
  for(unsigned c=0;c<n;c++)tex=tex+(c? ",": "")+fun::FloatStr(values[c],fmt);
  return(tex+"]");
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned n,const double* values
  ,std::string size,const char* fmt)
{
  string tex=name+"["+(size=="?"? UintStr(n): size)+"]=[";
  for(unsigned c=0;c<n;c++)tex=tex+(c? ",": "")+fun::DoubleStr(values[c],fmt);
  return(tex+"]");
}
//==============================================================================
std::string VarStr(const std::string& name,unsigned n,const tdouble3* values
  ,std::string size,const char* fmt)
{
  string tex=name+"["+(size=="?"? UintStr(n): size)+"]=[";
  for(unsigned c=0;c<n;c++)tex=tex+(c? ", ": "")+"("+fun::Double3xStr(values[c],fmt)+")";
  return(tex+"]");
}
//==============================================================================
std::string VarStr(const std::string& name,const std::vector<int>& values
  ,std::string size)
{
  return(VarStr(name,unsigned(values.size()),values.data(),size));
}
//==============================================================================
std::string VarStr(const std::string& name,const std::vector<unsigned>& values
  ,std::string size)
{
  return(VarStr(name,unsigned(values.size()),values.data(),size));
}
//==============================================================================
std::string VarStr(const std::string& name,const std::vector<double>& values
  ,std::string size)
{
  return(VarStr(name,unsigned(values.size()),values.data(),size));
}
//==============================================================================
std::string VarStr(const std::string& name,const std::vector<tdouble3>& values
  ,std::string size,const char* fmt)
{
  return(VarStr(name,unsigned(values.size()),values.data(),size,fmt));
}

//==============================================================================
/// Prints on the screen a variable with its value.
//==============================================================================
void PrintVar(const std::string& name,const char* value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,const std::string& value
  ,const std::string& post)
{
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,float value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,double value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,tfloat3 value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,tdouble3 value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,bool value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,int value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}
//==============================================================================
void PrintVar(const std::string& name,unsigned value,const std::string& post){
  printf("%s%s",VarStr(name,value).c_str(),post.c_str());
}

//==============================================================================
/// Returns JSON object as string.
//==============================================================================
std::string JSONObject(const std::vector<std::string>& properties){
  const unsigned size=unsigned(properties.size());
  if(!size)return("{ }");
  string tx="{ ";
  for(unsigned c=0;c<size;c++){
    if(c)tx=tx+", ";
    tx=tx+StrTrim(properties[c]);
  }
  tx=tx+" }";
  return(tx);
}

//==============================================================================
/// Returns JSON array as string.
//==============================================================================
std::string JSONArray(const std::vector<std::string>& values){
  const unsigned size=unsigned(values.size());
  if(!size)return("[ ]");
  string tx="[ ";
  for(unsigned c=0;c<size;c++){
    if(c)tx=tx+", ";
    tx=tx+StrTrim(values[c]);
  }
  tx=tx+" ]";
  return(tx);
}


//##############################################################################
//##############################################################################
//##############################################################################
//==============================================================================
/// Returns information about a file, indicates whether file or directory.
/// 0:No exists, 1:Directory, 2:File
//==============================================================================
int FileType(const std::string& name){
  int ret=0;
  struct stat stfileinfo;
  int intstat=stat(name.c_str(),&stfileinfo);
  if(intstat==0){
    if(stfileinfo.st_mode&S_IFDIR)ret=1;
    if(stfileinfo.st_mode&S_IFREG)ret=2;
  }
  else if(FileSize(name)>=0)ret=2; //-Solution for 4GB files unsupported by stat().
  return(ret);
}

//==============================================================================
/// Returns time of last modification in a file.
/// 0:It is not a valid file.
//==============================================================================
ullong FileModifTime(const std::string& name){
  ullong ret=0;
  struct stat stfileinfo;
  int intstat=stat(name.c_str(),&stfileinfo);
  if(intstat==0 && stfileinfo.st_mode&S_IFREG)ret=ullong(stfileinfo.st_mtime);
  return(ret);
}

//==============================================================================
/// Returns size of file or -1 in case of error.
//==============================================================================
llong FileSize(const std::string& name){
  llong size=-1;
  std::ifstream fsrc(name.c_str(),std::ifstream::ate|std::ios::binary);
  if(fsrc)size=llong(fsrc.tellg());
  return(size);
}


//==============================================================================
/// Returns current directory.
//==============================================================================
std::string GetCurrentDir(){
  char buff[FILENAME_MAX];
  #ifdef WIN32
  char* ret=_getcwd(buff,FILENAME_MAX);
  #else
  char* ret=getcwd(buff,FILENAME_MAX);
  #endif
  //string current_dir(buff);
  return(ret? buff: "");
}

//==============================================================================
/// Creates directory in current directory. Returns no zero in case of error.
//==============================================================================
int Mkdir(const std::string& dirname){
  int ret=0;
  #ifdef WIN32
  ret=_mkdir(dirname.c_str());
  #else
  ret=mkdir(dirname.c_str(),0777);
  #endif
  //:printf("----> MKdir(%s) -> %d\n",dirname.c_str(),ret);
  return(ret);
}

//==============================================================================
/// Creates full path in current directory. Returns no zero in case of error.
//==============================================================================
int MkdirPath(std::string path){
  int ret=0;
  //:printf("\n--> path: [%s]\n",path.c_str());
  for(unsigned c=0;c<unsigned(path.size());c++)if(path[c]=='\\')path[c]='/';
  //:printf("----> path: [%s]\n",path.c_str());
  if(!path.empty() && !DirExists(path)){
    string path0;
    string aux=path;
    #ifndef WIN32
      const bool linuxroot=(path[0]=='/');
    #else
      const bool linuxroot=false;
    #endif
    while(!aux.empty()){
      string dir=StrSplit("/",aux);
      //:printf("------> dir: [%s]\n",dir.c_str());
      if(!dir.empty() && dir!="."){
        if(path0.empty() && !linuxroot)path0=dir; else path0=path0+"/"+dir;
        //:printf("------> path0: [%s]\n",path0.c_str());
        if(dir!=".." && dir[dir.size()-1]!=':' && !DirExists(path0)){
          int ret2=Mkdir(path0);
          if(!ret)ret=ret2;
        }
      }
    }
  }
  //:printf("----> MkdirPath: %d\n",ret);
  return(ret);
}


//==============================================================================
/// Returns the parent directory with its path. E.g. /saa/file.x  -->  /saa
//==============================================================================
std::string GetDirParent(const std::string& fullfile){
  string dir;
  int pos=int(fullfile.find_last_of("/"));
  if(pos<=0)pos=int(fullfile.find_last_of("\\"));
  if(pos>0)dir=fullfile.substr(0,pos);
  return(dir);
}

//==============================================================================
/// Returns the path of file or directory. E.g. /saa/file.x  -->  /saa/
//==============================================================================
std::string GetParentPath(const std::string& fullfile){
  string dir;
  int pos=int(fullfile.find_last_of("/"));
  if(pos<0)pos=int(fullfile.find_last_of("\\"));
  if(pos>=0)dir=fullfile.substr(0,pos+1);
  return(dir);
}

//==============================================================================
/// Returns the canonical path of pathbase+"//"+path
//==============================================================================
std::string GetCanonicalPath(std::string pathbase,std::string path){
  #ifdef WIN32
    if(path.size()>=2 && path[1]==':')pathbase="";
  #else
    if(path.size()>=1 && path[0]=='/')pathbase="";
  #endif
  string dir;
  while(!pathbase.empty() || !path.empty()){
    string text;
    if(!pathbase.empty()){ text=pathbase; pathbase=""; }
    else{ text=path; path=""; }
    while(!text.empty()){
      const int tpos=(int)std::min((unsigned)text.find("/"),(unsigned)text.find("\\"));
      //:printf("--> [%s] tpos:%d -> ",text.c_str(),tpos);
      string ret=(tpos>=0? text.substr(0,tpos): text);
      text=(tpos>=0? text.substr(tpos+1): "");
      //:printf("[%s][%s]  ",ret.c_str(),text.c_str());
      if(!ret.empty()){
        if(ret!="."){
          if(ret==".."){
            bool root=(!dir.empty() && dir[0]=='/');
            dir=GetDirParent(dir);
            if(dir.empty() && root)dir="/";
          } 
          else dir=dir+(!dir.empty() && dir[dir.size()-1]!='/'? "/": "")+ret;
        }
      }
      else if(dir.empty())dir="/";
      //:printf("dir:[%s]\n",dir.c_str());
    }
  }
  return(dir);
}

//==============================================================================
/// Returns the path with indicated levels.
//==============================================================================
std::string GetPathLevels(std::string path,unsigned levels){
  string dir="";
  path=GetDirWithoutSlash(path);
  bool root=(!path.empty() && (path[0]=='/' || path[0]=='\\'));
  if(root)path=path.substr(1,path.length()-1);
  for(unsigned c=0;c<levels && !path.empty();c++){
    string sdir=fun::GetFile(path);
    //:printf("%d> path:[%s]  sdir:[%s]\n",c,path.c_str(),sdir.c_str());
    if(!sdir.empty()){
      if(dir.empty())dir=sdir;
      else dir=sdir+"/"+dir;
    }
    path=fun::GetDirParent(path);
    if(path.empty() && root)dir=string("/")+dir;
    //:printf("%d> dir:[%s]  path:[%s]\n",c,dir.c_str(),path.c_str());
  }
  if(!path.empty() && dir[0]!='/')dir=string(".../")+dir;
  return(dir);
}

//==============================================================================
/// Returns the filename or directory of a path.
//==============================================================================
std::string GetFile(const std::string& ruta){
  string file;
  int c;
  for(c=int(ruta.size())-1;c>=0 && ruta[c]!='\\' && ruta[c]!='/';c--);
  file=(c<0? ruta: ruta.substr(c+1));
  return(file);
}

//==============================================================================
/// Returns the path with slash.
//==============================================================================
std::string GetDirWithSlash(const std::string& ruta){
  string rut=ruta;
  if(!ruta.empty()){
    char last=ruta[ruta.length()-1];
    if(last!='\\' && last!='/')rut=ruta+"/";
  }
  return(rut);
}

//==============================================================================
/// Returns the path without slash.
//==============================================================================
std::string GetDirWithoutSlash(const std::string& ruta){
  char last=ruta[ruta.length()-1];
  if(last=='\\' || last=='/')return(ruta.substr(0,ruta.length()-1));
  return(ruta);
}

//==============================================================================
/// Returns the extension of a file.
//==============================================================================
std::string GetExtension(const std::string& file){
  string ext;
  int pos=(int)file.find_last_of(".");
  int posmin=std::max((int)file.find_last_of("/"),(int)file.find_last_of("\\"));
  if(pos>=0 && pos>posmin)ext=file.substr(pos+1);
  return(ext);
}

//==============================================================================
/// Returns the path of a file without the extension (and without the point).
//==============================================================================
std::string GetWithoutExtension(const std::string& ruta){
  int pos=(int)ruta.find_last_of(".");
  int posmin=std::max((int)ruta.find_last_of("/"),(int)ruta.find_last_of("\\"));
  return(pos>=0 && pos>posmin? ruta.substr(0,pos): ruta);
}

//==============================================================================
/// Returns the parent directory, name and extension of a file.
//==============================================================================
void GetFileNameSplit(const std::string& file,std::string& dir
  ,std::string& fname,std::string& fext)
{
  dir=GetDirParent(file);
  fname=GetFile(file);
  fext=GetExtension(fname);
  if(!fext.empty())fname=fname.substr(0,fname.size()-fext.size()-1);
}

//==============================================================================
/// Adds extension (without point) to the path of a file.
//==============================================================================
std::string AddExtension(const std::string& file,const std::string& ext){
  string file2=file;
  if(file2.empty() || file2[file2.length()-1]!='.')file2+='.';
  file2+=ext;
  return(file2);
}

//==============================================================================
/// Returns the filename with number.
//==============================================================================
std::string FileNameSec(std::string fname,unsigned fnumber){
  string fext=GetExtension(fname);
  if(!fext.empty())fname=fname.substr(0,fname.size()-fext.size()-1);
  if(fnumber!=UINT_MAX){
    char cad[64];
    sprintf(cad,"_%04d.",fnumber);
    fname=fname+cad;
  }
  else fname=fname+"_????.";
  return(fname+fext);
}

//==============================================================================
/// Returns the first filename with number  that does not exist.
/// E.g.: GetNewFileName("DBG_name_%04d.dat")
//==============================================================================
std::string GetNewFileName(std::string fnamefmt,unsigned initialnum){
  string file0;
  string file=PrintStr(fnamefmt.c_str(),initialnum);
  while(FileExists(file) && file0!=file){
    initialnum++;
    file0=file;
    file=PrintStr(fnamefmt.c_str(),initialnum);
  }
  if(file==file0)Run_ExceptioonFileFun("Error generation new file name.",file);
  return(file);
}

//==============================================================================
/// Returns the filename with a requested size of characters.
//==============================================================================
std::string ShortFileName(const std::string& file,unsigned maxlen,bool withpoints){
  string file2;
  if(file.length()<=maxlen)file2=file;
  else{
    file2=file.substr(file.length()-maxlen);
    int pos1=(int)file2.find("\\");
    int pos2=(int)file2.find("/");
    if(pos1<0||(pos2>=0&&pos2<pos1))pos1=pos2;
    if(pos1>=0)file2=file2.substr(pos1);
    if(withpoints){
      if(file2.length()+3>maxlen)file2=ShortFileName(file2,maxlen-3,false);
      file2=string("...")+file2;
    }
  }
  return(file2);
}

//==============================================================================
/// Returns text and filename with a requested size of characters.
//==============================================================================
std::string TextWithShortFileName(const std::string& txpre
  ,const std::string& txpos,const std::string& file,unsigned maxlen)
{
  int size=int(txpre.size())+int(txpos.size());
  int smax=std::max(int(10),int(maxlen)-size);
  return(txpre+fun::ShortFileName(file,unsigned(smax))+txpos);
}

//==============================================================================
/// Indicates whether there is concordance between filename and mask.
///  Following special characters can be used:
///   - '?': Replaces for any character.
///   - '*': Replaces one or several characters to zero.
///   - '|': Allows to indicate several masks. Example: *.vtk|*.ply
//==============================================================================
bool FileMask(std::string text,std::string mask){
  /*/-Removes '*' consecutives.
  int pos=(int)mask.find("**");
  while(pos>=0){
    mask=mask.substr(0,pos)+mask.substr(pos+1);
    pos=(int)mask.find("**");
  }*/
  //-Checks multiple masks.
  int pos=(int)mask.find("|");
  if(pos>=0)return(FileMask(text,mask.substr(0,pos))||FileMask(text,mask.substr(pos+1)));
  else{
  //-Checks correlation of text with mask.
    int stext=(int)text.length();
    int smask=(int)mask.length();
    if(!stext&&!smask)return(true);
    else if(smask==1&&mask[0]=='*')return(true);
    else if((smask&&!stext)||(!smask&&stext))return(false);
    else if(mask[0]!='*'){
      if(mask[0]=='?'||mask[0]==text[0])return(FileMask(text.substr(1),mask.substr(1)));
      else return(false);
    }
    else{
      bool res=false;
      for(int c=0;c<stext;c++)res|=FileMask(text.substr(c),mask.substr(1));
      return(res);
    }
  }
} 

//==============================================================================
/// Copy one file in binary mode. Returns no zero in case of error.
//==============================================================================
int CpyFile(std::string src,const std::string dest){
  std::ifstream fsrc(src.c_str(),std::ios::binary);
  if(fsrc){
    std::ofstream fdest(dest.c_str(),std::ios::binary);
    fdest << fsrc.rdbuf();
    return(fsrc && fdest? 0: 1);
  }
  return(1);
}


//##############################################################################
//##############################################################################
//##############################################################################
//==============================================================================
/// Returns the type of codification using BigEndian or LittleEndian.
//==============================================================================
TpByteOrder GetByteOrder(){
  int i=1;
  return(*((char*)&i)==1? LittleEndian: BigEndian);
}

//==============================================================================
/// Set the order of the bytes to exchange BigEndian and LittleEndian.
//==============================================================================
void SetByteOrder32(int* data,int count,int* result){
  for(int c=0;c<count;c++){
    unsigned int v=((unsigned int*)data)[c];
    result[c]=((v<<24)&0xFF000000)|((v<<8)&0x00FF0000)|((v>>8)&0x0000FF00)|((v>>24)&0x000000FF);
  }
}
//==============================================================================
/// Set the order of the bytes to exchange BigEndian and LittleEndian.
//==============================================================================
void SetByteOrder16(short* data,int count,short* result){
  for(int c=0;c<count;c++){
    unsigned short v=((unsigned short*)data)[c];
    result[c]=((v<<8)&0xFF00)|((v>>8)&0x00FF);
  }
}


//==============================================================================
/// Resizes the allocated memory, keeping the data.
//==============================================================================
byte* ResizeAlloc(byte* data,unsigned ndata,unsigned newsize){
  byte* data2=new byte[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(byte)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
word* ResizeAlloc(word* data,unsigned ndata,unsigned newsize){
  word* data2=new word[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(word)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
unsigned* ResizeAlloc(unsigned* data,unsigned ndata,unsigned newsize){
  unsigned* data2=new unsigned[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(unsigned)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tuint2* ResizeAlloc(tuint2* data,unsigned ndata,unsigned newsize){
  tuint2* data2=new tuint2[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tuint2)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tuint3* ResizeAlloc(tuint3* data,unsigned ndata,unsigned newsize){
  tuint3* data2=new tuint3[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tuint3)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tuint4* ResizeAlloc(tuint4* data,unsigned ndata,unsigned newsize){
  tuint4* data2=new tuint4[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tuint4)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
int* ResizeAlloc(int* data,unsigned ndata,unsigned newsize){
  int* data2=new int[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(unsigned)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tint2* ResizeAlloc(tint2* data,unsigned ndata,unsigned newsize){
  tint2* data2=new tint2[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tint2)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tint3* ResizeAlloc(tint3* data,unsigned ndata,unsigned newsize){
  tint3* data2=new tint3[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tint3)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
float* ResizeAlloc(float* data,unsigned ndata,unsigned newsize){
  float* data2=new float[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(float)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tfloat2* ResizeAlloc(tfloat2* data,unsigned ndata,unsigned newsize){
  tfloat2* data2=new tfloat2[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tfloat2)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tfloat3* ResizeAlloc(tfloat3* data,unsigned ndata,unsigned newsize){
  tfloat3* data2=new tfloat3[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tfloat3)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tfloat4* ResizeAlloc(tfloat4* data,unsigned ndata,unsigned newsize){
  tfloat4* data2=new tfloat4[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tfloat4)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
double* ResizeAlloc(double* data,unsigned ndata,unsigned newsize){
  double* data2=new double[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(double)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tdouble2* ResizeAlloc(tdouble2* data,unsigned ndata,unsigned newsize){
  tdouble2* data2=new tdouble2[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tdouble2)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tdouble3* ResizeAlloc(tdouble3* data,unsigned ndata,unsigned newsize){
  tdouble3* data2=new tdouble3[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tdouble3)*ndata);
  delete[] data;
  return(data2);
}
//==============================================================================
tdouble4* ResizeAlloc(tdouble4* data,unsigned ndata,unsigned newsize){
  tdouble4* data2=new tdouble4[newsize];
  ndata=std::min(ndata,newsize);
  if(ndata)memcpy(data2,data,sizeof(tdouble4)*ndata);
  delete[] data;
  return(data2);
}


//==============================================================================
/// Returns array converted to tfloat3 in allocated memory with new tfloat3[].
//==============================================================================
tfloat3* NewToTFloat3(const tdouble3* data,unsigned ndata){
  tfloat3* v=new tfloat3[ndata];
  for(unsigned c=0;c<ndata;c++)v[c]=ToTFloat3(data[c]);
  return(v);
}

//==============================================================================
/// Returns array converted to tdouble3 in allocated memory with new tdouble3[].
//==============================================================================
tdouble3* NewToTDouble3(const tfloat3* data,unsigned ndata){
  tdouble3* v=new tdouble3[ndata];
  for(unsigned c=0;c<ndata;c++)v[c]=ToTDouble3(data[c]);
  return(v);
}


//==============================================================================
/// Returns length of vector.
//==============================================================================
float Length(const tfloat3& v){
  return(sqrt(v.x*v.x+v.y*v.y+v.z*v.z));
}
//==============================================================================
/// Returns length of vector.
//==============================================================================
double Length(const tdouble3& v){
  return(sqrt(v.x*v.x+v.y*v.y+v.z*v.z));
}


//==============================================================================
/// Returns if float value is + or - infinity.
//==============================================================================
bool IsInfinity(float v){
  return(std::numeric_limits<float>::has_infinity
    && (v==std::numeric_limits<float>::infinity() || v==-std::numeric_limits<float>::infinity()));
  //return(v > FLT_MAX || v < -FLT_MAX); //-Otra opcion mas sencilla.
}

//==============================================================================
/// Returns if double value is + or - infinity.
//==============================================================================
bool IsInfinity(double v){
  return(std::numeric_limits<float>::has_infinity
    && (v==std::numeric_limits<float>::infinity() || v==-std::numeric_limits<float>::infinity()));
  //return(v > DBL_MAX || v < -DBL_MAX); //-Otra opcion mas sencilla.
}

//==============================================================================
/// Returns true when float value is Not a Number (NaN).
//==============================================================================
bool IsNAN(float v){
  return(std::isnan(v));
  //return(v!=v);  //-Faster but unreliable according to the compiler when using -ffast-math.
}

//==============================================================================
/// Returns true when double value is Not a Number (NaN).
//==============================================================================
bool IsNAN(double v){
  return(std::isnan(v));
  //return(v!=v);  //-Faster but unreliable according to the compiler when using -ffast-math.
}

//==============================================================================
/// Returns true when some float value is Not a Number (NaN).
//==============================================================================
bool IsNAN(const tfloat3& v){
  return(std::isnan(v.x) || std::isnan(v.y) || std::isnan(v.z));
  //return(v.x!=v.x || v.y!=v.y || v.z!=v.z); //-Faster but unreliable using -ffast-math.
}

//==============================================================================
/// Returns true when some double value is Not a Number (NaN).
//==============================================================================
bool IsNAN(const tdouble3& v){
  return(std::isnan(v.x) || std::isnan(v.y) || std::isnan(v.z));
  //return(v.x!=v.x || v.y!=v.y || v.z!=v.z); //-Faster but unreliable using -ffast-math.
}

//==============================================================================
/// Returns v1 is equal to v2 according a tolerance value.
//==============================================================================
bool IsEqual(float v1,float v2,float tolerance){
  return(fabs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is equal to v2 according a tolerance value.
//==============================================================================
bool IsEqual(double v1,double v2,double tolerance){
  return(fabs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is greater than v2 or equal to v2 according a tolerance value.
//==============================================================================
bool IsGtEqual(float v1,float v2,float tolerance){
  return(v1>=v2 || fabs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is greater than v2 or equal to v2 according a tolerance value.
//==============================================================================
bool IsGtEqual(double v1,double v2,double tolerance){
  return(v1>=v2 || fabs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is greater than v2 or equal to v2 according a tolerance value.
//==============================================================================
bool IsGtEqual(tdouble3 v1,tdouble3 v2,double tolerance){
  return(v1>=v2 || Double3ToAbs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is less than v2 or equal to v2 according a tolerance value.
//==============================================================================
bool IsLtEqual(float v1,float v2,float tolerance){
  return(v1<=v2 || fabs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is less than v2 or equal to v2 according a tolerance value.
//==============================================================================
bool IsLtEqual(double v1,double v2,double tolerance){
  return(v1<=v2 || fabs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is less than v2 or equal to v2 according a tolerance value.
//==============================================================================
bool IsLtEqual(tdouble3 v1,tdouble3 v2,double tolerance){
  return(v1<=v2 || Double3ToAbs(v1-v2)<=tolerance);
}

//==============================================================================
/// Returns v1 is less than v2 according a tolerance value.
//==============================================================================
bool IsLt(tdouble3 v1,tdouble3 v2,double tolerance){
  return(v1<v2 || Double3ToAbs(v1-v2)<tolerance);
}

//==============================================================================
/// Returns v1 is equal to v2 according a tolerance value.
//==============================================================================
bool IsEqual(const tfloat3& v1,const tfloat3& v2,float tolerance){
  return(IsEqual(v1.x,v2.x,tolerance) && IsEqual(v1.y,v2.y,tolerance)
    && IsEqual(v1.z,v2.z,tolerance));
}

//==============================================================================
/// Returns v1 is equal to v2 according a tolerance value.
//==============================================================================
bool IsEqual(const tdouble3& v1,const tdouble3& v2,double tolerance){
  return(IsEqual(v1.x,v2.x,tolerance) && IsEqual(v1.y,v2.y,tolerance)
    && IsEqual(v1.z,v2.z,tolerance));
}

//==============================================================================
/// Returns v1 is equal to v2 according a tolerance value.
//==============================================================================
bool IsEqual(const tdouble4& v1,const tdouble4& v2,double tolerance){
  return(IsEqual(v1.x,v2.x,tolerance) && IsEqual(v1.y,v2.y,tolerance)
    && IsEqual(v1.z,v2.z,tolerance) && IsEqual(v1.w,v2.w,tolerance));
}

//==============================================================================
/// Returns v with its elements in absolute value
//==============================================================================
tdouble3 Double3ToAbs(const tdouble3 v){
	return TDouble3(std::abs(v.x),std::abs(v.y),std::abs(v.z));
}

namespace dg{
//==============================================================================
/// Shows the content of the list in the standard output with a message
//==============================================================================
void PrintSimpleList(const unsigned* list,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%d)\n",msg,p,list[p]);
	printf("\n");
}

//==============================================================================
/// Shows the content of the list in the standard output with a message
//==============================================================================
void PrintSimpleList(const double* list,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%g)\n",msg,p,list[p]);
	printf("\n");
}

//==============================================================================
/// Shows the content of the list in the standard output with a message
//==============================================================================
void PrintDouble2List(const tdouble2* list,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s)\n",msg,p,fun::Double2gStr(list[p]).c_str());
	printf("\n");
}

//==============================================================================
/// Shows the content of the list in the standard output with a message
//==============================================================================
void PrintDouble3List(const tdouble3* list,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s)\n",msg,p,fun::Double3gStr(list[p]).c_str());
	printf("\n");
}

//==============================================================================
/// Shows the content of the list in the standard output with a message
//==============================================================================
void PrintDouble2List(const tfloat2* list,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s)\n",msg,p,fun::Float2gStr(list[p]).c_str());
	printf("\n");
}

//==============================================================================
/// Shows the content of the list in the standard output with a message
//==============================================================================
void PrintFloat3List(const tfloat3* list,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s)\n",msg,p,fun::Float3gStr(list[p]).c_str());
	printf("\n");
}

//==============================================================================
/// Shows the content of the list in the standard output with a message
//==============================================================================
void PrintFloat4List(const tfloat4* list,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s)\n",msg,p,fun::Float4gStr(list[p]).c_str());
	printf("\n");
}

//==============================================================================
/// Shows the content of the list0 and list1 in the standard output with a message
//==============================================================================
void PrintSimpleCmpList(const unsigned* list0,const unsigned* list1,const unsigned size,const char* msg){
  for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%d) - list1 (%d)\n",msg,p,list0[p],list1[p]);
  printf("\n");
}

//==============================================================================
/// Shows the content of the list0 and list1 in the standard output with a message
//==============================================================================
void PrintSimpleCmpList(const double* list0,const double* list1,const unsigned size,const char* msg){
  for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%g) - list1 (%g)\n",msg,p,list0[p],list1[p]);
  printf("\n");
}


//==============================================================================
/// Shows the content of the list0 and list1 in the standard output with a message
//==============================================================================
void PrintDouble3CmpList(const tdouble3* list0,const tdouble3* list1,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s) - list1 (%s)\n",msg,p,fun::Double3gStr(list0[p]).c_str(),fun::Double3gStr(list1[p]).c_str());
	printf("\n");
}

//==============================================================================
/// Shows the content of the list0 and list1 in the standard output with a message
//==============================================================================
void PrintFloat3CmpList(const tfloat3* list0,const tfloat3* list1,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s) - list1 (%s)\n",msg,p,fun::Float3gStr(list0[p]).c_str(),fun::Float3gStr(list1[p]).c_str());
	printf("\n");
}

//==============================================================================
/// Shows the content of the list0 and list1 in the standard output with a message
//==============================================================================
void PrintFloat3CmpList(const tfloat3* list0,const tdouble3* list1,const unsigned size,const char* msg){
  for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s) - list1 (%s)\n",msg,p,fun::Float3gStr(list0[p]).c_str(),fun::Double3gStr(list1[p]).c_str());
  printf("\n");
}

//==============================================================================
/// Shows the content of the list0 and list1 in the standard output with a message
//==============================================================================
void PrintFloat4CmpList(const tfloat4* list0,const tfloat4* list1,const unsigned size,const char* msg){
	for(unsigned p=0;p<size;p++)printf("%s ---> Index: %d --- list0 (%s) - list1 (%s)\n",msg,p,fun::Float4gStr(list0[p]).c_str(),fun::Float4gStr(list1[p]).c_str());
	printf("\n");
}
}//namespace dg
}//namespace fun


