// $Id$
//==============================================================================
//!
//! \file DarcyMaterial.C
//!
//! \date Oct 24 2022
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Material implementations for Darcy flow problems.
//!
//==============================================================================

#include "DarcyMaterial.h"
#include "Functions.h"
#include "IFEM.h"
#include "Utilities.h"
#include "Vec3Oper.h"
#include "tinyxml2.h"
#include <cstring>


DarcyMaterial::DarcyMaterial (const tinyxml2::XMLElement* elem)
{
  for (const tinyxml2::XMLElement* child = elem->FirstChildElement();
       child; child = child->NextSiblingElement())
    this->parse(child);
}


DarcyMaterial::DarcyMaterial (DarcyMaterial&& tmp)
{
  if (!permmatrix)
    permmatrix = std::move(tmp.permmatrix);

  if (!permvalues)
    permvalues = std::move(tmp.permvalues);

  if (!permeability)
    permeability = std::move(tmp.permeability);

  if (!porosity)
    porosity = std::move(tmp.porosity);

  if (!dispersivity)
    dispersivity = std::move(tmp.dispersivity);

  if (!density)
    density = std::move(tmp.density);

  if (viscosity == 1.0 && tmp.viscosity > 0.0)
    viscosity = tmp.viscosity;
  else if (tmp.viscosity < 0.0)
    viscosity = tmp.viscosity; // invalid properties

  alphaL = tmp.alphaL;
  alphaT = tmp.alphaT;

  aniDispersivity = std::move(tmp.aniDispersivity);
}


DarcyMaterial::DarcyMaterial () = default;


DarcyMaterial::~DarcyMaterial () = default;


/*!
  \return \e false if \a elem is not a material tag, otherwise \a true
  (also if the material data is invalid, which is flagged by setting
  \ref viscosity to -1.0)
*/

bool DarcyMaterial::parse (const tinyxml2::XMLElement* elem)
{
  std::string type;
  utl::getAttribute(elem,"type",type);

  const char* sep = " \t\r\n";
  const char* value = nullptr;
  if (utl::getValue(elem,"permvalues"))
  {
    std::cerr <<" *** DarcyMaterial::parse(): The <permvalues> tag is not"
              <<" supported, use <permeability type=\"diag\"> instead."
              << std::endl;
    viscosity = -1.0;
  }
  else if ((value = utl::getValue(elem,"permeability")))
  {
    IFEM::cout <<"\t\tPermeability";
    if (type == "diag" || type == "diagonal" || type == "vector")
    {
      type = strchr(value,'|') ? "expression" : "constant";
      permvalues.reset(utl::parseVecFunc(value,type));
    }
    else if (type != "matrix")
      permeability.reset(utl::parseRealFunc(value,type));
    else
    {
      std::vector<double> values;
      char* strtmp = strdup(value);
      for (char* s = strtok(strtmp,sep); s; s = strtok(nullptr,sep))
        values.push_back(atof(s));
      free(strtmp);
      size_t ndim = static_cast<size_t>(sqrt(values.size()));
      if (ndim < 2 || ndim > 3)
      {
        IFEM::cout << std::endl;
        std::cerr <<" *** DarcyMaterial::parse(): Invalid matrix dimension ("
                  << ndim <<"), "<< values.size() <<" values specified."
                  << std::endl;
        viscosity = -1.0;
      }
      else
      {
        Matrix Kmat(ndim,ndim);
        Kmat.fill(values.data());
        permmatrix.reset(new Matrix(Kmat,true));
        IFEM::cout <<" matrix:"<< *permmatrix;
      }
      return true;
    }
    IFEM::cout << std::endl;
  }
  else if ((value = utl::getValue(elem,"porosity")))
  {
    IFEM::cout <<"\t\tPorosity";
    porosity.reset(utl::parseRealFunc(value,type));
    IFEM::cout << std::endl;
  }
  else if ((value = utl::getValue(elem,"dispersivity")))
  {
    IFEM::cout <<"\t\tDispersivity";
    if (type == "anisotropic")
    {
      int i = 0;
      char* strtmp = strdup(value);
      for (char* s = strtok(strtmp,sep); s; s = strtok(nullptr,sep))
        if (i < 3)
          aniDispersivity(++i) = atof(s);
        else
          break;
      free(strtmp);
      IFEM::cout <<": "<< aniDispersivity;
    }
    else
    {
      dispersivity.reset(utl::parseRealFunc(value,type));
      if (utl::getAttribute(elem,"alphaL",alphaL))
        IFEM::cout <<", alphaL = "<< alphaL;
      if (utl::getAttribute(elem,"alphaT",alphaT))
        IFEM::cout <<", alphaT = "<< alphaT;
    }
    IFEM::cout << std::endl;
  }
  else if ((value = utl::getValue(elem,"density")))
  {
    IFEM::cout <<"\t\tFluid density: ";
    density.reset(utl::parseTimeFunc(value,type));
  }
  else if (!(value = utl::getValue(elem,"viscosity")))
    return false; // not a material tag
  else if (double mu = atof(value); mu > 0.0 && viscosity > 0.0)
    IFEM::cout <<"\t\tFluid viscosity: "<< (viscosity = mu) << std::endl;

  return true;
}


Vec3 DarcyMaterial::getPermeability (const Vec3& X) const
{
  Vec3 result;
  if (permvalues)
    result = (*permvalues)(X);
  else if (permeability)
    result = (*permeability)(X);
  else
    result = 1.0;

  return result;
}


bool DarcyMaterial::getPermeability (Matrix* K) const
{
  if (!permmatrix)
    return false;
  else if (K)
    *K = *permmatrix;

  return true;
}


bool DarcyMaterial::isPermeabilityFunc () const
{
  if (permmatrix)
    return false;
  else if (permvalues)
    return !permvalues->isConstant();
  else if (permeability)
    return !permeability->isConstant();

  return false;
}


double DarcyMaterial::getPorosity (const Vec3& X) const
{
  return porosity ? (*porosity)(X) : 0.0;
}


bool DarcyMaterial::isPorosityFunc () const
{
  return porosity ? !porosity->isConstant() : false;
}


double DarcyMaterial::getDispersivity (const Vec3& X) const
{
  return dispersivity ? (*dispersivity)(X) : 0.0;
}


/*!
  If either &alpha;<sub>L</sub> = #alphaL or &alpha;<sub>T</sub> = #alphaT
  is specified, the bulk dispersion tensor \b A is assumed to depend on the
  on the Darcy flux state \b q, through the following expression:
  \f[
    {\bf A}({\bf q}) = \phi D_e{\bf I} + \alpha_T|{\bf q}|{\bf I} +
       (\alpha_L - \alpha_T)\frac{{\bf q}\otimes{\bf q}}{|{\bf q}|}
  \f]
  where \e &phi; and \e D<sub>e</sub> are the porosity and effective
  molecular diffusivity returned by the getPorosity() and getDispersivity()
  methods, respectively.
*/

bool DarcyMaterial::getDispersivity (Matrix& A, size_t n,
                                     const Vec3& X, const Vec3& q) const
{
  if (alphaL <= 0.0 && alphaT <= 0.0)
    return false; // no state dependency

  const double qn = q.length();
  A.diag(this->getPorosity(X)*this->getDispersivity(X) + alphaT*qn, n);
  if (fabs(alphaL - alphaT) < 1.0e-16 || qn < 1.0e-16)
    return true;

  return A.outer_product(q.vec(n),q.vec(n),true,(alphaL - alphaT)/qn);
}


double DarcyMaterial::getDensity (double c) const
{
  double rho = density ? (*density)(c) : 0.0;
  if (rho >= 0.0) return rho;

#ifdef INT_DEBUG
  std::cerr <<"  ** DarcyMaterial::getDensity(): Negative fluid density ("
            << rho <<") returning 0.0"<< std::endl;
#endif
  return 0.0;
}


void DarcyMaterial::setParam (const std::string& name, double value)
{
  if (permvalues)
    permvalues->setParam(name,value);

  if (permeability)
    permeability->setParam(name,value);

  if (porosity)
    porosity->setParam(name,value);

  if (dispersivity)
    dispersivity->setParam(name,value);
}
