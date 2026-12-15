// $Id$
//==============================================================================
//!
//! \file Darcy.C
//!
//! \date Mar 27 2015
//!
//! \author Yared Bekele
//!
//! \brief Integrand implementations for Darcy flow problems.
//!
//==============================================================================

#include "Darcy.h"
#include "DarcyMaterial.h"

#include "AnaSol.h"
#include "ElementSteps.h"
#include "ElmMats.h"
#include "ElmNorm.h"
#include "EqualOrderOperators.h"
#include "Functions.h"
#include "Fields.h"
#include "Field.h"
#include "FiniteElement.h"
#include "GlobalIntegral.h"
#include "IFEM.h"
#include "LocalIntegral.h"
#include "SIMbase.h"
#include "TimeDomain.h"
#include "Utilities.h"
#include "Vec3.h"
#include "Vec3Oper.h"
#include "tinyxml2.h"


Darcy::Darcy (unsigned short int n) : DarcyBase(n)
{
  this->registerVector("tracer",&cVec);

  flux = nullptr;
  vflux = nullptr;
  tflux = nullptr;
  reacInt = nullptr;
  extEner = fluxOnly = no2ndarySol = false;
  patm = rho0 = zs = 0.0;
}


Darcy::~Darcy ()
{
  delete reacInt;
}


bool Darcy::parse (const tinyxml2::XMLElement* elem)
{
  char sourceType = 0;
  const char* input = nullptr;
  if ((input = utl::getValue(elem,"source")))
    sourceType = 'a';
  else if ((input = utl::getValue(elem,"source_c")))
    sourceType = 'c';
  else if ((input = utl::getValue(elem,"water_level")))
  {
    if (utl::getAttribute(elem,"rho_w",rho0) |
        utl::getAttribute(elem,"p_atm",patm))
      IFEM::cout <<"\tWater level: "<< (zs = atof(input))
                 <<", rho_0 = "<< rho0 <<", p_atm = "<< patm << std::endl;
  }
  else if (!strcasecmp(elem->Value(),"reactions"))
    extEner = 'R';
  else if (!strncasecmp(elem->Value(),"skip2ndary",10))
  {
    no2ndarySol = true;
    IFEM::cout <<"\tSuppress output of secondary variables"<< std::endl;
  }
  else
    return this->DarcyBase::parse(elem);

  if (sourceType)
  {
    IFEM::cout <<"  Parsing <"<< elem->Value() <<">";
    std::string type;
    utl::getAttribute(elem,"type",type);
    IFEM::cout <<"\n\tSource function";
    if (sourceType == 'c') IFEM::cout <<" (concentration)";

    RealFunc* src = nullptr;
    if (type == "diracsum")
    {
      double tol = 1e-2;
      utl::getAttribute(elem,"pointTol",tol);
      src = new DiracSum(input,tol,nsd);
    }
    else if (type == "elementsum" && ownerSim->createFEMmodel('y'))
      src = new ElementSteps(input,*ownerSim,nsd);
    else
    {
      IFEM::cout <<" ("<< type <<")";
      src = utl::parseRealFunc(input,type,true);
      IFEM::cout << std::endl;
    }

    if (src)
    {
      if (sourceType == 'c')
        this->setCSource(src);
      else
        source.reset(src);
    }
  }

  return true;
}


double Darcy::getPotential (const Vec3& X) const
{
  return source ? (*source)(X) : 0.0;
}


double Darcy::getFlux (const Vec3& X, const Vec3& normal) const
{
  if (flux)
    return (*flux)(X);
  else if (vflux)
    return (*vflux)(X)*normal;
  else if (tflux)
    return (*tflux)(X,normal)*normal;
  else
    return 0.0;
}


void Darcy::setSecondaryInt (GlobalIntegral* gq)
{
  delete reacInt;
  reacInt = gq;
}


GlobalIntegral& Darcy::getGlobalInt (GlobalIntegral* gq) const
{
  if (m_mode == SIM::RHS_ONLY && reacInt)
    return *reacInt;

  return this->DarcyBase::getGlobalInt(gq);
}


bool Darcy::evalInt (LocalIntegral& elmInt, const FiniteElement& fe,
                     const TimeDomain& time, const Vec3& X) const
{
  using WeakOps = EqualOrderOperators::Weak;

  // Get fluid density, viscosity and permeability at this point

  Matrix Kmat;
  const double rho = this->getDensity(fe);
  const double mu = mat->getViscosity();
  const Vec3 K = mat->getPermeability(X);
  const bool hasKmat = mat->getPermeability(&Kmat);
#if INT_DEBUG > 3
  std::cout <<"Darcy::evalInt("<< fe.iel <<", "<< X
            <<"): rho = "<< rho <<" mu = "<< mu;
  if (hasKmat)
    std::cout <<"\n  K-matrix:"<< Kmat;
  else
    std::cout <<" K = "<< K;
#endif

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);

  if (!elMat.A.empty() && calcMats)
  {
    if (hasKmat)
      WeakOps::LaplacianCoeff(elMat.A[pp], Kmat, fe, 1.0/mu);
    else
      WeakOps::LaplacianCoeff(elMat.A[pp], K, fe, 1.0/mu);
  }

  // Evaluate the body forces at this point

  Vec3 bf(gravity);
  if (bodyforce)
    bf += (*bodyforce)(X);

  if (!bf.isZero())
  {
    // Integrate RHS-contributions from gravity and other body forces
    if (hasKmat)
    {
      Vector tmp(bf.ptr(),nsd);
      for (size_t i = 0; i < nsd; i++)
        bf[i] = tmp.dot(Kmat,i,nsd)*rho/mu;
    }
    else
      for (size_t i = 0; i < nsd; i++)
        bf[i] *= K[i]*rho/mu;
#if INT_DEBUG > 3
    std::cout <<"  bf = "<< bf;
#endif
    WeakOps::Divergence(elMat.b[pp], fe, bf);
  }

  if (source)
  {
    const double src = (*source)(X);
#if INT_DEBUG > 3
    std::cout <<"  src = "<< src;
#endif
    WeakOps::Source(elMat.b[pp], fe, src);
  }

#if INT_DEBUG > 3
  std::cout << std::endl;
#endif

  if (m_mode == SIM::RHS_ONLY && !elmInt.vec.empty() && reacInt)
  {
    // Integrate the internal forces based on current solution
    Vector q;
    if (!this->darcyFlux(q,elmInt.vec,fe,X))
      return false;
    if (!fe.dNdX.multiply(q,elMat.b.front(),fe.detJxW,1.0)) // b += dNdX * q
      return false;
  }

  return true;
}


bool DarcyTransient::evalInt (LocalIntegral& elmInt, const FiniteElement& fe,
                              const TimeDomain& time, const Vec3& X) const
{
  if (!this->Darcy::evalInt(elmInt, fe, time, X))
    return false;
  else if (bdf.getActualOrder() < 1 || elmInt.vec.size() < 2)
    return true; // no transient terms

  using WeakOps = EqualOrderOperators::Weak;

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);

  // Add the time-dependent terms
  double p = 0.0;
  for (int t = 1; t <= bdf.getOrder(); t++)
    p -= this->pressure(elmInt.vec, fe, t) * bdf[t] / time.dt;

  WeakOps::Source(elMat.b[pp], fe, p);
  if (!elMat.A.empty() && calcMats)
    WeakOps::Mass(elMat.A[pp], fe, bdf[0] / time.dt);

  return true;
}


bool Darcy::evalBou (LocalIntegral& elmInt, const FiniteElement& fe,
                     const Vec3& X, const Vec3& normal) const
{
  if (!flux && !vflux && !tflux)
  {
    std::cerr <<" *** Darcy::evalBou: No fluxes."<< std::endl;
    return false;
  }

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);
  if (elMat.b.empty())
  {
    std::cerr <<" *** Darcy::evalBou: No load vector."<< std::endl;
    return false;
  }

  const double h = this->getFlux(X,normal);
#if INT_DEBUG > 3
  std::cout <<"Darcy::evalBou("<< fe.iel <<", "<< X <<", "<< normal
            <<"): h = "<< h << std::endl;
#endif

  EqualOrderOperators::Weak::Source(elMat.b[pp], fe, -h);

  return true;
}


bool Darcy::evalSol2 (Vector& s, const Vectors& eV,
                      const FiniteElement& fe, const Vec3& X) const
{
  s.clear();
  if (no2ndarySol && !fluxOnly)
    return true;

  s.reserve(fluxOnly ? nsd : 2+2*nsd);
  if (!this->darcyFlux(s,eV,fe,X))
    return false;
  else if (fluxOnly)
    return true;

  if (source)
    s.push_back((*source)(X));
  if (mat->isPorosityFunc())
    s.push_back(mat->getPorosity(X));

  if (mat->isPermeabilityFunc())
  {
    Vec3 K = mat->getPermeability(X);
    s.push_back(K.ptr(),K.ptr()+nsd);
  }

  if (patm > 0.0 || rho0 > 0.0)
  {
    double pi = this->pressure(eV,fe) - patm;
    if (rho0 > 0.0)
      pi -= rho0*(gravity.length()*zs + (gravity*X));
    s.push_back(pi);
  }

  return true;
}


bool Darcy::darcyFlux (Vector& q, const Vectors& eV,
                       const FiniteElement& fe, const Vec3& X, size_t) const
{
  const double rho = this->getDensity(fe);
  Vec3 dP = this->pressureGradient(eV, fe) - rho*gravity;
  if (bodyforce)
    dP -= rho * (*bodyforce)(X);

  Matrix Kmat;
  const Vec3 K = mat->getPermeability(X);
  const bool hasKmat = mat->getPermeability(&Kmat);

  // q = -K/mu * (grad(p) - rho*(g + bf))
  if (hasKmat)
    return Kmat.multiply(dP.vec(nsd),q,-1.0/mat->getViscosity());
  else
  {
    q = dP.vec(nsd);
    q *= K.vec(nsd);
    q /= -mat->getViscosity();
  }

  return true;
}


size_t Darcy::getNoFields (int fld) const
{
  if (fld < 2)
    return 1;
  else if (fluxOnly && mat)
    return nsd;
  else if (no2ndarySol || !mat)
    return 0;

  size_t nField = nsd*(mat->isPermeabilityFunc() ? 2 : 1);
  if (source)
    ++nField;
  if (mat->isPorosityFunc())
    ++nField;
  if (patm > 0.0 || rho0 > 0.0)
    ++nField;

  return nField;
}


std::string Darcy::getField1Name (size_t, const char* prefix) const
{
  if (!prefix) return "pressure";

  return prefix + std::string(" pressure");
}


std::string Darcy::getField2Name (size_t i, const char* prefix) const
{
  if (i >= this->Darcy::getNoFields(2)) return "";

  if (nsd <= 2 && i >= nsd)
    i += 3-nsd;
  if (!source && i > 2)
    ++i;
  if (!mat->isPorosityFunc() && i > 3)
    ++i;
  if (!mat->isPermeabilityFunc() && i > 4)
    i += 3;
  else if (nsd <= 2 && i >= static_cast<size_t>(5+nsd))
    i += 3-nsd;

  static const char* s[9] = { "v_x", "v_y", "v_z",
                              "source",
                              "porosity",
                              "perm_x", "perm_y", "perm_z",
                              "reduced pressure (pi)" };

  if (!prefix) return s[i];

  return prefix + std::string(" ") + s[i];
}


NormBase* Darcy::getNormIntegrand (AnaSol* asol) const
{
  return new DarcyNorm(*const_cast<Darcy*>(this),
                       asol ? asol->getScalarSecSol() : nullptr);
}


Vec3 Darcy::pressureGradient (const Vectors& eV, const FiniteElement& fe) const
{
  RealArray dP(nsd);
  fe.dNdX.multiply(eV.front(),dP,true);

  return dP;
}


double Darcy::pressure (const Vectors& eV, const FiniteElement& fe,
                        size_t level) const
{
  return fe.N.dot(eV[level]);
}


double Darcy::getDensity (const FiniteElement& fe) const
{
  if (!mat) return 0.0;

  return mat->getDensity(cField ? cField->valueFE(fe) : 1.0);
}


void Darcy::setNamedField (const std::string& name, Field* field)
{
  if (name == "tracer")
    cField.reset(field);
  else
    delete field;
}


DarcyNorm::DarcyNorm (Darcy& p, VecFunc* a) : NormBase(p), anasol(a)
{
  nrcmp = myProblem.getNoFields(2);
}


bool DarcyNorm::evalInt (LocalIntegral& elmInt, const FiniteElement& fe,
                         const Vec3& X) const
{
  Darcy& problem = static_cast<Darcy&>(myProblem);
  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);

  // Evaluate the inverse constitutive matrix at this point
  Matrix Kinv;
  if (!problem.getInvPermeability(X,Kinv))
    return false;

  // Evaluate the finite element Darcy velocity field
  Vector dPh, dP, error;
  if (!problem.darcyFlux(dPh,pnorm.vec,fe,X))
    return false;

  // Integrate the energy norm a(p^h,p^h)
  pnorm[H1_Ph] += dPh.dot(Kinv*dPh)*fe.detJxW;
  // Evaluate the finite element pressure field
  double p = problem.pressure(pnorm.vec, fe, 0);
  // Integrate the external energy (h,p^h)
  if (problem.extEner)
    pnorm[EXT_ENERGY] += problem.getPotential(X)*p*fe.detJxW;

  double E = 0.0;
  const size_t nsd = fe.dNdX.cols();
  Vector dPr(nsd);

  if (anasol)
  {
    // Evaluate the analytical Darcy velocity
    dP.fill((*anasol)(X).ptr(),nsd);
    // Integrate the energy norm a(p,p)
    pnorm[H1_P] += dP.dot(Kinv*dP)*fe.detJxW;
    // Integrate the error in energy norm a(p-p^h,p-p^h)
    error = dP - dPh;
    E = error.dot(Kinv*error)*fe.detJxW;
    pnorm[H1_E_Ph] += E;
    pnorm[TOTAL_NORM_E] += E;
  }

  size_t ip = this->getNoFields(1);
  for (size_t k = 0; k < pnorm.psol.size(); ip += this->getNoFields(2+k++))
    if (!prjFld.empty() || !pnorm.psol[k].empty())
    {
      // Evaluate projected Darcy velocity
      if (prjFld.size() > k && prjFld[k])
      {
        prjFld[k]->valueFE(fe,dPr);
        dPr.resize(nsd,utl::RETAIN);
      }
      else
        for (size_t j = 0; j < nsd; j++)
          dPr[j] = pnorm.psol[k].dot(fe.N,j,nrcmp);

      // Integrate the energy norm a(p^r,p^r)
      pnorm[ip+H1_Pr] += dPr.dot(Kinv*dPr)*fe.detJxW;

      // Integrate the estimated error in energy norm a(p^r-p^h,p^r-p^h)
      error = dPr - dPh;
      E = error.dot(Kinv*error)*fe.detJxW;
      pnorm[ip+H1_Pr_Ph] += E;
      pnorm[ip+TOTAL_NORM_REC] += E;

      if (anasol)
      {
        // Integrate the error in the projected solution a(p-p^r,p-p^r)
        error = dP - dPr;
        E = error.dot(Kinv*error)*fe.detJxW;
        pnorm[ip+H1_E_Pr] += E;
        pnorm[ip+TOTAL_E_REC] += E;
      }
    }

  return true;
}


bool DarcyNorm::evalBou (LocalIntegral& elmInt, const FiniteElement& fe,
                         const Vec3& X, const Vec3& normal) const
{
  const Darcy& problem = static_cast<const Darcy&>(myProblem);
  if (!problem.extEner) return true;

  // Evaluate the surface flux
  const double h = problem.getFlux(X,normal);
  // Evaluate the pressure field
  const double p = elmInt.vec.front().dot(fe.N);

  // Integrate the external energy (h,p^h)
  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);
  pnorm[EXT_ENERGY] += h*p*fe.detJxW;
  return true;
}


/*!
  This method is overridden to compute element-level effectivity indices.
*/

bool DarcyNorm::finalizeElement (LocalIntegral& elmInt)
{
  if (!anasol) return true;

  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);

  size_t ip = this->getNoFields(1);
  for (size_t k = 0; k < pnorm.psol.size(); ip += this->getNoFields(2+k++))
  {
    pnorm[ip+EFF_REC_Ph] = sqrt(pnorm[ip+H1_Pr_Ph] / pnorm[H1_E_Ph]);
    pnorm[ip+EFF_REC_Ch] = sqrt(pnorm[ip+H1_Cr_Ch] / pnorm[H1_E_Ch]);
    pnorm[ip+EFF_REC_TOTAL] = sqrt((pnorm[ip+H1_Pr_Ph] + pnorm[ip+H1_Cr_Ch]) /
                                   (pnorm[H1_E_Ph] + pnorm[H1_E_Ch]));
  }

  return true;
}


size_t DarcyNorm::getNoFields (int group) const
{
  if (group == 1)
    return NUM_NORM;
  else if (group > 1)
    return NUM_REC;

  return this->NormBase::getNoFields();
}


std::string DarcyNorm::getName (size_t i, size_t j, const char* prefix) const
{
  static const char* s[NUM_NORM] = {
    "a(p^h,p^h)^0.5",
    "(h,p^h)^0.5",
    "a(c^h,c^h)^0.5",
    "a(p,p)^0.5",
    "a(e,e)^0.5, e=p-p^h",
    "a(c,c)^0.5",
    "a(e,e)^0.5, e=c-c^h",
    "a(e,e)^0.5, e=(p,c)-(p,c)^h"
  };

  static const char* r[NUM_REC] = {
    "a(p^r,p^r)^0.5",
    "a(e,e)^0.5, e=p^r-p^h",
    "a(c^r,c^r)^0.5",
    "a(e,e)^0.5, e=c^r-c^h",
    "|e|, (p,c)^r-(p,c)^h",
    "a(e,e)^0.5, e=p-p^r",
    "a(e,e)^0.5, e=c-c^r",
    "|e|, e=(p,c)^r-(p,c)",
    "eta^p",
    "eta^c",
    "eta^tot"
  };

  const char** n = i > 1 ? r : s;

  if (!prefix)
    return n[j-1];

  return prefix + std::string(" ") + n[j-1];
}


bool DarcyNorm::hasElementContributions (size_t i, size_t j) const
{
  if (i == 1) {
    if (j == 2)
      return false;
    if (!anasol && j > 3)
      return false;
  }
  else if (!anasol && j > 5)
    return false;

  return true;
}
