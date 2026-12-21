// $Id$
//==============================================================================
//!
//! \file DarcyAdvection.h
//!
//! \date Aug 26 2022
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Integrand implementations for Darcy advection problems.
//!
//==============================================================================

#ifndef _DARCY_ADVECTION_H_
#define _DARCY_ADVECTION_H_

#include "DarcyBase.h"
#include "BDF.h"

#include <memory>

class Field;
class Fields;
class RealFunc;
class VecFunc;


/*!
  \brief Class representing the integrand of the Darcy transport problem.
*/

class DarcyAdvection : public DarcyBase
{
public:
  //! \brief The constructor initializes all pointers to zero.
  explicit DarcyAdvection(unsigned short int n, int torder = 0);
  //! \brief Default destructor.
  ~DarcyAdvection() override;

  //! \brief Parses a data section from an XML element.
  bool parse(const tinyxml2::XMLElement* elem) override;

  //! \brief Update time stepping scheme (BE -> BDF2 transition).
  bool advanceStep() override { return bdf.advanceStep();  }

  //! \brief Returns order of time integration.
  int getOrder() const override { return bdf.getActualOrder(); }

  using DarcyBase::getLocalIntegral;
  //! \brief Returns a local integral contribution object for given element.
  //! \param[in] nen Number of nodes on element
  //! \param[in] neumann Whether or not we are assembling Neumann BCs
  LocalIntegral* getLocalIntegral(size_t nen, size_t,
                                  bool neumann) const override;

  using DarcyBase::evalInt;
  //! \brief Evaluates the integrand at an interior point.
  //! \param elmInt The local integral object to receive the contributions
  //! \param[in] fe Finite element data of current integration point
  //! \param[in] time Time stepping parameters
  //! \param[in] X Cartesian coordinates of current integration point
  bool evalInt(LocalIntegral& elmInt, const FiniteElement& fe,
               const TimeDomain& time, const Vec3& X) const override;

  using DarcyBase::evalIntMx;
  //! \brief Evaluates the integrand at an interior point (mixed/low-order).
  //! \param elmInt The local integral object to receive the contributions
  //! \param[in] fe Finite element data of current integration point
  //! \param[in] time Time stepping parameters
  //! \param[in] X Cartesian coordinates of current integration point
  bool evalIntMx(LocalIntegral& elmInt, const MxFiniteElement& fe,
                 const TimeDomain& time, const Vec3& X) const override;

  using DarcyBase::evalBou;
  //! \brief Evaluates the integrand at a boundary point.
  //! \param elmInt The local integral object to receive the contributions
  //! \param[in] fe Finite element data of current integration point
  //! \param[in] X Cartesian coordinates of current integration point
  //! \param[in] normal Boundary normal vector at current integration point
  bool evalBou(LocalIntegral& elmInt, const FiniteElement& fe,
               const Vec3& X, const Vec3& normal) const override;

  using DarcyBase::evalBouMx;
  //! \brief Evaluates the integrand at a boundary point (for mixed/low-order).
  //! \param elmInt The local integral object to receive the contributions
  //! \param[in] fe Mixed finite element data of current integration point
  //! \param[in] time Parameters for nonlinear and time-dependent simulations
  //! \param[in] X Cartesian coordinates of current integration point
  //! \param[in] normal Boundary normal vector at current integration point
  bool evalBouMx(LocalIntegral& elmInt, const MxFiniteElement& fe,
                 const Vec3& X, const Vec3& normal) const override;

  using DarcyBase::finalizeElement;
  //! \brief Finalizes the element quantities after the numerical integration.
  //! \param elmInt The local integral object to receive the contributions
  //! \param[in] fe Nodal and integration point data for current element
  //! \param[in] time Time stepping parameters
  //! \param[in] iGP Global integration point counter of first point in element
  bool finalizeElement(LocalIntegral& elmInt, const FiniteElement& fe,
                       const TimeDomain& time, size_t iGP) override;

  using DarcyBase::finalizeElementBou;
  //! \brief Finalizes the element quantities after boundary integration.
  //! \param elmInt The local integral object to receive the contributions
  //! \param[in] fe Nodal and integration point data for current element
  //! \param[in] time Time stepping parameters
  bool finalizeElementBou(LocalIntegral& elmInt,
                          const FiniteElement& fe,
                          const TimeDomain& time) override;

  //! \brief Evaluates the Darcy flux in a point.
  //! \param qVec Resulting Darcy flux vector
  //! \param[in] eV Element vector at current point
  //! \param[in] fe Finite element data at current point
  //! \param[in] X Coordinates of current point
  bool darcyFlux(Vector& qVec, const Vector& eV,
                 const FiniteElement& fe, const Vec3& X) const;

  //! \brief Evaluates the energy density from the solution in a point.
  //! \param[in] eV Element vector at current point
  //! \param[in] fe Finite element data at current point
  //! \param[in] X Coordinates of current point
  double energy(const Vector& eV,
                const FiniteElement& fe, const Vec3& X) const;

  //! \brief Evaluates the secondary solution at a result point.
  //! \param[out] s Array of solution field values at current point
  //! \param[in] fe Finite element data at current point
  //! \param[in] eV Element vectors at current point
  //! \param[in] X Cartesian coordinates of current integration point
  bool evalSol2(Vector& s, const Vectors& eV,
                const FiniteElement& fe, const Vec3& X) const override;

  //! \brief Returns the number of primary/secondary solution field components.
  //! \param[in] fld which field set to consider (1=primary, 2=secondary)
  size_t getNoFields(int fld) const override;

  //! \brief Returns the name of the primary solution field.
  //! \param[in] i Index for field
  //! \param[in] prefix Name prefix
  std::string getField1Name(size_t i, const char* prefix) const override;

  //! \brief Returns the name of a secondary solution field component.
  //! \param[in] i Field component index
  //! \param[in] prefix Name prefix for all components
  std::string getField2Name(size_t i, const char* prefix) const override;

  //! \brief Returns a pointer to an Integrand for solution norm evaluation.
  //! \note The Integrand object is allocated dynamically and has to be deleted
  //! manually when leaving the scope of the pointer variable receiving the
  //! returned pointer value.
  NormBase* getNormIntegrand(AnaSol*) const override;

  //! \brief Sets a vector field from a dependency.
  void setNamedFields(const std::string& name, Fields* field) override;
  //! \brief Sets a scalar field from a dependency.
  void setNamedField(const std::string& name, Field* field) override;

protected:
  std::unique_ptr<RealFunc> source; //!< Tracer source function
  std::unique_ptr<Fields>   fField; //!< Darcy flux field (on mixed basis)
  std::unique_ptr<Field>    pField; //!< Pressure field
  Vector                    sVec;   //!< Mixed solution vector
  Vector                    pVec;   //!< Pressure values

  TimeIntegration::BDF bdf; //!< Time integration parameters

private:
  bool symmAlgDiffusion; //!< If \e true, remove positive off-diagonal terms
  bool robinConditions;  //!< If \e true, Robin conditions are defined
  bool no2ndarySol;      //!< If \e true, skip secondary solution output

  friend class DarcyAdvectionNorm;
};


/*!
  \brief Class representing the integrand of Darcy advection energy norms.
*/

class DarcyAdvectionNorm : public NormBase
{
public:
  //! \brief The constructor forwards to the parent class constructor.
  explicit DarcyAdvectionNorm(DarcyAdvection& p) : NormBase(p) {}

  using NormBase::evalInt;
  //! \brief Evaluates the integrand at an interior point.
  //! \param elmInt The local integral object to receive the contributions
  //! \param[in] fe Finite element data of current integration point
  //! \param[in] time Time stepping parameters
  //! \param[in] X Cartesian coordinates of current integration point
  bool evalInt(LocalIntegral& elmInt, const FiniteElement& fe,
               const TimeDomain& time, const Vec3& X) const override;

  //! \brief Returns the number of norm groups or size of a specified group.
  //! \param[in] group The norm group to return the size of
  //! (if zero, return the number of groups)
  size_t getNoFields(int group) const override;

  //! \brief Returns the name of a norm quantity.
  //! \param[in] j The norm number (one-based index)
  //! \param[in] prefix Common prefix for all norm names
  std::string getName(size_t, size_t j, const char* prefix) const override;
};

#endif
