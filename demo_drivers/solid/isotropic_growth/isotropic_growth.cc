//LIC// ====================================================================
//LIC// This file forms part of oomph-lib, the object-oriented,
//LIC// multi-physics finite-element library, available
//LIC// at http://www.oomph-lib.org.
//LIC//
//LIC// Copyright (C) 2006-2026 Matthias Heil and Andrew Hazel
//LIC//
//LIC// This library is free software; you can redistribute it and/or
//LIC// modify it under the terms of the GNU Lesser General Public
//LIC// License as published by the Free Software Foundation; either
//LIC// version 2.1 of the License, or (at your option) any later version.
//LIC//
//LIC// This library is distributed in the hope that it will be useful,
//LIC// but WITHOUT ANY WARRANTY; without even the implied warranty of
//LIC// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
//LIC// Lesser General Public License for more details.
//LIC//
//LIC// You should have received a copy of the GNU Lesser General Public
//LIC// License along with this library; if not, write to the Free Software
//LIC// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
//LIC// 02110-1301  USA.
//LIC//
//LIC// The authors may be contacted at oomph-lib@maths.man.ac.uk.
//LIC//
//LIC//====================================================================
// Driver for uniform isotropic growth of a unit cube. Only the symmetry
// planes x=0, y=0 and z=0 are pinned (in their normal direction), so
// the body can grow without stress. The exact solution is the homogeneous
// expansion x = gamma^(1/3) xi, so the deformed volume must equal the
// volumetric growth factor gamma. This is checked for the incompressible
// and the nearly incompressible formulations, with discontinuous and
// continuous pressures, on uniform and on refined (hanging-node) meshes.

// Generic oomph-lib headers
#include "generic.h"

// Solid mechanics
#include "solid.h"

// The mesh
#include "meshes/simple_cubic_mesh.h"

using namespace std;

using namespace oomph;


//=========================================================================
/// Unit cube mesh upgraded to become a solid mesh
//=========================================================================
template<class ELEMENT>
class ElasticUnitCubeMesh : public virtual SimpleCubicMesh<ELEMENT>,
                            public virtual SolidMesh
{
public:
 /// Constructor: n elements in each direction
 ElasticUnitCubeMesh(const unsigned& n)
  : SimpleCubicMesh<ELEMENT>(n, n, n, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0)
 {
  // Assign the initial Lagrangian coordinates
  set_lagrangian_nodal_coordinates();
 }
};


//=========================================================================
/// Refineable unit cube mesh upgraded to become a solid mesh
//=========================================================================
template<class ELEMENT>
class RefineableElasticUnitCubeMesh
 : public virtual SimpleCubicMesh<ELEMENT>,
   public virtual RefineableBrickMesh<ELEMENT>,
   public virtual SolidMesh
{
public:
 /// Constructor: n elements in each direction
 RefineableElasticUnitCubeMesh(const unsigned& n)
  : SimpleCubicMesh<ELEMENT>(n, n, n, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0),
    RefineableBrickMesh<ELEMENT>(),
    SolidMesh()
 {
  this->setup_octree_forest();

  // Assign the initial Lagrangian coordinates
  set_lagrangian_nodal_coordinates();
 }
};


//================================================================
/// Global variables
//================================================================
namespace Global_Physical_Variables
{
 /// Pointer to constitutive law
 ConstitutiveLaw* Constitutive_law_pt = 0;

 /// Elastic modulus
 double E = 1.0;

 /// Poisson's ratio (only relevant for the nearly incompressible case)
 double Nu = 0.45;

 /// Uniform volumetric growth factor
 double Gamma = 1.0;

 /// Isotropic growth function: uniform growth by Gamma
 void growth_function(const Vector<double>& xi, double& gamma)
 {
  gamma = Gamma;
 }

} // namespace Global_Physical_Variables


//======================================================================
/// Isotropic growth of a unit cube with traction-free faces
//======================================================================
template<class ELEMENT, class MESH>
class IsotropicGrowthProblem : public Problem
{
public:
 /// Constructor: specify whether the formulation is incompressible
 /// and whether to refine one element (to create hanging nodes)
 IsotropicGrowthProblem(const bool& incompressible,
                        const bool& refine_one_element);

 /// Grow the cube through a sequence of growth factors and write
 /// gamma and the deformed volume to the trace file after each solve
 void run(ofstream& trace_file);

 /// Access function for the mesh
 MESH* mesh_pt()
 {
  return dynamic_cast<MESH*>(Problem::mesh_pt());
 }
};


//======================================================================
/// Constructor
//======================================================================
template<class ELEMENT, class MESH>
IsotropicGrowthProblem<ELEMENT, MESH>::IsotropicGrowthProblem(
 const bool& incompressible, const bool& refine_one_element)
{
 if (incompressible)
 {
  oomph_info << "\nBuilding incompressible problem" << std::endl;
 }
 else
 {
  oomph_info << "\nBuilding nearly incompressible problem" << std::endl;
 }

 // Build a 2x2x2 mesh of the unit cube
 unsigned n = 2;
 Problem::mesh_pt() = new MESH(n);

 // Refine one element to create hanging nodes
 if (refine_one_element)
 {
  Vector<unsigned> to_be_refined(1, 0);
  refine_selected_elements(to_be_refined);
 }

 // Constrain the normal displacement on the symmetry planes
 // x=0, y=0 and z=0; all other faces are traction-free
 unsigned n_node = mesh_pt()->nnode();
 for (unsigned j = 0; j < n_node; j++)
 {
  SolidNode* nod_pt = mesh_pt()->node_pt(j);
  for (unsigned i = 0; i < 3; i++)
  {
   if (std::fabs(nod_pt->xi(i)) < 1.0e-12)
   {
    nod_pt->pin_position(i);
   }
  }
 }

 // Set the constitutive law, growth function and
 // incompressible/nearly incompressible
 unsigned n_element = mesh_pt()->nelement();
 for (unsigned e = 0; e < n_element; e++)
 {
  ELEMENT* el_pt = dynamic_cast<ELEMENT*>(mesh_pt()->element_pt(e));

  el_pt->constitutive_law_pt() = Global_Physical_Variables::Constitutive_law_pt;

  el_pt->isotropic_growth_fct_pt() =
   Global_Physical_Variables::growth_function;

  if (incompressible)
  {
   el_pt->set_incompressible();
  }
  else
  {
   el_pt->set_compressible();
  }
 }

 // Pin the redundant solid pressures (if any)
 PVDEquationsBase<3>::pin_redundant_nodal_solid_pressures(
  mesh_pt()->element_pt());

 // Converge tightly so the volume check is not limited by the
 // Newton tolerance
 Newton_solver_tolerance = 1.0e-12;

 oomph_info << "Number of equations: " << assign_eqn_numbers() << std::endl;
}



//======================================================================
/// Grow the cube and document the volume after each solve
//======================================================================
template<class ELEMENT, class MESH>
void IsotropicGrowthProblem<ELEMENT, MESH>::run(ofstream& trace_file)
{
 // Growth factors to step through
 Vector<double> gamma_values(3);
 gamma_values[0] = 0.8;
 gamma_values[1] = 1.2;
 gamma_values[2] = 1.5;

 unsigned n_gamma = gamma_values.size();
 for (unsigned k = 0; k < n_gamma; k++)
 {
  Global_Physical_Variables::Gamma = gamma_values[k];

  newton_solve();

  // Volume of the deformed (Eulerian) configuration: should equal gamma
  double volume = mesh_pt()->total_size();

  oomph_info << "gamma = " << Global_Physical_Variables::Gamma
             << "   volume = " << volume
             << "   error = " << std::fabs(volume - Global_Physical_Variables::Gamma)
             << std::endl;

  trace_file << Global_Physical_Variables::Gamma << " " << volume
             << std::endl;
 }
}


//======================================================================
/// Driver for isotropic growth of a unit cube
//======================================================================
int main()
{
 // Define the constitutive law
 Global_Physical_Variables::Constitutive_law_pt =
  new GeneralisedHookean(&Global_Physical_Variables::Nu,
                         &Global_Physical_Variables::E);

 // Output
 DocInfo doc_info;
 doc_info.set_directory("RESLT");
 ofstream trace_file((doc_info.directory() + "/trace.dat").c_str());
 trace_file.precision(14);

 // Loop over nearly incompressible (i=0) and incompressible (i=1)
 // formulations
 for (unsigned i = 0; i < 2; i++)
 {
  bool incompressible = (i == 1);

  // Discontinuous pressure
  {
   IsotropicGrowthProblem<QPVDElementWithPressure<3>,
                          ElasticUnitCubeMesh<QPVDElementWithPressure<3> > >
    problem(incompressible, false);
   problem.run(trace_file);
  }

  // Continuous pressure
  {
   IsotropicGrowthProblem<
    QPVDElementWithContinuousPressure<3>,
    ElasticUnitCubeMesh<QPVDElementWithContinuousPressure<3> > >
    problem(incompressible, false);
   problem.run(trace_file);
  }

  // Refineable discontinuous pressure, with hanging nodes
  {
   IsotropicGrowthProblem<
    RefineableQPVDElementWithPressure<3>,
    RefineableElasticUnitCubeMesh<RefineableQPVDElementWithPressure<3> > >
    problem(incompressible, true);
   problem.run(trace_file);
  }

  // Refineable continuous pressure, with hanging nodes
  {
   IsotropicGrowthProblem<
    RefineableQPVDElementWithContinuousPressure<3>,
    RefineableElasticUnitCubeMesh<
     RefineableQPVDElementWithContinuousPressure<3> > >
    problem(incompressible, true);
   problem.run(trace_file);
  }
 }

 trace_file.close();

 delete Global_Physical_Variables::Constitutive_law_pt;
}
