#pragma once

#include "excgrid/dispersion_export.h"

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <vector>

namespace excgrid {

/// \defgroup excgrid-d3 Grimme D3 dispersion
///
/// The DFT-D3 two-body dispersion correction in its zero-damping and
/// Becke-Johnson forms (Grimme, Antony, Ehrlich, Krieg, J. Chem. Phys. 132
/// (2010) 154104; Grimme, Ehrlich, Goerigk, J. Comput. Chem. 32 (2011) 1456).
/// \{

/// The D3 parameters of one functional.
///
/// The zero-damping form reads s6, s8, rs6, alpha6, rs8 and alpha8; the
/// Becke-Johnson form reads s6, s8, a1 and a2.  D3Preset fills the set the
/// selected damping consumes and leaves the other fields at their defaults.
/// A set belongs to exactly one damping: passing it to an evaluation of the
/// other damping is kInvalidArgument (see D3DampingMatches), never a silent
/// ignore of the fields that damping would not read.
/// \ingroup excgrid-d3
struct D3Parameters {
    double s6 = 1.0; ///< Global C6 scale.
    double s8 = 1.0; ///< C8 scale.
    double rs6 = 1.0; ///< The a1 damping scale of the R^6 term (zero damping).
    double alpha6 = 14.0; ///< The a2 exponent of the R^6 term (zero damping).
    double rs8 = 1.0; ///< The a1 damping scale of the R^8 term (zero damping).
    double alpha8 = 16.0; ///< The a2 exponent of the R^8 term (zero damping).
    double a1 = 0.0; ///< The Becke-Johnson damping scale (Becke-Johnson damping).
    double a2 = 0.0; ///< The Becke-Johnson damping offset, Bohr (Becke-Johnson damping).
};

/// The damping function a D3 evaluation takes.
/// \ingroup excgrid-d3
enum class D3Damping : std::uint8_t {
    kZero, ///< The zero-damping scheme of GrimmeD3.
    kBeckeJohnson, ///< The Becke-Johnson damping form.
};

/// A D3 evaluation request.
/// \ingroup excgrid-d3
struct D3Request {
    /// 0 and 1 return the energy and its analytic gradient; 2 adds the analytic
    /// coordinate Hessian.
    int derivativeOrder = 0;
};

/// The standard D3 parameter set of one method family in the selected damping.
/// \param name "b3lyp", "pbe", "pbe0", "bp86", "blyp", "revpbe", "pbesol",
/// "b97d", "tpss", "bpbe", "bhandhlyp", "b3pw91" or "hf".
/// \param damping The damping form the returned set is for.
/// \returns The parameter set, or kInvalidArgument for an unknown name.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<D3Parameters> D3Preset(std::string_view name, D3Damping damping = D3Damping::kZero);

/// Whether a parameter set is shaped for the damping that will consume it.
///
/// A set is shaped for zero damping when its Becke-Johnson fields sit at their
/// struct defaults (a1 == 0 and a2 == 0), and for Becke-Johnson damping when
/// its zero-damping fields do (rs6 == 1, alpha6 == 14, rs8 == 1 and
/// alpha8 == 16).  A value in the other damping's fields is a parameter set
/// for that other damping: every D3 entry refuses it with kInvalidArgument
/// rather than silently ignoring it.  A default-constructed set is shaped for
/// both dampings.
/// \param parameters The parameter set.
/// \param damping The damping the evaluation will use.
/// \returns True when the set is shaped for that damping.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT bool D3DampingMatches(const D3Parameters& parameters, D3Damping damping) noexcept;

/// The D3 dispersion energy of the geometry, in Hartree.
/// \param geometry The molecule.
/// \param parameters The functional's parameter set (zero damping).
/// \returns The energy, or kUnsupported for an element above the table's
/// range, or kInvalidArgument for a set carrying Becke-Johnson fields.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<double> GrimmeD3Energy(const Geometry& geometry, const D3Parameters& parameters);

/// The D3 energy and its analytic coordinate gradient.
/// \ingroup excgrid-d3
struct D3Result {
    double energy = 0.0; ///< The dispersion energy (Hartree).
    std::vector<std::array<double, 3>> gradient; ///< One 3-vector per atom (Hartree/Bohr).
    /// The (3N)^2 row-major second derivatives, Hartree/Bohr^2; empty below
    /// derivative order 2.
    std::vector<double> hessian;
};

/// The D3 energy and its analytic coordinate gradient in one pass.
/// \param geometry The molecule.
/// \param parameters The functional's parameter set (zero damping).
/// \returns The energy and the gradient, or kUnsupported for an
/// out-of-table element, or kInvalidArgument for a set carrying
/// Becke-Johnson fields.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<D3Result> GrimmeD3(const Geometry& geometry, const D3Parameters& parameters);

/// Evaluates the D3 model of a geometry in the selected damping.
///
/// The energy is the two-body term of the C6 interpolation over the
/// coordination numbers, with the zero-damping or Becke-Johnson damping
/// function.  The coordinate gradient follows the same CN chain the
/// zero-damping entry computes, with the damping derivative of the selected
/// form; derivative order 2 returns the analytic Hessian of that energy.
/// \param geometry The molecule.
/// \param parameters The functional's parameter set for the damping.
/// \param damping The damping form the parameter set was built for.
/// \param request The derivative order: 0 or 1 for the energy and gradient, 2
/// for the Hessian.
/// \returns The energy, the gradient and (at order 2) the Hessian, or
/// kUnsupported for an out-of-table element, and kInvalidArgument for an
/// order outside 0 to 2 or a parameter set that carries the other damping's
/// fields (see D3DampingMatches).
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<D3Result> D3Evaluate(const Geometry& geometry, const D3Parameters& parameters,
                            D3Damping damping, const D3Request& request);

} // namespace excgrid
