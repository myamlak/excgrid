#pragma once

#include "excgrid/dispersion_export.h"

#include "excgrid/error.hpp"
#include "excgrid/geometry.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <variant>
#include <vector>

namespace excgrid {

/// \defgroup excgrid-d3 Grimme D3 dispersion
///
/// The DFT-D3 two-body dispersion correction in its zero-damping and
/// Becke-Johnson forms (Grimme, Antony, Ehrlich, Krieg, J. Chem. Phys. 132
/// (2010) 154104; Grimme, Ehrlich, Goerigk, J. Comput. Chem. 32 (2011) 1456).
/// \{

/// The combined D3 parameters of one functional, kept for source compatibility.
///
/// The zero-damping form reads s6, s8, rs6, alpha6, rs8 and alpha8; the
/// Becke-Johnson form reads s6, s8, a1 and a2.  A set belongs to exactly one
/// damping: passing it to an evaluation of the other damping is
/// kInvalidArgument (see D3DampingMatches), never a silent ignore of the
/// fields that damping would not read.  New code uses D3ParameterSet; this
/// type remains for the legacy entry points and migrates through
/// MakeD3ParameterSet.
/// \ingroup excgrid-d3
struct LegacyD3Parameters {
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

/// The zero-damping parameters of one functional.  The damping identity is the
/// type, never a second tag: a set of this type cannot carry Becke-Johnson
/// fields.
/// \ingroup excgrid-d3
struct D3ZeroDampingParameters {
    double s6 = 1.0; ///< Global C6 scale.
    double s8 = 1.0; ///< C8 scale.
    double rs6 = 1.0; ///< The a1 damping scale of the R^6 term.
    double alpha6 = 14.0; ///< The a2 exponent of the R^6 term.
    double rs8 = 1.0; ///< The a1 damping scale of the R^8 term.
    double alpha8 = 16.0; ///< The a2 exponent of the R^8 term.
};

/// The Becke-Johnson parameters of one functional; the damping identity is the
/// type.
/// \ingroup excgrid-d3
struct D3BeckeJohnsonParameters {
    double s6 = 1.0; ///< Global C6 scale.
    double s8 = 1.0; ///< C8 scale.
    double a1 = 0.0; ///< The Becke-Johnson damping scale.
    double a2 = 0.0; ///< The Becke-Johnson damping offset, Bohr.
};

/// A typed D3 parameter set: the alternative is the damping identity.
/// \ingroup excgrid-d3
using D3ParameterSet = std::variant<D3ZeroDampingParameters, D3BeckeJohnsonParameters>;

/// The combined D3 parameters, deprecated in favour of D3ParameterSet.
/// \ingroup excgrid-d3
using D3Parameters [[deprecated("use D3ParameterSet and D3Evaluate(set, request)")]] =
    LegacyD3Parameters;

/// A D3 evaluation request.
/// \ingroup excgrid-d3
struct D3Request {
    /// 0 and 1 return the energy and its analytic gradient; 2 adds the analytic
    /// coordinate Hessian.
    int derivativeOrder = 0;
    /// The pair cut-off as a squared distance, Bohr^2: a pair is skipped when
    /// its squared distance exceeds it.  2000 Bohr^2 is the reference
    /// program's D3 default (a radius of 44.72 Bohr, 23.67 angstrom).  The
    /// operation-count records raise it above their cluster diameter so the
    /// counted pairs are not cutoff-pruned; a raised value is a counting
    /// policy for scale records, not a different model.
    double pairCutoffSquaredBohr = 2000.0;
};

/// The standard D3 parameter set of one method family in the selected damping.
/// \param name "b3lyp", "pbe", "pbe0", "bp86", "blyp", "revpbe", "pbesol",
/// "b97d", "tpss", "bpbe", "bhandhlyp", "b3pw91" or "hf".
/// \param damping The damping form the returned set is for; the variant
/// alternative carries it.
/// \returns The parameter set, or kInvalidArgument for an unknown name.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<D3ParameterSet> D3Preset(std::string_view name,
                                                          D3Damping damping = D3Damping::kZero);

/// Validates the combined parameters against the requested damping and
/// converts them to the typed set.
///
/// The inactive family's fields must sit at their compiled defaults: the
/// Becke-Johnson fields a1 and a2 are zero for zero damping, and the
/// zero-damping fields rs6 = 1, alpha6 = 14, rs8 = 1 and alpha8 = 16 for
/// Becke-Johnson damping.  A non-default inactive field is refused with
/// kInvalidArgument: it is a parameter set for the other damping, and the
/// adapter never silently discards a caller-supplied value.  The canonical
/// diagnostics (one per direction, naming only the offending fields in stable
/// order) are specified for the consuming parser; this Result carries the
/// code.
/// \param parameters The combined parameters.
/// \param requestedDamping The damping the caller will evaluate with.
/// \returns The typed set, or kInvalidArgument for a cross-family field.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<D3ParameterSet> MakeD3ParameterSet(
    const LegacyD3Parameters& parameters, D3Damping requestedDamping);

/// The combined legacy view of a typed set, for the deprecated entry points.
/// The inactive family's fields are filled with their compiled defaults, so a
/// typed set converted through this view satisfies D3DampingMatches for its own
/// damping.
/// \param parameters The typed set.
/// \returns The combined view.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT LegacyD3Parameters AsLegacyD3Parameters(const D3ParameterSet& parameters) noexcept;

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
EXCGRID_DISPERSION_EXPORT bool D3DampingMatches(const LegacyD3Parameters& parameters,
                                                       D3Damping damping) noexcept;

/// The D3 dispersion energy of the geometry, in Hartree.
/// \param geometry The molecule.
/// \param parameters The functional's parameter set (zero damping).
/// \returns The energy, or kUnsupported for an element above the table's
/// range, or kInvalidArgument for a set carrying Becke-Johnson fields.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<double> GrimmeD3Energy(const Geometry& geometry,
                                                         const LegacyD3Parameters& parameters);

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
EXCGRID_DISPERSION_EXPORT Result<D3Result> GrimmeD3(const Geometry& geometry,
                                                     const LegacyD3Parameters& parameters);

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
EXCGRID_DISPERSION_EXPORT Result<D3Result> D3Evaluate(const Geometry& geometry,
                            const LegacyD3Parameters& parameters, D3Damping damping,
                            const D3Request& request);

/// Evaluates the D3 model of a typed parameter set; the variant alternative
/// selects the damping, so no second damping tag can contradict the set.
/// \param geometry The molecule.
/// \param parameters The typed parameter set.
/// \param request The derivative order: 0 or 1 for the energy and gradient, 2
/// for the Hessian.
/// \returns The energy and gradient; the Hessian at order 2; or a named refusal.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<D3Result> D3Evaluate(const Geometry& geometry,
                            const D3ParameterSet& parameters, const D3Request& request);

} // namespace excgrid
