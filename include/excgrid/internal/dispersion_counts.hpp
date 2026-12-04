#pragma once

#include "excgrid/dispersion_export.h"
#include "excgrid/d4.hpp"
#include "excgrid/dispersion.hpp"
#include "excgrid/geometry.hpp"

#include <cstdint>
#include <vector>

namespace excgrid::internal {

/// The observed operation counts of one dispersion evaluation, incremented at
/// the library's real loop, factorisation and solve sites - never reconstructed
/// from formulas.  A counting evaluation runs the same code with a non-null
/// counter; the production entries pass none and pay one null test per loop.
///
/// The pair/triple counters are per evaluation: the shared two-body pass and
/// the derivative path's own loops both contribute, so the record states the
/// derivative order the counts belong to.  A candidate is a pair/triple the
/// loop visited; a rejected candidate is one a distance, zero-separation or
/// cutoff check dropped; an accumulated term is one whose contribution entered
/// the sum.  The solve counters record each factorisation and each triangular
/// solve call with its matrix order.  Allocation high-water marks are measured
/// by the counting harness's scoped allocator, not here.
/// \ingroup excgrid-d4
struct DispersionOperationCounts {
    std::uint64_t pairCandidates = 0; ///< Pairs visited by the evaluation's pair loops.
    std::uint64_t pairCutoffRejects = 0; ///< Pairs a distance or cutoff check dropped.
    std::uint64_t pairTermsAccumulated = 0; ///< Pairs whose term entered the sum.
    std::uint64_t tripleCandidates = 0; ///< Triples visited by the ATM loops.
    std::uint64_t tripleCutoffRejects = 0; ///< Triples the three-body checks dropped.
    std::uint64_t tripleTermsAccumulated = 0; ///< Triples whose ATM term entered the sum.

    std::vector<std::uint64_t> choleskyOrders; ///< One entry per factorisation: its matrix order.
    std::vector<std::uint64_t> solveOrders; ///< One entry per triangular-solve call: its order.
    std::uint64_t triangularSolveCalls = 0; ///< Forward-and-back solve calls (two sweeps each).

    std::uint64_t d3C6PairAccumulations = 0; ///< D3 C6 pair contributions.
    std::uint64_t d3C8PairAccumulations = 0; ///< D3 C8 pair contributions.
    std::uint64_t d3AtmTripletAccumulations = 0; ///< D3 three-body triplet contributions.
    std::uint64_t d4TwoBodyPairAccumulations = 0; ///< D4 two-body pair contributions.
    std::uint64_t d4AtmTripletAccumulations = 0; ///< D4 Axilrod-Teller-Muto triplet contributions.
};

/// Evaluates D4 with the operation counters observed; the evaluation is the
/// production path with a non-null counter.
/// \param geometry The molecule, its positions in Bohr.
/// \param parameters The functional's parameter set.
/// \param request The derivative order, the three-body switch and the total charge.
/// \param counts Filled with the observed operation counts.
/// \returns The same result and refusals as D4Evaluate.
/// \ingroup excgrid-d4
EXCGRID_DISPERSION_EXPORT Result<D4Result> D4EvaluateCounted(const Geometry& geometry,
                                                            const D4Parameters& parameters,
                                                            const D4Request& request,
                                                            DispersionOperationCounts& counts);

/// Evaluates D3 with the operation counters observed; the evaluation is the
/// production path with a non-null counter.
/// \param geometry The molecule, its positions in Bohr.
/// \param parameters The typed parameter set.
/// \param request The derivative order.
/// \param counts Filled with the observed operation counts.
/// \returns The same result and refusals as D3Evaluate.
/// \ingroup excgrid-d3
EXCGRID_DISPERSION_EXPORT Result<D3Result> D3EvaluateCounted(const Geometry& geometry,
                                                            const D3ParameterSet& parameters,
                                                            const D3Request& request,
                                                            DispersionOperationCounts& counts);

} // namespace excgrid::internal
