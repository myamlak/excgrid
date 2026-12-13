// Internal D4 reference conventions for measurement builds; not installed and
// not part of the consumer surface.
//
// The release model follows the reference program's 4.3.1 behaviour.  To
// separate one convention from another, a measurement rebuilds the
// dispersion component with EXCGRID_D4_CONVENTIONS set to "papers" (all six
// reverts of the paper's stated model at once) or to one "ablate-*" value (a
// single revert).  The build maps that option to EXCGRID_D4_VARIANT, defined
// only on the dispersion sources; a normal build defines nothing and reads
// none of this.

#ifndef EXCGRID_D4_VARIANT
#define EXCGRID_D4_VARIANT 0
#endif

namespace excgrid::d4internal {

inline constexpr int kVariant = EXCGRID_D4_VARIANT;

/// The paper's stated model: every revert at once.
inline constexpr bool kPapers = kVariant == 1;

/// The charge model's coordination-number cap replaced by the identity.
inline constexpr bool kLegacyCap = kPapers || kVariant == 2;

/// Reference counts binned by the weighting CN instead of the binning CN.
inline constexpr bool kLegacyCounts = kPapers || kVariant == 3;

/// The reduced reference polarizability not clipped at zero.
inline constexpr bool kLegacyZeroClip = kPapers || kVariant == 4;

/// The secondary element taken from the formula instead of the system index.
inline constexpr bool kChemicalXElement = kPapers || kVariant == 5;

/// The secondary molecule's own reference charge instead of zero.
inline constexpr bool kLegacyReferenceCharge = kPapers || kVariant == 6;

/// The reference CN and charge at the pre-0.26.0 emission's precision.
inline constexpr bool kLegacyPrecision = kPapers || kVariant == 7;

static_assert(kVariant >= 0 && kVariant <= 7,
              "EXCGRID_D4_VARIANT must be 0 (fixed) through 7 (ablate-precision)");

} // namespace excgrid::d4internal
