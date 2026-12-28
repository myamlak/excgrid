// The Bragg-Slater covalent radii: Slater, J. Chem. Phys. 41 (1964) 3199.

#pragma once

#include <array>
#include <optional>

namespace excgrid::internal {

/// One element's tabulated covalent radius.
struct BraggSlaterEntry {
    int atomicNumber; ///< The element's Z.
    double radiusAngstrom; ///< Its covalent radius, in Angstrom.
};

/// The table: Z = 1 to 94.  Slater gives no radius for the noble gases, astatine and
/// francium: the noble gases have 1.0 here, At and Fr values between those of their
/// neighbours.  Other elements are refused.
inline constexpr std::array<BraggSlaterEntry, 94> kBraggSlaterRadii = {{
    {1, 0.35},  {2, 1.0},   {3, 1.45},  {4, 1.05},  {5, 0.85},  {6, 0.70},  {7, 0.65},  {8, 0.60},
    {9, 0.50},  {10, 1.0},  {11, 1.80}, {12, 1.50}, {13, 1.25}, {14, 1.10}, {15, 1.00}, {16, 1.00},
    {17, 1.00}, {18, 1.0},  {19, 2.20}, {20, 1.80}, {21, 1.60}, {22, 1.40}, {23, 1.35}, {24, 1.40},
    {25, 1.40}, {26, 1.40}, {27, 1.35}, {28, 1.35}, {29, 1.35}, {30, 1.35}, {31, 1.30}, {32, 1.25},
    {33, 1.15}, {34, 1.15}, {35, 1.15}, {36, 1.0},  {37, 2.35}, {38, 2.00}, {39, 1.80}, {40, 1.55},
    {41, 1.45}, {42, 1.45}, {43, 1.35}, {44, 1.30}, {45, 1.35}, {46, 1.40}, {47, 1.60}, {48, 1.55},
    {49, 1.55}, {50, 1.45}, {51, 1.45}, {52, 1.40}, {53, 1.40}, {54, 1.0},  {55, 2.60}, {56, 2.15},
    {57, 1.95}, {58, 1.85}, {59, 1.85}, {60, 1.85}, {61, 1.85}, {62, 1.85}, {63, 1.85}, {64, 1.80},
    {65, 1.75}, {66, 1.75}, {67, 1.75}, {68, 1.75}, {69, 1.75}, {70, 1.75}, {71, 1.75}, {72, 1.55},
    {73, 1.45}, {74, 1.35}, {75, 1.35}, {76, 1.30}, {77, 1.35}, {78, 1.35}, {79, 1.35}, {80, 1.50},
    {81, 1.90}, {82, 1.80}, {83, 1.60}, {84, 1.90}, {85, 1.45}, {86, 1.0},  {87, 1.80}, {88, 2.15},
    {89, 1.95}, {90, 1.80}, {91, 1.80}, {92, 1.75}, {93, 1.75}, {94, 1.75},
}};

/// Angstrom to Bohr.
inline constexpr double kAngstromToBohr = 1.8897261246257702;

/// The Bragg-Slater covalent radius of an element, in Bohr.
/// \param atomicNumber The element's Z.
/// \returns The tabulated radius in Bohr, or nothing for an element the
/// table does not carry (the caller refuses by name; there is no silent
/// fallback).
[[nodiscard]] inline std::optional<double> BraggSlaterRadius(int atomicNumber) noexcept {
    for (const BraggSlaterEntry& entry : kBraggSlaterRadii)
    {
        if (entry.atomicNumber == atomicNumber)
        {
            return entry.radiusAngstrom * kAngstromToBohr;
        }
    }

    return std::nullopt;
}

} // namespace excgrid::internal
