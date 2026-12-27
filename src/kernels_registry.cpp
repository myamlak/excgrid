#include "excgrid/arrays.hpp"
#include "excgrid/kernel.hpp"
#include "functional_parts.hpp"
#include "instruction_set.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <string_view>

namespace excgrid {

namespace {

using internal::Evaluator;
using internal::Recipe;
using internal::Term;

inline constexpr std::size_t kMostQuantities = 7;
inline constexpr std::size_t kMostColumns = ArrayColumnCount(kMostQuantities, 3);

/// How many points of a sum are held in the intermediate storage at once.
inline constexpr std::size_t kBlockPoints = 64;

static_assert(ComponentMask::Collinear().ActiveCount() == kMostQuantities &&
                  IndexOf(Component::RhoB) == 1 && IndexOf(Component::SigmaBb) == 4 &&
                  IndexOf(Component::TauB) == 6,
              "the array evaluators read rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB");

[[nodiscard]] constexpr std::size_t CountQuantities(vector::Level level,
                                                    bool isPolarized) noexcept {
    return static_cast<std::size_t>(vector::QuantityCount(level, isPolarized));
}

/// The column of a functional's derivative that a summand with fewer quantities
/// contributes to.
[[nodiscard]] constexpr std::size_t WiderColumn(std::size_t column,
                                                std::size_t quantities,
                                                std::size_t widerQuantities) noexcept {
    if (column <= quantities)
    {
        return column;
    }

    for (std::size_t i = 0; i < quantities; ++i)
    {
        for (std::size_t j = i; j < quantities; ++j)
        {
            if (ArrayColumn(quantities, i, j) == column)
            {
                return ArrayColumn(widerQuantities, i, j);
            }
        }
    }

    // The order of the third derivatives does not depend on the number of quantities.
    return ArrayColumnCount(widerQuantities, 2) + (column - ArrayColumnCount(quantities, 2));
}

[[nodiscard]] Evaluator EvaluatorOf(const Term& term, bool isPolarized, int order) noexcept {
    const auto& part = internal::UsedEvaluators()[static_cast<std::size_t>(term.part)];
    return (isPolarized ? part.openShell : part.closedShell)[static_cast<std::size_t>(order - 1)];
}

/// Evaluates a sum; a null column is not written.
void EvaluateRecipe(const Recipe& recipe,
                    bool isPolarized,
                    const double* const* inputs,
                    double* const* columns,
                    std::size_t count,
                    int order) noexcept {
    if (recipe.count == 1 && recipe.terms[0].weight == 1.0)
    {
        EvaluatorOf(recipe.terms[0], isPolarized, order)(inputs, columns, count);
        return;
    }

    const std::size_t quantities = CountQuantities(recipe.level, isPolarized);
    const std::size_t columnCount = ArrayColumnCount(quantities, order);

    std::array<double, kMostColumns * kBlockPoints> storage;
    std::array<double*, kMostColumns> partColumns{};
    std::array<const double*, kMostQuantities> blockInputs{};

    for (std::size_t start = 0; start < count; start += kBlockPoints)
    {
        const std::size_t points = std::min(kBlockPoints, count - start);

        for (std::size_t q = 0; q < quantities; ++q)
        {
            blockInputs[q] = inputs[q] + start;
        }

        for (std::size_t c = 0; c < columnCount; ++c)
        {
            if (columns[c] != nullptr)
            {
                std::fill_n(columns[c] + start, points, 0.0);
            }
        }

        for (std::size_t t = 0; t < recipe.count; ++t)
        {
            const Term& term = recipe.terms[t];
            const std::size_t partQuantities = CountQuantities(term.level, isPolarized);
            const std::size_t partCount = ArrayColumnCount(partQuantities, order);

            for (std::size_t c = 0; c < partCount; ++c)
            {
                const bool isWanted =
                    columns[WiderColumn(c, partQuantities, quantities)] != nullptr;
                partColumns[c] = isWanted ? storage.data() + c * kBlockPoints : nullptr;
            }

            EvaluatorOf(term, isPolarized, order)(blockInputs.data(), partColumns.data(), points);

            for (std::size_t c = 0; c < partCount; ++c)
            {
                if (partColumns[c] == nullptr)
                {
                    continue;
                }

                double* const target = columns[WiderColumn(c, partQuantities, quantities)] + start;

                for (std::size_t p = 0; p < points; ++p)
                {
                    target[p] += term.weight * partColumns[c][p];
                }
            }
        }
    }
}

/// The caller's components a functional has derivatives by.
struct ActiveComponents {
    ComponentMask mask{}; ///< The components.
    std::size_t count = 0; ///< How many there are.
    std::array<std::size_t, kMostQuantities> places{}; ///< Their places among the inputs.
};

[[nodiscard]] ActiveComponents ActiveOf(const ComponentMask& caller,
                                        std::size_t quantities) noexcept {
    ActiveComponents active;

    for (std::size_t q = 0; q < quantities; ++q)
    {
        const auto id = static_cast<Component>(q);

        if (caller.Test(id))
        {
            active.mask.Set(id);
            active.places[active.count++] = q;
        }
    }

    return active;
}

/// One functional of the registry.
class RegisteredFunctional final : public XcFunctional {
public:
    constexpr RegisteredFunctional() = default;

    constexpr RegisteredFunctional(std::string_view name, const Recipe& recipe) noexcept :
        _name(name), _recipe(recipe) {}

    [[nodiscard]] std::string_view Name() const noexcept {
        return _name;
    }

    [[nodiscard]] const Recipe& Composition() const noexcept {
        return _recipe;
    }

    [[nodiscard]] bool UsesGradient() const override {
        return _recipe.level != vector::Level::kDensity;
    }

    [[nodiscard]] double ExchangeFraction() const override {
        return _recipe.exactExchange.fullRange;
    }

    [[nodiscard]] ExactExchange ExactExchangeParts() const noexcept override {
        const auto& exact = _recipe.exactExchange;
        return {exact.fullRange, exact.longRange, exact.omega};
    }

    [[nodiscard]] ComponentMask RequiredMask() const override {
        return Quantities();
    }

    [[nodiscard]] ComponentMask SecondDerivativeMask() const noexcept override {
        return Quantities();
    }

    [[nodiscard]] ComponentMask ThirdDerivativeMask() const noexcept override {
        return Quantities();
    }

    [[nodiscard]] KernelStatus EvaluatePoint(const PointInputs& inputs,
                                             PointResult& result) const override {
        FoldPoint(Compute(inputs, 1), inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointWithSecondDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        PointSecondDerivative& second) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const std::size_t quantities = Count();
        const ActiveComponents active = ActiveOf(inputs.mask, quantities);

        if (active.count == 0 || rightHandSide.size() % active.count != 0)
        {
            return KernelStatus::kRefusedUnsupportedCombination;
        }

        if (rightHandSide.size() > kSecondDerivativeCapacity)
        {
            return KernelStatus::kRefusedExhaustedCapacity;
        }

        const PointColumns values = Compute(inputs, 2);
        second.mask = active.mask;
        second.rightHandSides = rightHandSide.size() / active.count;

        for (std::size_t side = 0; side < second.rightHandSides; ++side)
        {
            for (std::size_t i = 0; i < active.count; ++i)
            {
                double sum = 0.0;

                for (std::size_t j = 0; j < active.count; ++j)
                {
                    const auto [low, high] = std::minmax(active.places[i], active.places[j]);
                    sum += values[ArrayColumn(quantities, low, high)] *
                           rightHandSide[side * active.count + j];
                }

                second.contracted[side * active.count + i] = sum;
            }
        }

        FoldPoint(values, inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialising(
        const PointInputs& inputs,
        PointResult& result,
        PointSecondDerivativeMatrix& matrix) const override {
        const KernelStatus coverage =
            SecondDerivativeStatus(inputs.mask, RequiredMask(), SecondDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const std::size_t quantities = Count();
        const ActiveComponents active = ActiveOf(inputs.mask, quantities);
        const PointColumns values = Compute(inputs, 2);
        matrix = {};
        matrix.mask = active.mask;
        std::size_t entry = 0;

        for (std::size_t i = 0; i < active.count; ++i)
        {
            for (std::size_t j = i; j < active.count; ++j)
            {
                matrix.upper[entry++] =
                    values[ArrayColumn(quantities, active.places[i], active.places[j])];
            }
        }

        FoldPoint(values, inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointWithThirdDerivatives(
        const PointInputs& inputs,
        std::span<const double> rightHandSide,
        PointResult& result,
        std::span<double> contracted) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const std::size_t quantities = Count();
        const ActiveComponents active = ActiveOf(inputs.mask, quantities);
        const std::size_t pairWidth = 2 * active.count;

        if (pairWidth == 0 || rightHandSide.size() % pairWidth != 0 ||
            contracted.size() < rightHandSide.size() / 2)
        {
            return KernelStatus::kRefusedUnsupportedCombination;
        }

        const PointColumns values = Compute(inputs, 3);
        const std::size_t pairs = rightHandSide.size() / pairWidth;

        for (std::size_t pair = 0; pair < pairs; ++pair)
        {
            const auto u = rightHandSide.subspan(pair * pairWidth, active.count);
            const auto v = rightHandSide.subspan(pair * pairWidth + active.count, active.count);

            for (std::size_t i = 0; i < active.count; ++i)
            {
                double sum = 0.0;

                for (std::size_t j = 0; j < active.count; ++j)
                {
                    for (std::size_t k = 0; k < active.count; ++k)
                    {
                        std::array places{active.places[i], active.places[j], active.places[k]};
                        std::ranges::sort(places);
                        sum += values[ArrayColumn(quantities, places[0], places[1], places[2])] *
                               u[j] * v[k];
                    }
                }

                contracted[pair * active.count + i] = sum;
            }
        }

        FoldPoint(values, inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluatePointMaterialisingThirdDerivatives(
        const PointInputs& inputs,
        PointResult& result,
        PointThirdDerivativeTensor& tensor) const override {
        const KernelStatus coverage =
            ThirdDerivativeStatus(inputs.mask, RequiredMask(), ThirdDerivativeMask());

        if (coverage != KernelStatus::kOk)
        {
            return coverage;
        }

        const std::size_t quantities = Count();
        const ActiveComponents active = ActiveOf(inputs.mask, quantities);
        const PointColumns values = Compute(inputs, 3);
        tensor = {};
        tensor.mask = active.mask;
        std::size_t entry = 0;

        for (std::size_t k = 0; k < active.count; ++k)
        {
            for (std::size_t j = 0; j <= k; ++j)
            {
                for (std::size_t i = 0; i <= j; ++i)
                {
                    tensor.upper[entry++] = values[ArrayColumn(
                        quantities, active.places[i], active.places[j], active.places[k])];
                }
            }
        }

        FoldPoint(values, inputs.mask, result);
        return KernelStatus::kOk;
    }

    [[nodiscard]] KernelStatus EvaluateBatch(const BatchPointInputs& inputs,
                                             BatchPointOutputs& outputs) const override {
        const std::array<std::span<const double>, kMostQuantities> sources{inputs.rhoA,
                                                                           inputs.rhoB,
                                                                           inputs.sigmaAa,
                                                                           inputs.sigmaAb,
                                                                           inputs.sigmaBb,
                                                                           inputs.tauA,
                                                                           inputs.tauB};
        const std::array<std::span<double>, 1 + kMostQuantities> targets{outputs.exc,
                                                                         outputs.vrhoA,
                                                                         outputs.vrhoB,
                                                                         outputs.vsigmaAa,
                                                                         outputs.vsigmaAb,
                                                                         outputs.vsigmaBb,
                                                                         outputs.vtauA,
                                                                         outputs.vtauB};
        const std::size_t count = inputs.size();
        const ComponentMask required = RequiredMask();
        const auto hasLength = [&](const auto& values) { return values.size() == count; };

        if (!std::ranges::all_of(sources, hasLength) || !std::ranges::all_of(targets, hasLength) ||
            outputs.pointStatus.size() != count ||
            (inputs.mask.bits & required.bits) != required.bits)
        {
            return KernelStatus::kRefusedUnsupportedCombination;
        }

        const std::size_t quantities = Count();
        std::array<double, (1 + kMostQuantities) * kBlockPoints> storage;

        for (std::size_t start = 0; start < count; start += kBlockPoints)
        {
            const std::size_t points = std::min(kBlockPoints, count - start);

            for (std::size_t p = 0; p < points; ++p)
            {
                PointInputs point;

                for (std::size_t q = 0; q < kMostQuantities; ++q)
                {
                    if (const auto id = static_cast<Component>(q); inputs.mask.Test(id))
                    {
                        point.Set(id, sources[q][start + p]);
                    }
                }

                outputs.pointStatus[start + p] = ValidatePointDomain(point, required);
            }

            std::array<const double*, kMostQuantities> blockInputs{};
            std::array<double*, 1 + kMostQuantities> blockColumns{};

            for (std::size_t q = 0; q < quantities; ++q)
            {
                blockInputs[q] = sources[q].data() + start;
            }

            for (std::size_t c = 0; c <= quantities; ++c)
            {
                blockColumns[c] = storage.data() + c * kBlockPoints;
            }

            EvaluateRecipe(_recipe, true, blockInputs.data(), blockColumns.data(), points, 1);

            for (std::size_t c = 0; c <= kMostQuantities; ++c)
            {
                for (std::size_t p = 0; p < points; ++p)
                {
                    if (outputs.pointStatus[start + p] == KernelStatus::kOk)
                    {
                        targets[c][start + p] = c <= quantities ? blockColumns[c][p] : 0.0;
                    }
                }
            }
        }

        return KernelStatus::kOk;
    }

private:
    using PointColumns = std::array<double, kMostColumns>;

    [[nodiscard]] std::size_t Count() const noexcept {
        return CountQuantities(_recipe.level, true);
    }

    [[nodiscard]] ComponentMask Quantities() const noexcept {
        return ActiveOf(ComponentMask::Collinear(), Count()).mask;
    }

    [[nodiscard]] PointColumns Compute(const PointInputs& inputs, int order) const noexcept {
        PointColumns values;
        std::array<double, kMostQuantities> quantities{};
        std::array<const double*, kMostQuantities> addresses{};
        std::array<double*, kMostColumns> columns;

        for (std::size_t q = 0; q < kMostQuantities; ++q)
        {
            quantities[q] = inputs.Get(static_cast<Component>(q));
            addresses[q] = &quantities[q];
        }

        for (std::size_t c = 0; c < ArrayColumnCount(Count(), order); ++c)
        {
            columns[c] = &values[c];
        }

        EvaluateRecipe(_recipe, true, addresses.data(), columns.data(), 1, order);
        return values;
    }

    void FoldPoint(const PointColumns& values,
                   const ComponentMask& mask,
                   PointResult& result) const noexcept {
        result.version = kSchemaVersion;
        result.mask = mask;
        result.exc = values[0];
        result.first = {};

        for (std::size_t q = 0; q < Count(); ++q)
        {
            if (mask.Test(static_cast<Component>(q)))
            {
                result.first[q] = values[1 + q];
            }
        }
    }

    std::string_view _name;
    Recipe _recipe{};
};

[[nodiscard]] consteval std::size_t CountFunctionals() {
    std::size_t count = 0;
    vector::VisitAllFunctionals([&](std::string_view, const auto&, const auto&) { ++count; });
    return count;
}

inline constexpr std::size_t kFunctionalCount = CountFunctionals();

struct NamedRecipe {
    std::string_view name;
    Recipe recipe;
};

[[nodiscard]] consteval std::array<NamedRecipe, kFunctionalCount> CollectRecipes() {
    std::array<NamedRecipe, kFunctionalCount> recipes{};
    std::size_t next = 0;
    vector::VisitAllFunctionals(
        [&](std::string_view name, const vector::HybridExchange& exact, const auto& functional) {
            NamedRecipe& entry = recipes[next++];
            entry.name = name;
            entry.recipe.exactExchange = exact;
            internal::AppendTerms(functional, 1.0, entry.recipe);
        });
    return recipes;
}

inline constexpr auto kRecipes = CollectRecipes();

/// Whether every summand is compiled into the library.
[[nodiscard]] consteval bool AllPartsAreCompiled() {
    return std::ranges::all_of(kRecipes, [](const NamedRecipe& entry) {
        return std::ranges::all_of(
            entry.recipe.terms.begin(),
            entry.recipe.terms.begin() + static_cast<std::ptrdiff_t>(entry.recipe.count),
            [](const Term& term) { return term.part != internal::Part::kCount; });
    });
}

static_assert(AllPartsAreCompiled(),
              "a functional of the catalogue uses a part that src/functional_parts.inc lacks");

/// The exchange of a hybrid adds up to one electron's worth: the full-range density
/// functional exchange has the weight 1 - fullRange - longRange, and the short-range
/// exchange has the weight longRange at the same range parameter.
[[nodiscard]] consteval bool ExchangeAddsUp() {
    const auto isClose = [](double a, double b) { return a - b < 1e-14 && b - a < 1e-14; };

    return std::ranges::all_of(kRecipes, [&](const NamedRecipe& entry) {
        const vector::HybridExchange& exact = entry.recipe.exactExchange;
        double fullRange = 0.0;
        double shortRange = 0.0;
        bool hasSameOmega = true;

        for (std::size_t t = 0; t < entry.recipe.count; ++t)
        {
            const Term& term = entry.recipe.terms[t];

            if (term.omega != 0.0)
            {
                shortRange += term.weight;
                hasSameOmega = hasSameOmega && term.omega == exact.omega;
            } else if (term.isExchange)
            { fullRange += term.weight; }
        }

        const bool isHybrid = exact.fullRange != 0.0 || exact.longRange != 0.0;
        return !isHybrid || (isClose(fullRange, 1.0 - exact.fullRange - exact.longRange) &&
                             isClose(shortRange, exact.longRange) && hasSameOmega);
    });
}

static_assert(ExchangeAddsUp(), "the exchange weights of a hybrid functional do not add up to one");

template <std::size_t... kIndices>
constexpr std::array<RegisteredFunctional, kFunctionalCount> MakeRegistry(
    std::index_sequence<kIndices...> /*indices*/) noexcept {
    return {RegisteredFunctional(kRecipes[kIndices].name, kRecipes[kIndices].recipe)...};
}

const std::array<RegisteredFunctional, kFunctionalCount> kRegistry =
    MakeRegistry(std::make_index_sequence<kFunctionalCount>{});

[[nodiscard]] consteval std::array<std::string_view, kFunctionalCount> CollectNames() {
    std::array<std::string_view, kFunctionalCount> names{};
    std::ranges::transform(kRecipes, names.begin(), &NamedRecipe::name);
    return names;
}

constexpr std::array<std::string_view, kFunctionalCount> kNames = CollectNames();

/// The registry's object behind a reference, or null for another object.
const RegisteredFunctional* Registered(const XcFunctional& functional) noexcept {
    for (const RegisteredFunctional& entry : kRegistry)
    {
        if (&entry == &functional)
        {
            return &entry;
        }
    }

    return nullptr;
}

const XcFunctional* LookupFunctional(std::string_view name) noexcept {
    for (const RegisteredFunctional& entry : kRegistry)
    {
        if (entry.Name() == name)
        {
            return &entry;
        }
    }

    return nullptr;
}

KernelStatus EvaluateArrays(const XcFunctional& functional,
                            bool isPolarized,
                            std::span<const double* const> inputs,
                            std::span<double* const> columns,
                            std::size_t count,
                            int order) noexcept {
    const RegisteredFunctional* const registered = Registered(functional);

    if (registered == nullptr)
    {
        return KernelStatus::kRefusedUnsupportedCapability;
    }

    const Recipe& recipe = registered->Composition();
    const std::size_t quantities = CountQuantities(recipe.level, isPolarized);

    if (order < 1 || order > static_cast<int>(internal::kHighestOrder) ||
        inputs.size() != quantities || columns.size() != ArrayColumnCount(quantities, order))
    {
        return KernelStatus::kRefusedUnsupportedCombination;
    }

    EvaluateRecipe(recipe, isPolarized, inputs.data(), columns.data(), count, order);
    return KernelStatus::kOk;
}

} // namespace

KernelStatus EvaluateClosedShellArrays(const XcFunctional& functional,
                                       std::span<const double* const> inputs,
                                       std::span<double* const> columns,
                                       std::size_t count,
                                       int order) noexcept {
    return EvaluateArrays(functional, false, inputs, columns, count, order);
}

KernelStatus EvaluateOpenShellArrays(const XcFunctional& functional,
                                     std::span<const double* const> inputs,
                                     std::span<double* const> columns,
                                     std::size_t count,
                                     int order) noexcept {
    return EvaluateArrays(functional, true, inputs, columns, count, order);
}

Result<const XcFunctional*> ResolveFunctional(std::string_view name,
                                              ConsumerSupport support) noexcept {
    const XcFunctional* functional = LookupFunctional(name);

    if (functional == nullptr)
    {
        return std::unexpected(ErrorCode::kUnknownFunctional);
    }

    if (functional->IsRangeSeparated() && !support.rangeSeparatedExchange)
    {
        return std::unexpected(ErrorCode::kUnsupported);
    }

    return functional;
}

const XcFunctional* FindFunctional(std::string_view name) noexcept {
    const XcFunctional* functional = LookupFunctional(name);

    if (functional != nullptr && functional->IsRangeSeparated())
    {
        return nullptr;
    }

    return functional;
}

std::span<const std::string_view> FunctionalNames() noexcept {
    return kNames;
}

std::string_view FunctionalNameOf(const XcFunctional& functional) noexcept {
    const RegisteredFunctional* const registered = Registered(functional);
    return registered != nullptr ? registered->Name() : std::string_view{};
}

} // namespace excgrid
