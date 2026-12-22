#include "storm/storage/valuations/ExpressionEvaluation.h"

#include <algorithm>
#include <bit>
#include <cstring>
#include <optional>
#include <span>

#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/UnexpectedException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/languages/umb/UmbModel.h"
#include "storm/storage/BitVector.h"
#include "storm/storage/valuations/ValuationsStorage.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCode.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCompiler.h"
#include "storm/storage/valuations/compiledexpressions/PackedLayout.h"
#include "storm/utility/macros.h"

namespace storm::storage::sparse {

namespace detail {

using namespace compiledexpressions;

static_assert(std::endian::native == std::endian::little, "Packed valuations can only be read on little endian machines.");

/// Non-owning view on packed valuations.
struct RawValuations {
    uint64_t numberOfEntities;
    std::vector<ValuationClassDescription> classes;
    std::span<char const> bytes;
    std::span<uint32_t const> entityToClass;  // empty if all entities are of class 0
};

/*!
 * Provides the packed valuations of the entities as 64-bit words.
 */
class WordBuffer {
   public:
    WordBuffer(std::span<char const> bytes, uint64_t maxBytesPerEntity) : bytes(bytes), buffer(maxBytesPerEntity / 8 + 2, 0) {}

    /// The bits beyond the end of the valuation are unspecified.
    uint64_t const* load(uint64_t position, uint64_t numBytes) {
        STORM_LOG_ASSERT(position + numBytes <= bytes.size(), "Valuation data is too short.");
        uint64_t const numWords = (numBytes + 7) / 8;
        if (position + numWords * 8 <= bytes.size()) {
            for (uint64_t i = 0; i < numWords; ++i) {
                std::memcpy(buffer.data() + i, bytes.data() + position + i * 8, 8);
            }
        } else {
            std::memcpy(buffer.data(), bytes.data() + position, numBytes);
        }
        return buffer.data();
    }

   private:
    std::span<char const> bytes;
    std::vector<uint64_t> buffer;
};

template<typename Arithmetic>
std::vector<storm::umb::GenericVector> evaluateExpressions(RawValuations const& valuations, std::vector<storm::expressions::Expression> const& expressions) {
    uint64_t const numClasses = valuations.classes.size();
    STORM_LOG_THROW(valuations.entityToClass.empty() || valuations.entityToClass.size() == valuations.numberOfEntities,
                    storm::exceptions::InvalidArgumentException, "The number of entities does not match the size of the class mapping.");
    STORM_LOG_THROW(numClasses == 1 || !valuations.entityToClass.empty() || valuations.numberOfEntities == 0, storm::exceptions::InvalidArgumentException,
                    "There are multiple valuation classes but no class mapping.");
    std::vector<bool> isClassUsed(numClasses, false);
    if (valuations.entityToClass.empty()) {
        std::fill(isClassUsed.begin(), isClassUsed.end(), true);
    } else {
        for (auto const c : valuations.entityToClass) {
            STORM_LOG_THROW(c < numClasses, storm::exceptions::InvalidArgumentException, "Invalid valuation class " << c << ".");
            isClassUsed[c] = true;
        }
    }

    // Compile the expressions for each class
    ExpressionCode<Arithmetic> code;
    UnpackedVariables const noUnpackedVariables;
    std::vector<std::vector<CompiledExpression>> compiled(numClasses, std::vector<CompiledExpression>(expressions.size()));
    std::vector<ValueKind> kinds(expressions.size());
    for (uint64_t e = 0; e < expressions.size(); ++e) {
        auto const& expression = expressions[e];
        STORM_LOG_THROW(expression.isInitialized(), storm::exceptions::InvalidArgumentException, "The given expression is not initialized.");
        STORM_LOG_THROW(expression.hasBooleanType() || expression.hasNumericalType(), storm::exceptions::InvalidArgumentException,
                        "The type of expression '" << expression << "' is not supported.");
        kinds[e] = expression.hasBooleanType() ? ValueKind::Bool : (expression.hasIntegerType() ? ValueKind::Int : ValueKind::Real);
    }
    std::vector<uint64_t> bytesPerClass(numClasses, 0);
    for (uint64_t c = 0; c < numClasses; ++c) {
        bytesPerClass[c] = (valuations.classes[c].sizeInBits() + 7) / 8;
        if (!isClassUsed[c]) {
            continue;
        }
        for (uint64_t e = 0; e < expressions.size(); ++e) {
            PackedLayout const layout(valuations.classes[c], expressions[e].getManager());
            compiled[c][e] = ExpressionCompiler<Arithmetic>(code, layout, noUnpackedVariables).compile(expressions[e], kinds[e]);
        }
    }

    // Evaluate
    using Real = typename Arithmetic::Real;
    std::vector<storm::storage::BitVector> boolResults(expressions.size());
    std::vector<std::vector<int64_t>> intResults(expressions.size());
    std::vector<std::vector<Real>> realResults(expressions.size());
    for (uint64_t e = 0; e < expressions.size(); ++e) {
        switch (kinds[e]) {
            case ValueKind::Bool:
                boolResults[e] = storm::storage::BitVector(valuations.numberOfEntities, false);
                break;
            case ValueKind::Int:
                intResults[e].resize(valuations.numberOfEntities);
                break;
            case ValueKind::Real:
                realResults[e].resize(valuations.numberOfEntities);
                break;
        }
    }
    CompiledExpressionEvaluator<Arithmetic> evaluator(code);
    WordBuffer buffer(valuations.bytes, numClasses == 0 ? 0 : *std::max_element(bytesPerClass.begin(), bytesPerClass.end()));
    uint64_t position = 0;
    for (uint64_t entity = 0; entity < valuations.numberOfEntities; ++entity) {
        uint64_t const c = valuations.entityToClass.empty() ? 0 : valuations.entityToClass[entity];
        EvaluationContext<Arithmetic> const context{buffer.load(position, bytesPerClass[c]), nullptr};
        position += bytesPerClass[c];
        for (uint64_t e = 0; e < expressions.size(); ++e) {
            switch (kinds[e]) {
                case ValueKind::Bool:
                    if (evaluator.evaluateBool(compiled[c][e], context)) {
                        boolResults[e].set(entity);
                    }
                    break;
                case ValueKind::Int:
                    intResults[e][entity] = evaluator.evaluateInt(compiled[c][e], context);
                    break;
                case ValueKind::Real:
                    realResults[e][entity] = evaluator.evaluateReal(compiled[c][e], context);
                    break;
            }
        }
    }

    std::vector<storm::umb::GenericVector> results(expressions.size());
    for (uint64_t e = 0; e < expressions.size(); ++e) {
        switch (kinds[e]) {
            case ValueKind::Bool:
                results[e].template set<bool>(std::move(boolResults[e]));
                break;
            case ValueKind::Int:
                results[e].template set<int64_t>(std::move(intResults[e]));
                break;
            case ValueKind::Real:
                results[e].template set<Real>(std::move(realResults[e]));
                break;
        }
    }
    return results;
}

std::vector<storm::umb::GenericVector> evaluateExpressions(RawValuations const& valuations, std::vector<storm::expressions::Expression> const& expressions,
                                                           ExpressionArithmetic arithmetic) {
    if (arithmetic == ExpressionArithmetic::Exact) {
        return evaluateExpressions<ExactArithmetic>(valuations, expressions);
    }
    return evaluateExpressions<DefaultArithmetic>(valuations, expressions);
}

}  // namespace detail

std::vector<storm::umb::GenericVector> evaluateExpressions(ValuationsStorage const& valuations, std::vector<storm::expressions::Expression> const& expressions,
                                                           ExpressionArithmetic arithmetic) {
    detail::RawValuations raw{valuations.size(), {}, valuations.getRawValuations(), valuations.getEntityToClassMapping()};
    for (uint64_t c = 0; c < valuations.numClasses(); ++c) {
        raw.classes.push_back(valuations.getClassDescription(c));
    }
    return detail::evaluateExpressions(raw, expressions, arithmetic);
}

storm::umb::GenericVector evaluateExpression(ValuationsStorage const& valuations, storm::expressions::Expression const& expression,
                                             ExpressionArithmetic arithmetic) {
    return std::move(evaluateExpressions(valuations, {expression}, arithmetic).front());
}

}  // namespace storm::storage::sparse

namespace storm::umb {

namespace {
template<typename Entities>
auto const& selectEntity(Entities const& entities, EntityKind entityKind) {
    switch (entityKind) {
        case EntityKind::States:
            return entities.states;
        case EntityKind::Choices:
            return entities.choices;
        case EntityKind::Branches:
            return entities.branches;
        case EntityKind::Observations:
            return entities.observations;
        case EntityKind::Players:
            return entities.players;
    }
    STORM_LOG_THROW(false, storm::exceptions::UnexpectedException, "Unexpected kind of entity.");
}

uint64_t getNumberOfEntities(UmbModel const& model, EntityKind entityKind) {
    auto const& ts = model.index.transitionSystem;
    switch (entityKind) {
        case EntityKind::States:
            return ts.numStates;
        case EntityKind::Choices:
            return ts.numChoices;
        case EntityKind::Branches:
            return ts.numBranches;
        case EntityKind::Observations:
            return ts.numObservations;
        case EntityKind::Players:
            return ts.numPlayers;
    }
    STORM_LOG_THROW(false, storm::exceptions::UnexpectedException, "Unexpected kind of entity.");
}

storm::storage::sparse::ValuationDescription const& getDescription(UmbModel const& model, EntityKind entityKind) {
    STORM_LOG_THROW(model.index.valuations.has_value() && selectEntity(*model.index.valuations, entityKind).has_value(),
                    storm::exceptions::InvalidArgumentException, "The UMB model has no valuations for the requested kind of entity.");
    return *selectEntity(*model.index.valuations, entityKind);
}
}  // namespace

std::shared_ptr<storm::expressions::ExpressionManager> createExpressionManagerForValuations(UmbModel const& model, EntityKind entityKind) {
    using Variable = storm::storage::sparse::ValuationClassDescription::Variable;
    auto manager = std::make_shared<storm::expressions::ExpressionManager>();
    for (auto const& classDescription : getDescription(model, entityKind).classes) {
        for (auto const& entry : classDescription.variables) {
            if (!std::holds_alternative<Variable>(entry)) {
                continue;
            }
            auto const& variable = std::get<Variable>(entry);
            switch (static_cast<Type>(variable.type.type)) {
                case Type::Bool:
                    manager->declareOrGetVariable(variable.name, manager->getBooleanType());
                    break;
                case Type::Int:
                case Type::Uint:
                    manager->declareOrGetVariable(variable.name, manager->getIntegerType());
                    break;
                case Type::Double:
                case Type::Rational:
                    manager->declareOrGetVariable(variable.name, manager->getRationalType());
                    break;
                case Type::String:
                    manager->declareOrGetVariable(variable.name, manager->getStringType());
                    break;
                default:
                    break;
            }
        }
    }
    return manager;
}

std::vector<GenericVector> evaluateExpressions(UmbModel const& model, EntityKind entityKind, std::vector<storm::expressions::Expression> const& expressions,
                                               storm::storage::sparse::ExpressionArithmetic arithmetic) {
    auto const& description = getDescription(model, entityKind);
    auto const& data = selectEntity(model.valuations, entityKind);
    uint64_t const numEntities = getNumberOfEntities(model, entityKind);
    STORM_LOG_THROW(data.has_value() && (data->valuations.has_value() || numEntities == 0), storm::exceptions::WrongFormatException,
                    "Valuations are mentioned in the index of the UMB model, but there is no data.");
    storm::storage::sparse::detail::RawValuations raw{numEntities, description.classes, {}, {}};
    if (data->valuations) {
        raw.bytes = *data->valuations;
    }
    if (data->valuationToClass && description.classes.size() > 1) {
        raw.entityToClass = *data->valuationToClass;
    }
    // Check the size as the data might originate from a file.
    uint64_t expectedBytes = 0;
    if (raw.entityToClass.empty()) {
        STORM_LOG_THROW(description.classes.size() == 1, storm::exceptions::WrongFormatException, "The valuation classes of the entities are not given.");
        expectedBytes = numEntities * ((description.classes.front().sizeInBits() + 7) / 8);
    } else {
        for (auto const c : raw.entityToClass) {
            STORM_LOG_THROW(c < description.classes.size(), storm::exceptions::WrongFormatException, "Invalid valuation class " << c << ".");
            expectedBytes += (description.classes[c].sizeInBits() + 7) / 8;
        }
    }
    STORM_LOG_THROW(expectedBytes == raw.bytes.size(), storm::exceptions::WrongFormatException,
                    "Expected " << expectedBytes << " bytes of valuation data but got " << raw.bytes.size() << ".");
    return storm::storage::sparse::detail::evaluateExpressions(raw, expressions, arithmetic);
}

GenericVector evaluateExpression(UmbModel const& model, EntityKind entityKind, storm::expressions::Expression const& expression,
                                 storm::storage::sparse::ExpressionArithmetic arithmetic) {
    return std::move(evaluateExpressions(model, entityKind, {expression}, arithmetic).front());
}

}  // namespace storm::umb
