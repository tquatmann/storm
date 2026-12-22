#include "storm/builder/sparsemodel/CompiledModel.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/expressions/BinaryBooleanFunctionExpression.h"
#include "storm/expressions/BinaryNumericalFunctionExpression.h"
#include "storm/expressions/BinaryRelationExpression.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/expressions/IntegerLiteralExpression.h"
#include "storm/expressions/UnaryBooleanFunctionExpression.h"
#include "storm/expressions/VariableExpression.h"
#include "storm/solver/SmtSolver.h"
#include "storm/utility/constants.h"
#include "storm/utility/macros.h"
#include "storm/utility/solver.h"

namespace storm::builder::sparsemodel {

template<typename Arithmetic>
CompiledModel<Arithmetic>::CompiledModel(NumberDomain numberDomain) : numberDomain(numberDomain) {
    STORM_LOG_ASSERT(numberDomain != NumberDomain::RationalFunctions || Arithmetic::IsExact, "Rational functions require exact arithmetic.");
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::setOptions(storm::builder::BuilderOptions const& options) {
    addOutOfBoundsState = options.isAddOutOfBoundsStateSet();
    explorationChecks = options.isExplorationChecksSet();
    applyMaximalProgress = kind == ModelKind::Ma && options.isApplyMaximalProgressAssumptionSet();
    buildChoiceLabels = options.isBuildChoiceLabelsSet();
    buildChoiceOrigins = options.isBuildChoiceOriginsSet();
    buildStateValuations = options.isBuildStateValuationsSet();
    buildObservationValuations = kind == ModelKind::Pomdp && options.isBuildObservationValuationsSet();
    addOverlappingGuardsLabel = options.isAddOverlappingGuardLabelSet();
    if constexpr (Arithmetic::IsExact) {
        stochasticTolerance = storm::utility::zero<Real>();
    } else {
        stochasticTolerance = options.getStochasticTolerance();
    }
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::setLayout(StateLayout&& stateLayout) {
    layout = std::make_unique<StateLayout>(std::move(stateLayout));
    compiler = std::make_unique<ExpressionCompiler<Arithmetic>>(expressionCode, *layout, transientVariables);
}

template<typename Arithmetic>
CompiledExpression CompiledModel<Arithmetic>::compileExpression(storm::expressions::Expression const& expression, std::optional<ValueKind> kind) {
    if (parametricExpressions) {
        STORM_LOG_THROW(
            !parametricExpressions->dependsOnParameters(expression), storm::exceptions::InvalidArgumentException,
            "The expression '" << expression
                               << "' depends on an undefined constant. Undefined constants are only admitted in probabilities, rates, and rewards.");
    }
    return compiler->compile(expression, kind);
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::setParameters(std::set<storm::expressions::Variable> const& parameters) {
    STORM_LOG_ASSERT(numberDomain == NumberDomain::RationalFunctions, "Parameters are only supported for rational functions.");
    parametricExpressions = std::make_unique<ParametricExpressions>(parameters);
}

template<typename Arithmetic>
CompiledNumber CompiledModel<Arithmetic>::compileNumber(storm::expressions::Expression const& expression) {
    if constexpr (Arithmetic::IsExact) {
        if (parametricExpressions && parametricExpressions->dependsOnParameters(expression)) {
            return {CompiledExpression(), parametricExpressions->add(expression, *compiler)};
        }
    }
    return {compileExpression(expression, ValueKind::Real)};
}

template<typename Arithmetic>
CompiledNumber CompiledModel<Arithmetic>::compileInterval(storm::expressions::Expression const& lower, storm::expressions::Expression const& upper) {
    STORM_LOG_ASSERT(numberDomain == NumberDomain::Intervals, "Unexpected interval.");
    upperBounds.push_back(compileExpression(upper, ValueKind::Real));
    return {compileExpression(lower, ValueKind::Real), static_cast<uint32_t>(upperBounds.size() - 1)};
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::compileTransientValue(storm::expressions::Expression const& expression, uint64_t slot, CompiledAssignment& assignment) {
    if (isParametricTransientVariable(slot)) {
        CompiledNumber const number = compileNumber(expression);
        assignment.value = number.value;
        assignment.source = number.extension;
    } else {
        assignment.value = compileExpression(expression, transientVariables.getKind(slot));
    }
}

template<typename Arithmetic>
typename Arithmetic::Value CompiledModel<Arithmetic>::evaluateConstantExpression(storm::expressions::Expression const& expression, ValueKind kind,
                                                                                 std::string const& description) const {
    ExpressionCode<Arithmetic> temporaryCode;
    ExpressionCompiler<Arithmetic> temporaryCompiler(temporaryCode, *layout, transientVariables);
    CompiledExpression const compiled = temporaryCompiler.compile(expression, kind);
    STORM_LOG_THROW(compiled.isConstant, storm::exceptions::WrongFormatException, "The " << description << " is not constant.");
    return temporaryCompiler.constantValue(compiled);
}

template<typename Arithmetic>
std::optional<int64_t> CompiledModel<Arithmetic>::getIntegralConstant(storm::expressions::Expression const& expression) const {
    auto const& base = expression.getBaseExpression();
    if (base.isIntegerLiteralExpression()) {
        return base.asIntegerLiteralExpression().getValue();
    }
    if (expression.containsVariables()) {
        return std::nullopt;
    }
    // Do not use the evaluation methods of storm::expressions::Expression as they consider the division of two integers as an integer division.
    try {
        ExpressionCode<Arithmetic> temporaryCode;
        ExpressionCompiler<Arithmetic> temporaryCompiler(temporaryCode, *layout, transientVariables);
        CompiledExpression const compiled = temporaryCompiler.compile(expression);
        if (!compiled.isConstant) {
            return std::nullopt;
        }
        auto const value = temporaryCompiler.constantValue(compiled);
        if constexpr (!Arithmetic::IsExact) {
            if (compiled.kind == ValueKind::Real) {
                constexpr double MaxExactInteger = 9007199254740992.0;  // 2^53
                double const d = Arithmetic::toReal(value);
                return std::nearbyint(d) == d && std::abs(d) <= MaxExactInteger ? std::optional<int64_t>(static_cast<int64_t>(d)) : std::nullopt;
            }
        } else if (!Arithmetic::fitsInt64(value)) {
            return std::nullopt;
        }
        return Arithmetic::toInt(value);
    } catch (storm::exceptions::BaseException const&) {
        return std::nullopt;  // Errors are reported properly if the expression is evaluated.
    }
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::detectAssignmentShape(storm::expressions::Expression const& expression, CompiledAssignment& assignment) const {
    if (auto const constant = getIntegralConstant(expression)) {
        assignment.constant = *constant;
        assignment.shape = CompiledAssignment::Shape::Constant;
        return;
    }
    auto const& base = expression.getBaseExpression();
    if (!base.isBinaryNumericalFunctionExpression()) {
        return;
    }
    auto const& binary = base.asBinaryNumericalFunctionExpression();
    using OT = storm::expressions::BinaryNumericalFunctionExpression::OperatorType;
    bool const plus = binary.getOperatorType() == OT::Plus;
    if (!plus && binary.getOperatorType() != OT::Minus) {
        return;
    }
    storm::expressions::Expression first(binary.getFirstOperand()), second(binary.getSecondOperand());
    if (plus && !first.isVariable()) {
        std::swap(first, second);  // c + x
    }
    if (!first.isVariable()) {
        return;
    }
    auto const source = layout->getVariableIndex(first.getBaseExpression().asVariableExpression().getVariable());
    if (!source || layout->getVariable(*source).encoding != PackedVariable::Encoding::UnsignedInt) {
        return;
    }
    auto const constant = getIntegralConstant(second);
    if (!constant || (!plus && *constant == std::numeric_limits<int64_t>::min())) {
        return;
    }
    assignment.source = static_cast<uint32_t>(*source);
    assignment.constant = plus ? *constant : -*constant;
    assignment.shape = CompiledAssignment::Shape::VarPlusConst;
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::beginDestination(uint64_t targetLocation, CompiledNumber const& probability) {
    CompiledDestination destination;
    destination.targetLocation = static_cast<uint32_t>(targetLocation);
    destination.probability = probability;
    destination.levelsBegin = static_cast<uint32_t>(levels.size());
    destination.levelsEnd = destination.levelsBegin;
    destination.hasTransientAssignments = false;
    destination.hasMultipleLevels = false;
    destinations.push_back(destination);
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::addAssignment(storm::expressions::Variable const& variable, storm::expressions::Expression const& expression, int64_t level) {
    CompiledAssignment assignment;
    if (auto index = layout->getVariableIndex(variable)) {
        assignment.target = CompiledAssignment::Target::StateVariable;
        assignment.index = static_cast<uint32_t>(*index);
        assignment.value =
            compileExpression(expression, layout->getVariable(*index).encoding == PackedVariable::Encoding::Bool ? ValueKind::Bool : ValueKind::Int);
        detectAssignmentShape(expression, assignment);
    } else if (auto slot = transientVariables.getSlot(variable)) {
        assignment.target = CompiledAssignment::Target::TransientVariable;
        assignment.index = static_cast<uint32_t>(*slot);
        compileTransientValue(expression, *slot, assignment);
        destinations.back().hasTransientAssignments = true;
    } else {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException, "Assignment to unknown variable '" << variable.getName() << "'.");
    }
    appendAssignment(assignment, level);
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::appendAssignment(CompiledAssignment const& assignment, int64_t level) {
    auto const position = static_cast<uint32_t>(assignments.size());
    if (levels.size() == destinations.back().levelsBegin || levels.back().level != level) {
        levels.push_back(AssignmentLevel{level, position, position});
    }
    assignments.push_back(assignment);
    levels.back().end = position + 1;
}

template<typename Arithmetic>
CompiledAssignment CompiledModel<Arithmetic>::compileArrayAssignment(std::string const& arrayName, std::vector<storm::expressions::Expression> const& indices,
                                                                     std::vector<uint64_t> const& sizes,
                                                                     std::vector<std::optional<storm::expressions::Variable>> const& elements,
                                                                     storm::expressions::Expression const& expression) {
    STORM_LOG_ASSERT(indices.size() == sizes.size(), "Unexpected number of array indices.");
    CompiledArrayAccess access;
    access.arrayName = arrayName;
    uint64_t stride = 1;
    for (uint64_t i = indices.size(); i > 0; --i) {
        access.indices.push_back({compileExpression(indices[i - 1], ValueKind::Int), static_cast<int64_t>(sizes[i - 1]), stride});
        stride *= sizes[i - 1];
    }
    STORM_LOG_ASSERT(stride == elements.size(), "Unexpected number of array elements.");
    std::optional<ValueKind> kind;
    std::optional<uint64_t> transientSlot;
    access.isTransient = false;
    for (auto const& element : elements) {
        if (!element) {
            access.elements.push_back(CompiledArrayAccess::NoElement);
        } else if (auto index = layout->getVariableIndex(*element)) {
            access.elements.push_back(static_cast<uint32_t>(*index));
            kind = layout->getVariable(*index).encoding == PackedVariable::Encoding::Bool ? ValueKind::Bool : ValueKind::Int;
        } else {
            auto slot = transientVariables.getSlot(*element);
            STORM_LOG_THROW(slot.has_value(), storm::exceptions::WrongFormatException, "Assignment to unknown array element '" << element->getName() << "'.");
            access.elements.push_back(static_cast<uint32_t>(*slot));
            transientSlot = slot;
            access.isTransient = true;
        }
    }
    CompiledAssignment assignment;
    assignment.target = CompiledAssignment::Target::ArrayElement;
    assignment.index = static_cast<uint32_t>(arrayAccesses.size());
    if (transientSlot) {
        compileTransientValue(expression, *transientSlot, assignment);
    } else {
        assignment.value = compileExpression(expression, kind);
    }
    arrayAccesses.push_back(std::move(access));
    return assignment;
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::addArrayAssignment(std::string const& arrayName, std::vector<storm::expressions::Expression> const& indices,
                                                   std::vector<uint64_t> const& sizes, std::vector<std::optional<storm::expressions::Variable>> const& elements,
                                                   storm::expressions::Expression const& expression, int64_t level) {
    appendAssignment(compileArrayAssignment(arrayName, indices, sizes, elements, expression), level);
    destinations.back().hasTransientAssignments |= arrayAccesses.back().isTransient;
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::endDestination() {
    auto& destination = destinations.back();
    destination.levelsEnd = static_cast<uint32_t>(levels.size());
    destination.hasMultipleLevels = destination.levelsEnd - destination.levelsBegin > 1;
    hasMultipleLevels |= destination.hasMultipleLevels;
}

template<typename Arithmetic>
bool CompiledModel<Arithmetic>::collectEqualityConjuncts(storm::expressions::Expression const& expression,
                                                         std::vector<std::pair<uint64_t, int64_t>>& result) const {
    auto const& base = expression.getBaseExpression();
    uint64_t const sizeBefore = result.size();
    if (base.isBinaryBooleanFunctionExpression() &&
        base.asBinaryBooleanFunctionExpression().getOperatorType() == storm::expressions::BinaryBooleanFunctionExpression::OperatorType::And) {
        auto const& conjunction = base.asBinaryBooleanFunctionExpression();
        bool const first = collectEqualityConjuncts(storm::expressions::Expression(conjunction.getFirstOperand()), result);
        bool const second = collectEqualityConjuncts(storm::expressions::Expression(conjunction.getSecondOperand()), result);
        return first && second;
    } else if (base.isBooleanLiteralExpression() && expression.evaluateAsBool()) {
        return true;
    } else if (base.isBinaryRelationExpression() && base.asBinaryRelationExpression().getRelationType() == storm::expressions::RelationType::Equal) {
        auto const& relation = base.asBinaryRelationExpression();
        storm::expressions::Expression first(relation.getFirstOperand()), second(relation.getSecondOperand());
        if (!first.isVariable()) {
            std::swap(first, second);
        }
        if (first.isVariable()) {
            if (auto index = layout->getVariableIndex(first.getBaseExpression().asVariableExpression().getVariable())) {
                if (auto value = getIntegralConstant(second)) {
                    result.emplace_back(*index, *value);
                }
            }
        }
    } else if (base.isVariableExpression() && expression.hasBooleanType()) {
        if (auto index = layout->getVariableIndex(base.asVariableExpression().getVariable())) {
            result.emplace_back(*index, 1);
        }
    } else if (base.isUnaryBooleanFunctionExpression()) {
        storm::expressions::Expression operand(base.asUnaryBooleanFunctionExpression().getOperand());
        if (operand.isVariable()) {
            if (auto index = layout->getVariableIndex(operand.getBaseExpression().asVariableExpression().getVariable())) {
                result.emplace_back(*index, 0);
            }
        }
    }
    return result.size() == sizeBefore + 1;
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::createPrefilter(CompiledEdge& edge, storm::expressions::Expression const& guard) {
    std::vector<std::pair<uint64_t, int64_t>> conjuncts;
    bool exact = collectEqualityConjuncts(guard, conjuncts);
    std::map<uint32_t, std::pair<uint64_t, uint64_t>> tests;  // word -> (mask, value)
    bool unsatisfiable = false;
    for (auto const& [index, value] : conjuncts) {
        auto const& pv = layout->getVariable(index);
        if (pv.straddles) {
            exact = false;
            continue;
        }
        if (value < pv.lower || value > pv.upper) {
            unsatisfiable = true;
            break;
        }
        uint64_t const raw = static_cast<uint64_t>(value) - static_cast<uint64_t>(pv.lower);
        uint64_t const mask = pv.mask << pv.shift;
        auto& [testMask, testValue] = tests[pv.word];
        if ((testMask & mask) != 0 && (testValue & mask) != (raw << pv.shift)) {
            unsatisfiable = true;  // conflicting equalities for the same variable
            break;
        }
        testMask |= mask;
        testValue |= raw << pv.shift;
    }
    if (unsatisfiable) {
        // A test that never passes
        edge.numPrefilterWords = 1;
        edge.prefilterWord[0] = 0;
        edge.prefilterMask[0] = 0;
        edge.prefilterValue[0] = 1;
        edge.guardIsPrefilter = true;
    } else {
        if (tests.size() > edge.prefilterWord.size()) {
            exact = false;
        }
        for (auto const& [word, test] : tests) {
            if (edge.numPrefilterWords == edge.prefilterWord.size()) {
                break;
            }
            edge.prefilterWord[edge.numPrefilterWords] = word;
            edge.prefilterMask[edge.numPrefilterWords] = test.first;
            edge.prefilterValue[edge.numPrefilterWords] = test.second;
            ++edge.numPrefilterWords;
        }
        edge.guardIsPrefilter = exact;
    }
    numberOfPrefilteredEdges += edge.numPrefilterWords > 0 ? 1 : 0;
    numberOfPrefilterOnlyEdges += edge.guardIsPrefilter ? 1 : 0;
}

template<typename Arithmetic>
uint32_t CompiledModel<Arithmetic>::addEdge(CompiledEdge&& edge, storm::expressions::Expression const& guard, uint64_t sourceLocation) {
    edge.destinationsEnd = static_cast<uint32_t>(destinations.size());
    STORM_LOG_THROW(edge.destinationsBegin != edge.destinationsEnd, storm::exceptions::WrongFormatException, "Edge without destinations.");
    edge.guard = compileExpression(guard, ValueKind::Bool);
    createPrefilter(edge, guard);
    std::set<uint32_t> written;
    for (uint32_t d = edge.destinationsBegin; d < edge.destinationsEnd; ++d) {
        for (uint32_t l = destinations[d].levelsBegin; l < destinations[d].levelsEnd; ++l) {
            for (uint32_t a = levels[l].begin; a < levels[l].end; ++a) {
                if (assignments[a].target == CompiledAssignment::Target::StateVariable) {
                    written.insert(assignments[a].index);
                } else if (assignments[a].target == CompiledAssignment::Target::ArrayElement && !arrayAccesses[assignments[a].index].isTransient) {
                    for (auto const element : arrayAccesses[assignments[a].index].elements) {
                        if (element != CompiledArrayAccess::NoElement) {
                            written.insert(element);
                        }
                    }
                }
            }
        }
    }
    edge.writtenStateVariables.assign(written.begin(), written.end());
    uint32_t const index = static_cast<uint32_t>(edges.size());
    edges.push_back(std::move(edge));
    guards.push_back(guard);
    sourceLocations.push_back(static_cast<uint32_t>(sourceLocation));
    return index;
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::createDispatch(ActionEdges& ae) {
    constexpr uint64_t MinEdges = 4;
    constexpr uint64_t MaxBuckets = 4096;
    uint64_t const numLocations = ae.locationOffsets.size() - 1;
    for (uint64_t location = 0; location < numLocations; ++location) {
        auto [begin, end] = ae.edgesAt(location);
        uint64_t const numEdges = end - begin;
        if (numEdges < MinEdges) {
            continue;
        }
        // For each edge: the value that the candidate variables must have
        std::vector<std::vector<std::pair<uint64_t, int64_t>>> conjuncts(numEdges);
        std::map<uint64_t, uint64_t> count;  // variable -> #edges with an equality conjunct
        for (uint64_t k = 0; k < numEdges; ++k) {
            collectEqualityConjuncts(guards[begin[k]], conjuncts[k]);
            std::set<uint64_t> vars;
            for (auto const& [var, value] : conjuncts[k]) {
                vars.insert(var);
            }
            for (auto v : vars) {
                ++count[v];
            }
        }
        std::optional<uint64_t> best;
        for (auto const& [var, c] : count) {
            auto const& pv = layout->getVariable(var);
            // Unsigned arithmetic as the difference might exceed the range of int64_t
            if (static_cast<uint64_t>(pv.upper) - static_cast<uint64_t>(pv.lower) >= MaxBuckets) {
                continue;
            }
            if (!best || c > count[*best]) {
                best = var;
            }
        }
        if (!best || count[*best] * 2 < numEdges) {
            continue;
        }
        auto const& pv = layout->getVariable(*best);
        uint64_t const numBuckets = static_cast<uint64_t>(pv.upper - pv.lower + 1);
        // value required by each edge (or none)
        std::vector<std::optional<int64_t>> required(numEdges);
        std::vector<bool> unsatisfiable(numEdges, false);
        for (uint64_t k = 0; k < numEdges; ++k) {
            for (auto const& [var, value] : conjuncts[k]) {
                if (var == *best) {
                    if (required[k] && *required[k] != value) {
                        unsatisfiable[k] = true;
                    }
                    required[k] = value;
                }
            }
        }
        uint64_t total = 0;
        for (uint64_t k = 0; k < numEdges; ++k) {
            total += required[k] ? 1 : numBuckets;
        }
        if (total > 8 * numEdges + numBuckets) {
            continue;  // too much duplication
        }
        EdgeDispatch dispatch;
        dispatch.variable = pv;
        dispatch.bucketOffsets.reserve(numBuckets + 1);
        for (uint64_t b = 0; b < numBuckets; ++b) {
            dispatch.bucketOffsets.push_back(static_cast<uint32_t>(dispatch.edges.size()));
            int64_t const value = pv.lower + static_cast<int64_t>(b);
            for (uint64_t k = 0; k < numEdges; ++k) {
                if (!unsatisfiable[k] && (!required[k] || *required[k] == value)) {
                    dispatch.edges.push_back(begin[k]);
                }
            }
        }
        dispatch.bucketOffsets.push_back(static_cast<uint32_t>(dispatch.edges.size()));
        if (ae.dispatchOfLocation.empty()) {
            ae.dispatchOfLocation.assign(numLocations, -1);
        }
        ae.dispatchOfLocation[location] = static_cast<int32_t>(ae.dispatches.size());
        ae.dispatches.push_back(std::move(dispatch));
        ++numberOfDispatchedLocations;
    }
}

template<typename Arithmetic>
std::optional<uint32_t> CompiledModel<Arithmetic>::addActionEdges(uint64_t automaton, uint64_t numberOfLocations, std::vector<uint32_t> const& edgeIndices) {
    if (edgeIndices.empty()) {
        return std::nullopt;
    }
    ActionEdges ae;
    ae.automaton = static_cast<uint32_t>(automaton);
    std::vector<std::vector<uint32_t>> byLocation(numberOfLocations);
    for (auto const edge : edgeIndices) {
        byLocation[sourceLocations[edge]].push_back(edge);
    }
    ae.locationOffsets.push_back(0);
    for (auto const& list : byLocation) {
        ae.edges.insert(ae.edges.end(), list.begin(), list.end());
        ae.locationOffsets.push_back(static_cast<uint32_t>(ae.edges.size()));
    }
    createDispatch(ae);
    actionEdges.push_back(std::move(ae));
    return static_cast<uint32_t>(actionEdges.size() - 1);
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::addSyncVector(uint64_t outputAction, std::vector<uint32_t>&& participants, uint64_t player) {
    STORM_LOG_ASSERT(!participants.empty(), "Synchronization without participants.");
    SyncVector sv;
    sv.outputAction = outputAction;
    sv.participants = std::move(participants);
    sv.player = player;
    // Check whether two participants may write the same variable.
    std::set<uint32_t> writtenByPrevious;
    for (auto p : sv.participants) {
        std::set<uint32_t> written;
        for (auto e : actionEdges[p].edges) {
            written.insert(edges[e].writtenStateVariables.begin(), edges[e].writtenStateVariables.end());
        }
        for (auto v : written) {
            sv.mayHaveWriteConflicts |= !writtenByPrevious.insert(v).second;
        }
    }
    syncVectors.push_back(std::move(sv));
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::createSyncVectorCandidates() {
    // For each sync vector, choose a pivot participant (the one that is enabled at the fewest locations) and register the vector as candidate.
    std::vector<std::vector<std::vector<uint32_t>>> candidates(automata.size());
    for (uint64_t i = 0; i < automata.size(); ++i) {
        candidates[i].resize(automata[i].locationTransientOffsets.size() - 1);
    }
    for (uint32_t v = 0; v < syncVectors.size(); ++v) {
        uint32_t pivot = syncVectors[v].participants.front();
        uint64_t bestCount = std::numeric_limits<uint64_t>::max();
        for (auto p : syncVectors[v].participants) {
            auto const& ae = actionEdges[p];
            uint64_t count = 0;
            for (uint64_t l = 0; l + 1 < ae.locationOffsets.size(); ++l) {
                count += ae.hasEdgesAt(l) ? 1 : 0;
            }
            if (count < bestCount) {
                bestCount = count;
                pivot = p;
            }
        }
        auto const& ae = actionEdges[pivot];
        for (uint64_t l = 0; l + 1 < ae.locationOffsets.size(); ++l) {
            if (ae.hasEdgesAt(l)) {
                candidates[ae.automaton][l].push_back(v);
            }
        }
    }
    for (uint64_t i = 0; i < automata.size(); ++i) {
        auto& ca = automata[i];
        ca.candidateSyncVectorOffsets.push_back(0);
        for (auto const& list : candidates[i]) {
            ca.candidateSyncVectors.insert(ca.candidateSyncVectors.end(), list.begin(), list.end());
            ca.candidateSyncVectorOffsets.push_back(static_cast<uint32_t>(ca.candidateSyncVectors.size()));
        }
    }
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::addRewardModel(CompiledRewardModel&& rewardModel) {
    hasStateRewards |= rewardModel.hasStateRewards();
    hasActionRewards |= rewardModel.hasActionRewards();
    rewardModels.push_back(std::move(rewardModel));
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::compileLabels(std::vector<std::pair<std::string, storm::expressions::Expression>>&& labelExpressions) {
    std::stable_sort(labelExpressions.begin(), labelExpressions.end(), [](auto const& a, auto const& b) { return a.first < b.first; });
    labelExpressions.erase(std::unique(labelExpressions.begin(), labelExpressions.end(), [](auto const& a, auto const& b) { return a.first == b.first; }),
                           labelExpressions.end());
    for (auto const& [name, expression] : labelExpressions) {
        labels.emplace_back(name, compileExpression(expression, ValueKind::Bool));
    }
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::finalize() {
    needsLocationTransientsForState = hasLocationTransientAssignments && (hasStateRewards || !labels.empty() || !terminalStates.empty());
    guards.clear();
    sourceLocations.clear();
}

template<typename Arithmetic>
bool CompiledModel<Arithmetic>::isSpecialLabel(std::string const& label) {
    return label == "init" || label == "deadlock" || label == "unexplored" || label == "overlap_guards" || label == "out_of_bounds";
}

template<typename Arithmetic>
storm::expressions::SimpleValuation CompiledModel<Arithmetic>::toValuation(uint64_t const* state) const {
    storm::expressions::SimpleValuation result(getManager().getSharedPointer());
    for (uint64_t i = 0; i < layout->getVariables().size(); ++i) {
        auto const& pv = layout->getVariable(i);
        if (layout->getOutOfBoundsVariableIndex() == i) {
            continue;
        }
        if (pv.encoding == PackedVariable::Encoding::Bool) {
            result.setBooleanValue(pv.variable, pv.read(state) != 0);
        } else {
            result.setIntegerValue(pv.variable, pv.read(state));
        }
    }
    return result;
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::enumerateInitialStates(std::function<void(uint64_t const*)> const& callback) const {
    std::vector<uint64_t> state(layout->getNumberOfWords() + 1, 0);

    // Set the given values and collect the free variables
    std::vector<uint64_t> freeVariables;  // layout indices
    bool needsSmt = false;
    uint64_t numCandidates = 1;
    for (auto const& [layoutIndex, value] : initialVariables) {
        auto const& pv = layout->getVariable(layoutIndex);
        if (value) {
            STORM_LOG_THROW(pv.inBounds(*value), storm::exceptions::WrongFormatException,
                            "The initial value " << *value << " of variable '" << pv.name() << "' is out of bounds.");
            pv.write(state.data(), *value);
        } else {
            freeVariables.push_back(layoutIndex);
            uint64_t const domainSize = static_cast<uint64_t>(pv.upper) - static_cast<uint64_t>(pv.lower) + 1;
            // If there is no restriction, there is no way around enumerating all candidates.
            if (!layout->hasDeclaredBounds(layoutIndex) || domainSize == 0 ||
                (initialStatesRestriction.isInitialized() && numCandidates > (uint64_t(1) << 26) / domainSize)) {
                needsSmt = true;
            } else {
                numCandidates *= domainSize;
            }
        }
    }

    // Enumerate the combinations of initial locations
    auto forEachLocationCombination = [&](uint64_t* s) {
        std::vector<uint64_t> counters(initialLocations.size(), 0);
        while (true) {
            for (uint64_t i = 0; i < initialLocations.size(); ++i) {
                layout->getVariable(layout->getLocationVariableIndex(i)).write(s, static_cast<int64_t>(initialLocations[i][counters[i]]));
            }
            callback(s);
            uint64_t i = 0;
            for (; i < counters.size(); ++i) {
                if (++counters[i] < initialLocations[i].size()) {
                    break;
                }
                counters[i] = 0;
            }
            if (i == counters.size()) {
                return;
            }
        }
    };

    if (needsSmt) {
        STORM_LOG_INFO("Enumerating initial states using SMT solving.");
        std::unique_ptr<storm::solver::SmtSolver> solver = storm::utility::solver::getSmtSolver(getManager());
        for (auto const& expression : getInitialStateConstraints()) {
            solver->add(expression);
        }
        while (solver->check() == storm::solver::SmtSolver::CheckResult::Sat) {
            auto model = solver->getModel();
            storm::expressions::Expression blocking;
            for (auto const layoutIndex : freeVariables) {
                auto const& pv = layout->getVariable(layoutIndex);
                int64_t value;
                storm::expressions::Expression localBlocking;
                if (pv.encoding == PackedVariable::Encoding::Bool) {
                    bool b = model->getBooleanValue(pv.variable);
                    value = b ? 1 : 0;
                    localBlocking = b ? !pv.variable.getExpression() : pv.variable.getExpression();
                } else {
                    value = model->getIntegerValue(pv.variable);
                    localBlocking = pv.variable != getManager().integer(value);
                }
                STORM_LOG_THROW(pv.inBounds(value), storm::exceptions::WrongFormatException,
                                "The initial value " << value << " of variable '" << pv.name() << "' is out of bounds.");
                pv.write(state.data(), value);
                blocking = blocking.isInitialized() ? (blocking || localBlocking) : localBlocking;
            }
            forEachLocationCombination(state.data());
            if (!blocking.isInitialized()) {
                break;
            }
            solver->add(blocking);
        }
        return;
    }

    ExpressionCode<Arithmetic> restrictionCode;
    std::optional<CompiledExpression> compiledRestriction;
    if (initialStatesRestriction.isInitialized()) {
        compiledRestriction = ExpressionCompiler<Arithmetic>(restrictionCode, *layout, transientVariables).compile(initialStatesRestriction, ValueKind::Bool);
    }
    CompiledExpressionEvaluator<Arithmetic> evaluator(restrictionCode);
    EvaluationContext<Arithmetic> const context{state.data(), transientDefaults.data()};
    std::vector<int64_t> values;
    for (auto const layoutIndex : freeVariables) {
        values.push_back(layout->getVariable(layoutIndex).lower);
    }
    while (true) {
        for (uint64_t k = 0; k < freeVariables.size(); ++k) {
            layout->getVariable(freeVariables[k]).write(state.data(), values[k]);
        }
        if (!compiledRestriction || evaluator.evaluateBool(*compiledRestriction, context)) {
            forEachLocationCombination(state.data());
        }
        uint64_t k = 0;
        for (; k < freeVariables.size(); ++k) {
            auto const& pv = layout->getVariable(freeVariables[k]);
            if (values[k] < pv.upper) {
                ++values[k];
                break;
            }
            values[k] = pv.lower;
        }
        if (k == freeVariables.size()) {
            break;
        }
    }
}

template class CompiledModel<DefaultArithmetic>;
template class CompiledModel<ExactArithmetic>;

}  // namespace storm::builder::sparsemodel
