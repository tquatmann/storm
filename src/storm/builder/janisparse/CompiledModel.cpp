#include "storm/builder/janisparse/CompiledModel.h"
#include "storm/expressions/VariableExpression.h"
#include "storm/expressions/UnaryBooleanFunctionExpression.h"
#include "storm/expressions/BinaryRelationExpression.h"
#include "storm/expressions/BinaryBooleanFunctionExpression.h"
#include "storm/expressions/BinaryNumericalFunctionExpression.h"

#include <algorithm>
#include <map>
#include <set>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/languages/jani/Automaton.h"
#include "storm/languages/jani/AutomatonComposition.h"
#include "storm/languages/jani/Edge.h"
#include "storm/languages/jani/EdgeDestination.h"
#include "storm/languages/jani/Location.h"
#include "storm/languages/jani/ParallelComposition.h"
#include "storm/languages/jani/traverser/RewardModelInformation.h"
#include "storm/solver/SmtSolver.h"
#include "storm/utility/constants.h"
#include "storm/utility/macros.h"
#include "storm/utility/solver.h"

namespace storm::builder::janisparse {

template<typename Arithmetic>
CompiledModel<Arithmetic>::CompiledModel(storm::jani::Model const& model, storm::builder::BuilderOptions const& options) {
    preprocess(model, options);
    auto const& m = *preprocessedModel;
    switch (m.getModelType()) {
        case storm::jani::ModelType::DTMC:
            kind = ModelKind::Dtmc;
            break;
        case storm::jani::ModelType::CTMC:
            kind = ModelKind::Ctmc;
            break;
        case storm::jani::ModelType::MDP:
            kind = ModelKind::Mdp;
            break;
        case storm::jani::ModelType::MA:
            kind = ModelKind::Ma;
            break;
        default:
            STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "The JANI model type " << m.getModelType() << " is not supported.");
    }
    addOutOfBoundsState = options.isAddOutOfBoundsStateSet();
    explorationChecks = options.isExplorationChecksSet();
    applyMaximalProgress = options.isApplyMaximalProgressAssumptionSet() && kind == ModelKind::Ma;
    buildChoiceLabels = options.isBuildChoiceLabelsSet();
    buildChoiceOrigins = options.isBuildChoiceOriginsSet();
    buildStateValuations = options.isBuildStateValuationsSet();
    addOverlappingGuardsLabel = options.isAddOverlappingGuardLabelSet();
    if constexpr (Arithmetic::IsExact) {
        stochasticTolerance = storm::utility::zero<Real>();
    } else {
        stochasticTolerance = options.getStochasticTolerance();
    }

    layout = std::make_unique<StateLayout>(m, parallelAutomata, options.getReservedBitsForUnboundedVariables(), addOutOfBoundsState);
    createTransientSlots();
    compiler = std::make_unique<ExpressionCompiler<Arithmetic>>(program, *layout, transientSlots);
    compileStructure();
    compileRewardsLabelsAndTerminals(options);
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::preprocess(storm::jani::Model const& model, storm::builder::BuilderOptions const& options) {
    preprocessedModel = std::make_shared<storm::jani::Model>(model.substituteConstantsFunctionsTranscendentals());
    auto& m = *preprocessedModel;
    auto features = m.getModelFeatures();
    features.remove(storm::jani::ModelFeature::DerivedOperators);
    features.remove(storm::jani::ModelFeature::StateExitRewards);
    features.remove(storm::jani::ModelFeature::MultiObjectiveProperties);
    features.remove(storm::jani::ModelFeature::TrigonometricFunctions);
    if (features.hasArrays()) {
        arrayEliminatorData = m.eliminateArrays(false);
        features.remove(storm::jani::ModelFeature::Arrays);
    }
    STORM_LOG_THROW(features.empty(), storm::exceptions::NotSupportedException,
                    "The JANI sparse builder does not support the following model feature(s): " << features.toString() << ".");
    if (m.hasUndefinedConstants()) {
        std::stringstream stream;
        bool first = true;
        for (auto const& constant : m.getUndefinedConstants()) {
            stream << (first ? "" : ", ") << constant.get().getName();
            first = false;
        }
        STORM_LOG_THROW(false, storm::exceptions::InvalidArgumentException, "Model still contains these undefined constants: " << stream.str() << ".");
    }
    m.simplifyComposition();
    // Push all edge assignments to the destinations. This way, each destination holds the complete (atomic) update and we can uniformly evaluate rewards
    // "after all assignments have been executed" (JANI semantics of reward accumulation on steps).
    m.pushEdgeAssignmentsToDestinations();

    storm::jani::Composition const& composition = m.getSystemComposition();
    if (composition.isAutomatonComposition()) {
        parallelAutomata.push_back(m.getAutomaton(composition.asAutomatonComposition().getAutomatonName()));
    } else {
        STORM_LOG_THROW(composition.isParallelComposition(), storm::exceptions::WrongFormatException, "Expected parallel composition.");
        for (auto const& sub : composition.asParallelComposition().getSubcompositions()) {
            STORM_LOG_THROW(sub->isAutomatonComposition(), storm::exceptions::WrongFormatException, "Expected flat parallel composition.");
            STORM_LOG_THROW(sub->asAutomatonComposition().getInputEnabledActions().empty(), storm::exceptions::NotSupportedException,
                            "Input-enabled actions are not supported.");
            parallelAutomata.push_back(m.getAutomaton(sub->asAutomatonComposition().getAutomatonName()));
        }
    }
    (void)options;
}

namespace {
ValueKind kindOfJaniType(storm::jani::JaniType const& type, std::string const& name) {
    if (type.isBasicType()) {
        auto const& bt = type.asBasicType();
        if (bt.isBooleanType()) {
            return ValueKind::Bool;
        } else if (bt.isIntegerType()) {
            return ValueKind::Int;
        } else {
            return ValueKind::Real;
        }
    } else if (type.isBoundedType()) {
        return type.asBoundedType().isIntegerType() ? ValueKind::Int : ValueKind::Real;
    }
    STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "Unsupported type of transient variable '" << name << "'.");
}
}  // namespace

template<typename Arithmetic>
void CompiledModel<Arithmetic>::createTransientSlots() {
    auto const& m = *preprocessedModel;
    std::vector<storm::jani::Variable const*> transientVariables;
    for (auto const& v : m.getGlobalVariables()) {
        if (v.isTransient()) {
            transientVariables.push_back(&v);
        }
    }
    for (auto const& automatonRef : parallelAutomata) {
        for (auto const& v : automatonRef.get().getVariables()) {
            if (v.isTransient()) {
                transientVariables.push_back(&v);
            }
        }
    }
    for (auto const* v : transientVariables) {
        transientSlots.add(v->getExpressionVariable(), kindOfJaniType(v->getType(), v->getName()));
        std::optional<std::pair<int64_t, int64_t>> bounds;
        if (v->getType().isBoundedType() && v->getType().asBoundedType().isIntegerType()) {
            auto const& bt = v->getType().asBoundedType();
            int64_t lower = bt.hasLowerBound() ? bt.getLowerBound().evaluateAsInt() : std::numeric_limits<int64_t>::min();
            int64_t upper = bt.hasUpperBound() ? bt.getUpperBound().evaluateAsInt() : std::numeric_limits<int64_t>::max();
            bounds = std::make_pair(lower, upper);
        }
        transientIntegerBounds.push_back(bounds);
    }
    // Default values are computed once the compiler is available (see compileStructure), but they do not depend on the state.
    transientDefaults.resize(transientSlots.size());
    // We use a temporary compiler (the transient variables' initial values are constant expressions).
    Program<Arithmetic> tmpProgram;
    ExpressionCompiler<Arithmetic> tmpCompiler(tmpProgram, *layout, transientSlots);
    for (uint64_t slot = 0; slot < transientSlots.size(); ++slot) {
        auto const* v = transientVariables[slot];
        STORM_LOG_THROW(v->hasInitExpression(), storm::exceptions::WrongFormatException,
                        "Transient variable '" << v->getName() << "' has no initial value.");
        ExprRef ref = tmpCompiler.compile(v->getInitExpression(), transientSlots.getKind(slot));
        STORM_LOG_THROW(ref.isConstant, storm::exceptions::WrongFormatException,
                        "The initial value of transient variable '" << v->getName() << "' is not constant.");
        transientDefaults[slot] = tmpCompiler.constantValue(ref);
    }
}

template<typename Arithmetic>
ExprRef CompiledModel<Arithmetic>::compileExpression(storm::expressions::Expression const& expression, std::optional<ValueKind> kind) {
    return compiler->compile(expression, kind);
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::detectAssignmentShape(storm::expressions::Expression const& expression, CompiledAssignment& assignment) const {
    // Only integer- or Boolean-typed right-hand sides qualify. Real-typed ones need the VM's integrality check.
    if (!expression.hasIntegerType() && !expression.hasBooleanType()) {
        return;
    }
    try {
        if (!expression.containsVariables()) {
            assignment.constant = expression.hasBooleanType() ? (expression.evaluateAsBool() ? 1 : 0) : expression.evaluateAsInt();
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
        if (!first.isVariable() || second.containsVariables() || !second.hasIntegerType()) {
            return;
        }
        auto source = layout->getVariableIndex(first.getBaseExpression().asVariableExpression().getVariable());
        if (!source || layout->getVariable(*source).kind != PackedVariable::Kind::Int) {
            return;
        }
        int64_t const c = second.evaluateAsInt();
        if (!plus && c == std::numeric_limits<int64_t>::min()) {
            return;
        }
        assignment.source = static_cast<uint32_t>(*source);
        assignment.constant = plus ? c : -c;
        assignment.shape = CompiledAssignment::Shape::VarPlusConst;
    } catch (storm::exceptions::BaseException const&) {
        assignment.shape = CompiledAssignment::Shape::General;  // leave it to the VM (which reports errors properly)
    }
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::compileAssignments(storm::jani::OrderedAssignments const& orderedAssignments, CompiledDestination& destination) {
    destination.levelsBegin = static_cast<uint32_t>(levels.size());
    destination.hasTransientAssignments = false;
    for (auto const& assignment : orderedAssignments) {
        STORM_LOG_THROW(assignment.lValueIsVariable(), storm::exceptions::NotSupportedException,
                        "Unsupported assignment to " << assignment.getLValue() << " (arrays should have been eliminated).");
        if (levels.size() == destination.levelsBegin || levels.back().level != assignment.getLevel()) {
            levels.push_back(AssignmentLevel{assignment.getLevel(), static_cast<uint32_t>(assignments.size()), static_cast<uint32_t>(assignments.size())});
        }
        auto const& variable = assignment.getExpressionVariable();
        CompiledAssignment ca;
        if (auto index = layout->getVariableIndex(variable)) {
            ca.target = CompiledAssignment::Target::StateVariable;
            ca.index = static_cast<uint32_t>(*index);
            auto const& pv = layout->getVariable(*index);
            ca.value = compileExpression(assignment.getAssignedExpression(), pv.kind == PackedVariable::Kind::Bool ? ValueKind::Bool : ValueKind::Int);
            detectAssignmentShape(assignment.getAssignedExpression(), ca);
        } else if (auto slot = transientSlots.getSlot(variable)) {
            ca.target = CompiledAssignment::Target::TransientVariable;
            ca.index = static_cast<uint32_t>(*slot);
            ca.value = compileExpression(assignment.getAssignedExpression(), transientSlots.getKind(*slot));
            destination.hasTransientAssignments = true;
        } else {
            STORM_LOG_THROW(false, storm::exceptions::WrongFormatException, "Assignment to unknown variable '" << variable.getName() << "'.");
        }
        assignments.push_back(ca);
        levels.back().end = static_cast<uint32_t>(assignments.size());
    }
    destination.levelsEnd = static_cast<uint32_t>(levels.size());
    destination.hasMultipleLevels = destination.levelsEnd - destination.levelsBegin > 1;
    hasMultipleLevels |= destination.hasMultipleLevels;
}

namespace {
/// Collects the conjuncts of the form "v = c" (or "v" / "!v" for Boolean v) of the given guard.
/// Returns true iff all conjuncts are of this form.
bool collectEqualityConjuncts(storm::expressions::Expression const& expression, StateLayout const& layout,
                              std::vector<std::pair<uint64_t, int64_t>>& result) {
    auto const& base = expression.getBaseExpression();
    uint64_t const sizeBefore = result.size();
    if (base.isBinaryBooleanFunctionExpression() &&
        base.asBinaryBooleanFunctionExpression().getOperatorType() == storm::expressions::BinaryBooleanFunctionExpression::OperatorType::And) {
        auto const& conjunction = base.asBinaryBooleanFunctionExpression();
        bool const first = collectEqualityConjuncts(storm::expressions::Expression(conjunction.getFirstOperand()), layout, result);
        bool const second = collectEqualityConjuncts(storm::expressions::Expression(conjunction.getSecondOperand()), layout, result);
        return first && second;
    } else if (base.isBooleanLiteralExpression() && expression.evaluateAsBool()) {
        return true;
    } else if (base.isBinaryRelationExpression() && base.asBinaryRelationExpression().getRelationType() == storm::expressions::RelationType::Equal) {
        auto const& relation = base.asBinaryRelationExpression();
        storm::expressions::Expression first(relation.getFirstOperand()), second(relation.getSecondOperand());
        if (!first.isVariable()) {
            std::swap(first, second);
        }
        if (first.isVariable() && !second.containsVariables()) {
            if (auto index = layout.getVariableIndex(first.getBaseExpression().asVariableExpression().getVariable())) {
                try {
                    int64_t const value = second.hasBooleanType() ? (second.evaluateAsBool() ? 1 : 0) : second.evaluateAsInt();
                    result.emplace_back(*index, value);
                } catch (storm::exceptions::BaseException const&) {
                    // not an integer constant
                }
            }
        }
    } else if (base.isVariableExpression() && expression.hasBooleanType()) {
        if (auto index = layout.getVariableIndex(base.asVariableExpression().getVariable())) {
            result.emplace_back(*index, 1);
        }
    } else if (base.isUnaryBooleanFunctionExpression()) {
        storm::expressions::Expression operand(base.asUnaryBooleanFunctionExpression().getOperand());
        if (operand.isVariable()) {
            if (auto index = layout.getVariableIndex(operand.getBaseExpression().asVariableExpression().getVariable())) {
                result.emplace_back(*index, 0);
            }
        }
    }
    return result.size() == sizeBefore + 1;
}
}  // namespace

template<typename Arithmetic>
void CompiledModel<Arithmetic>::createPrefilter(CompiledEdge& edge, storm::expressions::Expression const& guard) {
    std::vector<std::pair<uint64_t, int64_t>> conjuncts;
    bool exact = collectEqualityConjuncts(guard, *layout, conjuncts);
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
void CompiledModel<Arithmetic>::createDispatch(ActionEdges& ae, std::vector<storm::expressions::Expression> const& guards) {
    constexpr uint64_t MinEdges = 4;
    constexpr int64_t MaxBuckets = 4096;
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
            collectEqualityConjuncts(guards[begin[k]], *layout, conjuncts[k]);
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
            if (pv.upper - pv.lower + 1 > MaxBuckets || pv.upper < pv.lower) {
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
void CompiledModel<Arithmetic>::compileStructure() {
    auto const& m = *preprocessedModel;
    bool const isCtmc = kind == ModelKind::Ctmc;
    std::vector<std::vector<uint32_t>> edgeIds(parallelAutomata.size());
    std::vector<storm::expressions::Expression> guards;  // by compiled edge index

    for (uint64_t i = 0; i < parallelAutomata.size(); ++i) {
        auto const& automaton = parallelAutomata[i].get();
        uint64_t const modelAutomatonIndex = m.getAutomatonIndex(automaton.getName());
        CompiledAutomaton ca;
        ca.name = automaton.getName();
        ca.locationVariable = static_cast<uint32_t>(layout->getLocationVariableIndex(i));
        ca.locationTransientOffsets.push_back(static_cast<uint32_t>(assignments.size()));
        for (auto const& location : automaton.getLocations()) {
            STORM_LOG_THROW(!location.getAssignments().hasMultipleLevels(true), storm::exceptions::WrongFormatException,
                            "Indexed assignments at locations are not supported in the JANI standard.");
            for (auto const& assignment : location.getAssignments().getTransientAssignments()) {
                STORM_LOG_THROW(assignment.lValueIsVariable(), storm::exceptions::NotSupportedException, "Unsupported array assignment at location.");
                auto slot = transientSlots.getSlot(assignment.getExpressionVariable());
                STORM_LOG_THROW(slot.has_value(), storm::exceptions::WrongFormatException,
                                "Location assigns non-transient variable '" << assignment.getExpressionVariable().getName() << "'.");
                assignments.push_back(CompiledAssignment{CompiledAssignment::Target::TransientVariable, static_cast<uint32_t>(*slot),
                                                         compileExpression(assignment.getAssignedExpression(), transientSlots.getKind(*slot))});
                hasLocationTransientAssignments = true;
            }
            ca.locationTransientOffsets.push_back(static_cast<uint32_t>(assignments.size()));
        }
        automata.push_back(std::move(ca));

        uint64_t edgeIndex = 0;
        for (auto const& edge : automaton.getEdges()) {
            CompiledEdge ce;
            ce.automaton = static_cast<uint32_t>(i);
            ce.actionIndex = edge.getActionIndex();
            ce.originEncoding = storm::jani::Model::encodeAutomatonAndEdgeIndices(modelAutomatonIndex, edgeIndex);
            ce.guard = compileExpression(edge.getGuard(), ValueKind::Bool);
            createPrefilter(ce, edge.getGuard());
            ce.hasRate = edge.hasRate();
            STORM_LOG_THROW(!isCtmc || ce.hasRate, storm::exceptions::WrongFormatException,
                            "Edge of automaton '" << automaton.getName() << "' in CTMC has no rate.");
            if (ce.hasRate) {
                ce.rate = compileExpression(edge.getRate(), ValueKind::Real);
            }
            ce.destinationsBegin = static_cast<uint32_t>(destinations.size());
            std::set<uint32_t> written;
            STORM_LOG_THROW(!edge.getDestinations().empty(), storm::exceptions::WrongFormatException, "Edge without destinations.");
            for (auto const& dest : edge.getDestinations()) {
                CompiledDestination cd;
                cd.targetLocation = static_cast<uint32_t>(dest.getLocationIndex());
                cd.probability = compileExpression(dest.getProbability(), ValueKind::Real);
                compileAssignments(dest.getOrderedAssignments(), cd);
                for (uint32_t l = cd.levelsBegin; l < cd.levelsEnd; ++l) {
                    for (uint32_t a = levels[l].begin; a < levels[l].end; ++a) {
                        if (assignments[a].target == CompiledAssignment::Target::StateVariable) {
                            written.insert(assignments[a].index);
                        }
                    }
                }
                destinations.push_back(cd);
            }
            ce.destinationsEnd = static_cast<uint32_t>(destinations.size());
            ce.writtenStateVariables.assign(written.begin(), written.end());
            edgeIds[i].push_back(static_cast<uint32_t>(edges.size()));
            guards.push_back(edge.getGuard());
            edges.push_back(std::move(ce));
            ++edgeIndex;
        }
    }

    // Groups edges of automaton i with the given action (or all edges if action is none) by location.
    std::map<std::pair<uint64_t, uint64_t>, uint32_t> actionEdgesIndex;
    auto getActionEdges = [&](uint64_t i, std::optional<uint64_t> action) -> std::optional<uint32_t> {
        uint64_t const key = action.value_or(std::numeric_limits<uint64_t>::max());
        if (auto it = actionEdgesIndex.find({i, key}); it != actionEdgesIndex.end()) {
            return it->second;
        }
        auto const& automaton = parallelAutomata[i].get();
        ActionEdges ae;
        ae.automaton = static_cast<uint32_t>(i);
        ae.action = key;
        std::vector<std::vector<uint32_t>> byLocation(automaton.getNumberOfLocations());
        bool any = false;
        for (uint64_t k = 0; k < automaton.getEdges().size(); ++k) {
            auto const& edge = automaton.getEdges()[k];
            if (!action || edge.getActionIndex() == *action) {
                byLocation[edge.getSourceLocationIndex()].push_back(edgeIds[i][k]);
                any = true;
            }
        }
        if (!any) {
            return std::nullopt;
        }
        ae.locationOffsets.push_back(0);
        for (auto const& list : byLocation) {
            ae.edges.insert(ae.edges.end(), list.begin(), list.end());
            ae.locationOffsets.push_back(static_cast<uint32_t>(ae.edges.size()));
        }
        createDispatch(ae, guards);
        uint32_t const index = static_cast<uint32_t>(actionEdges.size());
        actionEdges.push_back(std::move(ae));
        actionEdgesIndex[{i, key}] = index;
        return index;
    };

    auto const& composition = m.getSystemComposition();
    if (composition.isAutomatonComposition()) {
        if (auto ae = getActionEdges(0, std::nullopt)) {
            independentActionEdges.push_back(*ae);
        }
    } else {
        auto const& parallel = composition.asParallelComposition();
        for (uint64_t i = 0; i < parallelAutomata.size(); ++i) {
            if (auto ae = getActionEdges(i, storm::jani::Model::SILENT_ACTION_INDEX)) {
                independentActionEdges.push_back(*ae);
            }
        }
        for (auto const& vector : parallel.getSynchronizationVectors()) {
            SyncVector sv;
            sv.outputAction = m.getActionIndex(vector.getOutput());
            bool feasible = true;
            uint64_t i = 0;
            for (auto const& input : vector.getInput()) {
                if (!storm::jani::SynchronizationVector::isNoActionInput(input)) {
                    auto ae = getActionEdges(i, m.getActionIndex(input));
                    if (!ae) {
                        feasible = false;
                        break;
                    }
                    sv.participants.push_back(*ae);
                }
                ++i;
            }
            if (!feasible || sv.participants.empty()) {
                continue;
            }
            // Check whether two participants may write the same variable.
            sv.mayHaveWriteConflicts = false;
            std::vector<std::set<uint32_t>> writtenByParticipant;
            for (auto p : sv.participants) {
                std::set<uint32_t> written;
                for (auto e : actionEdges[p].edges) {
                    written.insert(edges[e].writtenStateVariables.begin(), edges[e].writtenStateVariables.end());
                }
                for (auto const& other : writtenByParticipant) {
                    for (auto v : written) {
                        if (other.count(v) > 0) {
                            sv.mayHaveWriteConflicts = true;
                        }
                    }
                }
                writtenByParticipant.push_back(std::move(written));
            }
            syncVectors.push_back(std::move(sv));
        }
    }

    // For each sync vector, choose a pivot participant (the one that is enabled at the fewest locations) and register the vector as candidate.
    std::vector<std::vector<std::vector<uint32_t>>> candidates(parallelAutomata.size());
    for (uint64_t i = 0; i < parallelAutomata.size(); ++i) {
        candidates[i].resize(parallelAutomata[i].get().getNumberOfLocations());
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
    for (uint64_t i = 0; i < parallelAutomata.size(); ++i) {
        auto& ca = automata[i];
        ca.candidateSyncVectorOffsets.push_back(0);
        for (auto const& list : candidates[i]) {
            ca.candidateSyncVectors.insert(ca.candidateSyncVectors.end(), list.begin(), list.end());
            ca.candidateSyncVectorOffsets.push_back(static_cast<uint32_t>(ca.candidateSyncVectors.size()));
        }
    }
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::compileRewardsLabelsAndTerminals(storm::builder::BuilderOptions const& options) {
    auto const& m = *preprocessedModel;
    auto transform = [this](storm::expressions::Expression const& e) {
        return arrayEliminatorData.replacements.empty() ? e : arrayEliminatorData.transformExpression(e);
    };

    // Rewards
    std::vector<std::pair<std::string, storm::expressions::Expression>> rewardExpressions;
    if (options.isBuildAllRewardModelsSet()) {
        rewardExpressions = m.getAllRewardModelExpressions();
    } else {
        for (auto const& name : options.getRewardModelNames()) {
            rewardExpressions.emplace_back(name, m.getRewardModelExpression(name));
        }
    }
    for (auto const& [name, expression] : rewardExpressions) {
        storm::jani::RewardModelInformation info(m, expression);
        STORM_LOG_THROW(options.isScaleAndLiftTransitionRewardsSet() || !info.hasTransitionRewards(), storm::exceptions::NotSupportedException,
                        "Transition rewards are not supported and a reduction to action-based rewards was not possible.");
        CompiledRewardModel rm;
        rm.name = name;
        rm.expression = compileExpression(transform(expression), ValueKind::Real);
        rm.hasStateRewards = info.hasStateRewards();
        rm.hasActionRewards = info.hasActionRewards() || (options.isScaleAndLiftTransitionRewardsSet() && info.hasTransitionRewards());
        hasStateRewards |= rm.hasStateRewards;
        hasActionRewards |= rm.hasActionRewards;
        rewardModels.push_back(std::move(rm));
    }

    // Labels
    std::vector<std::pair<std::string, storm::expressions::Expression>> labelExpressions;
    for (auto const& variable : m.getGlobalVariables().getTransientVariables()) {
        if (variable.getType().isBasicType() && variable.getType().asBasicType().isBooleanType()) {
            if (options.isBuildAllLabelsSet() || options.getLabelNames().count(variable.getName()) > 0) {
                labelExpressions.emplace_back(variable.getName(), variable.getExpressionVariable().getExpression());
            }
        }
    }
    for (auto const& [name, expression] : options.getExpressionLabels()) {
        labelExpressions.emplace_back(name, transform(expression));
    }
    std::stable_sort(labelExpressions.begin(), labelExpressions.end(), [](auto const& a, auto const& b) { return a.first < b.first; });
    labelExpressions.erase(std::unique(labelExpressions.begin(), labelExpressions.end(), [](auto const& a, auto const& b) { return a.first == b.first; }),
                           labelExpressions.end());
    for (auto const& [name, expression] : labelExpressions) {
        labels.emplace_back(name, compileExpression(expression, ValueKind::Bool));
    }

    // Terminal states
    auto isSpecialLabel = [](std::string const& label) {
        return label == "init" || label == "deadlock" || label == "unexplored" || label == "overlap_guards" || label == "out_of_bounds";
    };
    for (auto const& [labelOrExpression, value] : options.getTerminalStates()) {
        if (labelOrExpression.isExpression()) {
            terminalStates.emplace_back(compileExpression(transform(labelOrExpression.getExpression()), ValueKind::Bool), value);
        } else if (!isSpecialLabel(labelOrExpression.getLabel())) {
            auto const& label = labelOrExpression.getLabel();
            STORM_LOG_THROW(m.getGlobalVariables().hasVariable(label), storm::exceptions::InvalidArgumentException,
                            "Terminal states refer to illegal label '" << label << "'.");
            auto const& variable = m.getGlobalVariables().getVariable(label);
            STORM_LOG_THROW(variable.getType().isBasicType() && variable.getType().asBasicType().isBooleanType() && variable.isTransient(),
                            storm::exceptions::InvalidArgumentException, "Terminal states refer to non-boolean or non-transient variable '" << label << "'.");
            terminalStates.emplace_back(compileExpression(variable.getExpressionVariable().getExpression(), ValueKind::Bool), value);
        }
    }

    needsLocationTransientsForState = hasLocationTransientAssignments && (hasStateRewards || !labels.empty() || !terminalStates.empty());
}

template<typename Arithmetic>
std::string const& CompiledModel<Arithmetic>::getActionName(uint64_t actionIndex) const {
    return preprocessedModel->getAction(actionIndex).getName();
}

template<typename Arithmetic>
void CompiledModel<Arithmetic>::enumerateInitialStates(std::function<void(uint64_t const*)> const& callback) const {
    auto const& m = *preprocessedModel;
    uint64_t const numWords = layout->getNumberOfWords();
    std::vector<uint64_t> state(numWords + 1, 0);

    // Collect the initial values of all non-transient variables.
    struct FreeVariable {
        uint64_t layoutIndex;
        int64_t lower, upper;
    };
    std::vector<FreeVariable> freeVariables;
    std::vector<storm::jani::Variable const*> stateVariables;
    for (auto const& v : m.getGlobalVariables()) {
        if (!v.isTransient()) {
            stateVariables.push_back(&v);
        }
    }
    for (auto const& automatonRef : parallelAutomata) {
        for (auto const& v : automatonRef.get().getVariables()) {
            if (!v.isTransient()) {
                stateVariables.push_back(&v);
            }
        }
    }
    Program<Arithmetic> tmpProgram;
    ExpressionCompiler<Arithmetic> tmpCompiler(tmpProgram, *layout, transientSlots);
    bool needsSmt = false;
    uint64_t numCandidates = 1;
    for (auto const* v : stateVariables) {
        uint64_t const index = layout->getVariableIndex(v->getExpressionVariable()).value();
        auto const& pv = layout->getVariable(index);
        if (v->hasInitExpression()) {
            ExprRef ref = tmpCompiler.compile(v->getInitExpression(), pv.kind == PackedVariable::Kind::Bool ? ValueKind::Bool : ValueKind::Int);
            STORM_LOG_THROW(ref.isConstant, storm::exceptions::WrongFormatException, "Initial value of variable '" << v->getName() << "' is not constant.");
            int64_t const value = Arithmetic::toInt(tmpCompiler.constantValue(ref));
            STORM_LOG_THROW(pv.inBounds(value), storm::exceptions::WrongFormatException,
                            "The initial value " << value << " of variable '" << v->getName() << "' is out of bounds.");
            pv.write(state.data(), value);
        } else {
            if (!pv.hasDeclaredBounds) {
                needsSmt = true;
            }
            freeVariables.push_back({index, pv.lower, pv.upper});
            uint64_t const domainSize = static_cast<uint64_t>(pv.upper - pv.lower) + 1;
            if (domainSize == 0 || numCandidates > (uint64_t(1) << 26) / domainSize) {
                needsSmt = true;
            } else {
                numCandidates *= domainSize;
            }
        }
    }

    // Initial state restrictions
    storm::expressions::Expression restriction;
    if (m.hasInitialStatesRestriction() && !m.getInitialStatesRestriction().isTrue()) {
        restriction = m.getInitialStatesRestriction();
    }
    for (auto const& automatonRef : parallelAutomata) {
        auto const& automaton = automatonRef.get();
        if (automaton.hasInitialStatesRestriction() && !automaton.getInitialStatesRestriction().isTrue()) {
            restriction = restriction.isInitialized() ? (restriction && automaton.getInitialStatesRestriction()) : automaton.getInitialStatesRestriction();
        }
    }

    // Enumerate the combinations of initial locations
    std::vector<std::vector<uint64_t>> initialLocations;
    for (auto const& automatonRef : parallelAutomata) {
        auto const& locs = automatonRef.get().getInitialLocationIndices();
        STORM_LOG_THROW(!locs.empty(), storm::exceptions::WrongFormatException, "Automaton '" << automatonRef.get().getName() << "' has no initial location.");
        initialLocations.emplace_back(locs.begin(), locs.end());
    }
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
        std::unique_ptr<storm::solver::SmtSolver> solver = storm::utility::solver::getSmtSolver(m.getExpressionManager());
        for (auto const& expression : m.getAllRangeExpressions(parallelAutomata)) {
            solver->add(expression);
        }
        solver->add(m.getInitialStatesExpression(parallelAutomata));
        while (solver->check() == storm::solver::SmtSolver::CheckResult::Sat) {
            auto model = solver->getModel();
            storm::expressions::Expression blocking;
            for (auto const& fv : freeVariables) {
                auto const& pv = layout->getVariable(fv.layoutIndex);
                int64_t value;
                storm::expressions::Expression localBlocking;
                if (pv.kind == PackedVariable::Kind::Bool) {
                    bool b = model->getBooleanValue(pv.variable);
                    value = b ? 1 : 0;
                    localBlocking = b ? !pv.variable.getExpression() : pv.variable.getExpression();
                } else {
                    value = model->getIntegerValue(pv.variable);
                    localBlocking = pv.variable != m.getManager().integer(value);
                }
                STORM_LOG_THROW(pv.inBounds(value), storm::exceptions::WrongFormatException,
                                "The initial value " << value << " of variable '" << pv.name << "' is out of bounds.");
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

    std::optional<ExprRef> compiledRestriction;
    if (restriction.isInitialized()) {
        compiledRestriction = tmpCompiler.compile(restriction, ValueKind::Bool);
    }
    Evaluator<Arithmetic> evaluator(tmpProgram);
    EvaluationContext<Arithmetic> ctx;
    ctx.state = state.data();
    ctx.transients = transientDefaults.data();
    std::vector<int64_t> values(freeVariables.size());
    for (uint64_t k = 0; k < freeVariables.size(); ++k) {
        values[k] = freeVariables[k].lower;
    }
    while (true) {
        for (uint64_t k = 0; k < freeVariables.size(); ++k) {
            layout->getVariable(freeVariables[k].layoutIndex).write(state.data(), values[k]);
        }
        if (!compiledRestriction || evaluator.evaluateBool(*compiledRestriction, ctx)) {
            forEachLocationCombination(state.data());
        }
        uint64_t k = 0;
        for (; k < freeVariables.size(); ++k) {
            if (values[k] < freeVariables[k].upper) {
                ++values[k];
                break;
            }
            values[k] = freeVariables[k].lower;
        }
        if (k == freeVariables.size()) {
            break;
        }
    }
}

template class CompiledModel<DefaultArithmetic>;
template class CompiledModel<ExactArithmetic>;

}  // namespace storm::builder::janisparse
