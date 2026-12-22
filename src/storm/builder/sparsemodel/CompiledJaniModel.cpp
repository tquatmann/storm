#include "storm/builder/sparsemodel/CompiledJaniModel.h"

#include <algorithm>
#include <functional>
#include <limits>
#include <map>
#include <sstream>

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
#include "storm/storage/BoostTypes.h"
#include "storm/storage/sparse/JaniChoiceOrigins.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

template<typename Arithmetic>
CompiledJaniModel<Arithmetic>::CompiledJaniModel(storm::jani::Model const& originalModel, storm::builder::BuilderOptions const& options,
                                                 NumberDomain numberDomain)
    : CompiledModel<Arithmetic>(numberDomain) {
    STORM_LOG_ASSERT(storm::jani::Model::SILENT_ACTION_INDEX == SilentActionIndex, "Unexpected index of silent action.");
    preprocess(originalModel);
    switch (model->getModelType()) {
        case storm::jani::ModelType::DTMC:
            this->kind = ModelKind::Dtmc;
            break;
        case storm::jani::ModelType::CTMC:
            this->kind = ModelKind::Ctmc;
            break;
        case storm::jani::ModelType::MDP:
            this->kind = ModelKind::Mdp;
            break;
        case storm::jani::ModelType::MA:
            this->kind = ModelKind::Ma;
            break;
        default:
            STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "The JANI model type " << model->getModelType() << " is not supported.");
    }
    this->setOptions(options);
    createLayoutAndTransientVariables(options);
    if (numberDomain == NumberDomain::RationalFunctions) {
        findParametricTransientVariables();
    }
    createInitialStateInformation();
    compileAutomata();
    compileComposition();
    compileRewardsLabelsAndTerminals(options);
    this->finalize();
}

template<typename Arithmetic>
bool CompiledJaniModel<Arithmetic>::canHandle(storm::jani::Model const& model) {
    if (model.getModelType() != storm::jani::ModelType::DTMC && model.getModelType() != storm::jani::ModelType::CTMC &&
        model.getModelType() != storm::jani::ModelType::MDP && model.getModelType() != storm::jani::ModelType::MA) {
        return false;
    }
    auto features = model.getModelFeatures();
    features.remove(storm::jani::ModelFeature::Arrays);
    features.remove(storm::jani::ModelFeature::DerivedOperators);
    features.remove(storm::jani::ModelFeature::Functions);
    features.remove(storm::jani::ModelFeature::StateExitRewards);
    features.remove(storm::jani::ModelFeature::MultiObjectiveProperties);
    features.remove(storm::jani::ModelFeature::TrigonometricFunctions);
    return features.empty();
}

template<typename Arithmetic>
void CompiledJaniModel<Arithmetic>::preprocess(storm::jani::Model const& originalModel) {
    model = std::make_shared<storm::jani::Model>(originalModel.substituteConstantsFunctionsTranscendentals());
    auto& m = *model;
    auto features = m.getModelFeatures();
    features.remove(storm::jani::ModelFeature::DerivedOperators);
    features.remove(storm::jani::ModelFeature::StateExitRewards);
    features.remove(storm::jani::ModelFeature::MultiObjectiveProperties);
    features.remove(storm::jani::ModelFeature::TrigonometricFunctions);
    if (features.hasArrays()) {
        // Replaces arrays by variables for each element. We keep assignments to array elements whose index is only known during exploration.
        arrayEliminatorData = m.eliminateArrays(true);
        features.remove(storm::jani::ModelFeature::Arrays);
    }
    STORM_LOG_THROW(features.empty(), storm::exceptions::NotSupportedException,
                    "The sparse model builder does not support the following model feature(s): " << features.toString() << ".");
    if (this->numberDomain == NumberDomain::RationalFunctions) {
        STORM_LOG_THROW(m.undefinedConstantsAreGraphPreserving(), storm::exceptions::InvalidArgumentException,
                        "The input model contains undefined constants that influence the graph structure of the underlying model, which is not allowed.");
        std::set<storm::expressions::Variable> parameters;
        for (auto const& constant : m.getUndefinedConstants()) {
            parameters.insert(constant.get().getExpressionVariable());
        }
        this->setParameters(parameters);
    } else if (m.hasUndefinedConstants()) {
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
void CompiledJaniModel<Arithmetic>::createLayoutAndTransientVariables(storm::builder::BuilderOptions const& options) {
    StateLayoutBuilder layoutBuilder(getManager(), options.getReservedBitsForUnboundedVariables());
    if (this->addOutOfBoundsState) {
        layoutBuilder.addOutOfBoundsVariable();
    }
    std::vector<storm::jani::Variable const*> transientVariables;
    auto addVariables = [&](storm::jani::VariableSet const& variableSet, std::string const& scope) {
        for (auto const& variable : variableSet) {
            if (variable.isTransient()) {
                transientVariables.push_back(&variable);
                continue;
            }
            auto const& type = variable.getType();
            STORM_LOG_THROW(type.isBasicType() || type.isBoundedType(), storm::exceptions::WrongFormatException,
                            "Variable '" << variable.getName() << "' " << scope << " has unsupported type " << type.getStringRepresentation() << ".");
            auto const valueKind = kindOfJaniType(type, variable.getName());
            STORM_LOG_THROW(valueKind != ValueKind::Real, storm::exceptions::InvalidArgumentException,
                            "Cannot build model from JANI model that contains the non-transient real variable '" << variable.getName() << "' " << scope << ".");
            if (valueKind == ValueKind::Bool) {
                layoutBuilder.addBooleanVariable(variable.getExpressionVariable());
            } else {
                std::optional<int64_t> lower, upper;
                if (type.isBoundedType()) {
                    auto const& boundedType = type.asBoundedType();
                    if (boundedType.hasLowerBound()) {
                        lower = boundedType.getLowerBound().evaluateAsInt();
                    }
                    if (boundedType.hasUpperBound()) {
                        upper = boundedType.getUpperBound().evaluateAsInt();
                    }
                }
                layoutBuilder.addIntegerVariable(variable.getExpressionVariable(), lower, upper);
            }
        }
    };
    addVariables(model->getGlobalVariables(), "(global)");
    for (auto const& automatonRef : parallelAutomata) {
        auto const& automaton = automatonRef.get();
        layoutBuilder.addLocationVariable(automaton.getLocationExpressionVariable(), automaton.getNumberOfLocations());
        addVariables(automaton.getVariables(), "(in automaton '" + automaton.getName() + "')");
    }

    for (auto const* v : transientVariables) {
        this->transientVariables.add(v->getExpressionVariable(), kindOfJaniType(v->getType(), v->getName()));
        std::optional<std::pair<int64_t, int64_t>> bounds;
        if (v->getType().isBoundedType() && v->getType().asBoundedType().isIntegerType()) {
            auto const& boundedType = v->getType().asBoundedType();
            int64_t lower = boundedType.hasLowerBound() ? boundedType.getLowerBound().evaluateAsInt() : std::numeric_limits<int64_t>::min();
            int64_t upper = boundedType.hasUpperBound() ? boundedType.getUpperBound().evaluateAsInt() : std::numeric_limits<int64_t>::max();
            bounds = std::make_pair(lower, upper);
        }
        this->transientIntegerBounds.push_back(bounds);
    }
    this->setLayout(layoutBuilder.build());
    for (uint64_t slot = 0; slot < transientVariables.size(); ++slot) {
        auto const* v = transientVariables[slot];
        STORM_LOG_THROW(v->hasInitExpression(), storm::exceptions::WrongFormatException, "Transient variable '" << v->getName() << "' has no initial value.");
        this->transientDefaults.push_back(this->evaluateConstantExpression(v->getInitExpression(), this->transientVariables.getKind(slot),
                                                                           "initial value of transient variable '" + v->getName() + "'"));
    }
}

template<typename Arithmetic>
void CompiledJaniModel<Arithmetic>::findParametricTransientVariables() {
    auto& parametricExpressions = *this->parametricExpressions;
    bool changed = true;
    auto processAssignment = [&](storm::jani::Assignment const& assignment) {
        // The slots of all real-valued transient variables that might be written by the assignment
        std::vector<uint64_t> slots;
        auto addSlot = [this, &slots](storm::expressions::Variable const& variable) {
            if (auto slot = this->transientVariables.getSlot(variable); slot && this->transientVariables.getKind(*slot) == ValueKind::Real) {
                slots.push_back(*slot);
            }
        };
        if (assignment.lValueIsVariable()) {
            addSlot(assignment.getExpressionVariable());
        } else {
            for (auto const& element : getArrayAccess(assignment.getLValue()).elements) {
                if (element) {
                    addSlot(*element);
                }
            }
        }
        auto isParametric = [this](uint64_t slot) { return this->isParametricTransientVariable(slot); };
        // Elements of an array that are written by the same assignment are treated uniformly.
        if (parametricExpressions.dependsOnParameters(assignment.getAssignedExpression()) || std::any_of(slots.begin(), slots.end(), isParametric)) {
            for (auto const slot : slots) {
                if (!isParametric(slot)) {
                    parametricExpressions.addParametricTransientVariable(this->transientVariables.getVariable(slot), slot);
                    changed = true;
                }
            }
        }
    };
    while (changed) {
        changed = false;
        for (auto const& automatonRef : parallelAutomata) {
            for (auto const& location : automatonRef.get().getLocations()) {
                for (auto const& assignment : location.getAssignments().getTransientAssignments()) {
                    processAssignment(assignment);
                }
            }
            for (auto const& edge : automatonRef.get().getEdges()) {
                for (auto const& destination : edge.getDestinations()) {
                    for (auto const& assignment : destination.getOrderedAssignments()) {
                        processAssignment(assignment);
                    }
                }
            }
        }
    }
}

template<typename Arithmetic>
void CompiledJaniModel<Arithmetic>::createInitialStateInformation() {
    auto addVariables = [this](storm::jani::VariableSet const& variableSet) {
        for (auto const& v : variableSet) {
            if (v.isTransient()) {
                continue;
            }
            uint64_t const index = this->getLayout().getVariableIndex(v.getExpressionVariable()).value();
            std::optional<int64_t> value;
            if (v.hasInitExpression()) {
                auto const valueKind = kindOfJaniType(v.getType(), v.getName());
                value =
                    Arithmetic::toInt(this->evaluateConstantExpression(v.getInitExpression(), valueKind, "initial value of variable '" + v.getName() + "'"));
            }
            this->initialVariables.push_back({index, value});
        }
    };
    addVariables(model->getGlobalVariables());
    for (auto const& automatonRef : parallelAutomata) {
        addVariables(automatonRef.get().getVariables());
    }

    auto addRestriction = [this](storm::expressions::Expression const& restriction) {
        if (!restriction.isTrue()) {
            this->initialStatesRestriction = this->initialStatesRestriction.isInitialized() ? (this->initialStatesRestriction && restriction) : restriction;
        }
    };
    if (model->hasInitialStatesRestriction()) {
        addRestriction(model->getInitialStatesRestriction());
    }
    for (auto const& automatonRef : parallelAutomata) {
        auto const& automaton = automatonRef.get();
        if (automaton.hasInitialStatesRestriction()) {
            addRestriction(automaton.getInitialStatesRestriction());
        }
        auto const& locations = automaton.getInitialLocationIndices();
        STORM_LOG_THROW(!locations.empty(), storm::exceptions::WrongFormatException, "Automaton '" << automaton.getName() << "' has no initial location.");
        this->initialLocations.emplace_back(locations.begin(), locations.end());
    }
}

template<typename Arithmetic>
std::vector<storm::expressions::Expression> CompiledJaniModel<Arithmetic>::getInitialStateConstraints() const {
    auto result = model->getAllRangeExpressions(parallelAutomata);
    result.push_back(model->getInitialStatesExpression(parallelAutomata));
    return result;
}

template<typename Arithmetic>
void CompiledJaniModel<Arithmetic>::compileAutomata() {
    // Guards, rates, and probabilities refer to the values of the transient variables in the current state, which might be given by the current locations.
    std::set<storm::expressions::Variable> locationTransientVariables;
    for (storm::jani::Automaton const& automaton : parallelAutomata) {
        for (auto const& location : automaton.getLocations()) {
            for (auto const& assignment : location.getAssignments().getTransientAssignments()) {
                if (assignment.lValueIsVariable()) {
                    locationTransientVariables.insert(assignment.getExpressionVariable());
                } else {
                    for (auto const& element : getArrayAccess(assignment.getLValue()).elements) {
                        if (element) {
                            locationTransientVariables.insert(*element);
                        }
                    }
                }
            }
        }
    }
    auto checkForLocationTransients = [this, &locationTransientVariables](storm::expressions::Expression const& expression) {
        if (!this->needsLocationTransientsForEdges && !locationTransientVariables.empty()) {
            this->needsLocationTransientsForEdges = expression.containsVariable(locationTransientVariables);
        }
    };

    for (uint64_t i = 0; i < parallelAutomata.size(); ++i) {
        auto const& automaton = parallelAutomata[i].get();
        uint64_t const modelAutomatonIndex = model->getAutomatonIndex(automaton.getName());
        CompiledAutomaton ca;
        ca.name = automaton.getName();
        ca.locationVariable = static_cast<uint32_t>(this->getLayout().getLocationVariableIndex(i));
        ca.locationTransientOffsets.push_back(static_cast<uint32_t>(this->assignments.size()));
        for (auto const& location : automaton.getLocations()) {
            STORM_LOG_THROW(!location.getAssignments().hasMultipleLevels(true), storm::exceptions::WrongFormatException,
                            "Indexed assignments at locations are not supported in the JANI standard.");
            for (auto const& assignment : location.getAssignments().getTransientAssignments()) {
                this->hasLocationTransientAssignments = true;
                if (!assignment.lValueIsVariable()) {
                    auto const access = getArrayAccess(assignment.getLValue());
                    this->assignments.push_back(this->compileArrayAssignment(access.name, assignment.getLValue().getArrayIndexVector(), access.sizes,
                                                                             access.elements, assignment.getAssignedExpression()));
                    continue;
                }
                auto slot = this->transientVariables.getSlot(assignment.getExpressionVariable());
                STORM_LOG_THROW(slot.has_value(), storm::exceptions::WrongFormatException,
                                "Location assigns non-transient variable '" << assignment.getExpressionVariable().getName() << "'.");
                CompiledAssignment compiledAssignment{CompiledAssignment::Target::TransientVariable, static_cast<uint32_t>(*slot), CompiledExpression()};
                this->compileTransientValue(assignment.getAssignedExpression(), *slot, compiledAssignment);
                this->assignments.push_back(compiledAssignment);
            }
            ca.locationTransientOffsets.push_back(static_cast<uint32_t>(this->assignments.size()));
        }
        this->automata.push_back(std::move(ca));

        firstEdgeOfAutomaton.push_back(this->edges.size());
        uint64_t edgeIndex = 0;
        for (auto const& edge : automaton.getEdges()) {
            CompiledEdge ce;
            ce.automaton = static_cast<uint32_t>(i);
            ce.actionIndex = edge.getActionIndex();
            ce.originEncoding = storm::jani::Model::encodeAutomatonAndEdgeIndices(modelAutomatonIndex, edgeIndex);
            ce.hasRate = edge.hasRate();
            STORM_LOG_THROW(this->kind != ModelKind::Ctmc || ce.hasRate, storm::exceptions::WrongFormatException,
                            "Edge of automaton '" << automaton.getName() << "' in CTMC has no rate.");
            if (ce.hasRate) {
                ce.rate = this->compileNumber(edge.getRate());
                checkForLocationTransients(edge.getRate());
            }
            ce.destinationsBegin = static_cast<uint32_t>(this->destinations.size());
            for (auto const& destination : edge.getDestinations()) {
                this->beginDestination(destination.getLocationIndex(), this->compileNumber(destination.getProbability()));
                checkForLocationTransients(destination.getProbability());
                for (auto const& assignment : destination.getOrderedAssignments()) {
                    if (assignment.lValueIsVariable()) {
                        this->addAssignment(assignment.getExpressionVariable(), assignment.getAssignedExpression(), assignment.getLevel());
                    } else {
                        auto const access = getArrayAccess(assignment.getLValue());
                        this->addArrayAssignment(access.name, assignment.getLValue().getArrayIndexVector(), access.sizes, access.elements,
                                                 assignment.getAssignedExpression(), assignment.getLevel());
                    }
                }
                this->endDestination();
            }
            checkForLocationTransients(edge.getGuard());
            this->addEdge(std::move(ce), edge.getGuard(), edge.getSourceLocationIndex());
            ++edgeIndex;
        }
    }
}

template<typename Arithmetic>
typename CompiledJaniModel<Arithmetic>::ArrayAccess CompiledJaniModel<Arithmetic>::getArrayAccess(storm::jani::LValue const& lValue) const {
    STORM_LOG_THROW(lValue.isFullArrayAccess(), storm::exceptions::NotSupportedException, "Unsupported array assignment to " << lValue << ".");
    using Replacement = storm::jani::ArrayEliminatorData::Replacement;
    auto const& root = arrayEliminatorData.replacements.at(lValue.getVariable().getExpressionVariable());
    ArrayAccess result;
    result.name = lValue.getVariable().getName();
    // The inner arrays may have different sizes. We consider the maximum for each dimension.
    result.sizes.assign(lValue.getArrayIndexVector().size(), 0);
    std::function<void(Replacement const&, uint64_t)> collectSizes = [&](Replacement const& replacement, uint64_t dimension) {
        if (!replacement.isVariable()) {
            result.sizes[dimension] = std::max<uint64_t>(result.sizes[dimension], replacement.size());
            for (auto const& inner : replacement.getReplacements()) {
                collectSizes(inner, dimension + 1);
            }
        }
    };
    collectSizes(root, 0);
    uint64_t numElements = 1;
    for (auto const size : result.sizes) {
        numElements *= size;
    }
    result.elements.resize(numElements);
    std::function<void(Replacement const&, uint64_t, uint64_t)> collectElements = [&](Replacement const& replacement, uint64_t dimension, uint64_t position) {
        if (replacement.isVariable()) {
            result.elements[position] = replacement.getVariable().getExpressionVariable();
        } else {
            for (uint64_t i = 0; i < replacement.size(); ++i) {
                collectElements(replacement.at(i), dimension + 1, position * result.sizes[dimension] + i);
            }
        }
    };
    collectElements(root, 0, 0);
    return result;
}

template<typename Arithmetic>
void CompiledJaniModel<Arithmetic>::compileComposition() {
    // Groups the edges of automaton i with the given action (or all edges if there is no action).
    std::map<std::pair<uint64_t, uint64_t>, std::optional<uint32_t>> actionEdgesIndex;
    auto getActionEdges = [&](uint64_t i, std::optional<uint64_t> action) -> std::optional<uint32_t> {
        auto [it, isNew] = actionEdgesIndex.try_emplace({i, action.value_or(std::numeric_limits<uint64_t>::max())}, std::nullopt);
        if (isNew) {
            auto const& automaton = parallelAutomata[i].get();
            std::vector<uint32_t> selected;
            for (uint64_t k = 0; k < automaton.getEdges().size(); ++k) {
                if (!action || automaton.getEdges()[k].getActionIndex() == *action) {
                    selected.push_back(static_cast<uint32_t>(firstEdgeOfAutomaton[i] + k));
                }
            }
            it->second = this->addActionEdges(i, automaton.getNumberOfLocations(), selected);
        }
        return it->second;
    };

    auto const& composition = model->getSystemComposition();
    if (composition.isAutomatonComposition()) {
        if (auto ae = getActionEdges(0, std::nullopt)) {
            this->independentActionEdges.push_back(*ae);
        }
    } else {
        for (uint64_t i = 0; i < parallelAutomata.size(); ++i) {
            if (auto ae = getActionEdges(i, storm::jani::Model::SILENT_ACTION_INDEX)) {
                this->independentActionEdges.push_back(*ae);
            }
        }
        for (auto const& vector : composition.asParallelComposition().getSynchronizationVectors()) {
            std::vector<uint32_t> participants;
            bool feasible = true;
            uint64_t i = 0;
            for (auto const& input : vector.getInput()) {
                if (!storm::jani::SynchronizationVector::isNoActionInput(input)) {
                    auto ae = getActionEdges(i, model->getActionIndex(input));
                    if (!ae) {
                        feasible = false;
                        break;
                    }
                    participants.push_back(*ae);
                }
                ++i;
            }
            if (feasible && !participants.empty()) {
                this->addSyncVector(model->getActionIndex(vector.getOutput()), std::move(participants));
            }
        }
    }
    this->createSyncVectorCandidates();
}

template<typename Arithmetic>
void CompiledJaniModel<Arithmetic>::compileRewardsLabelsAndTerminals(storm::builder::BuilderOptions const& options) {
    auto const& m = *model;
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
        CompiledRewardModel rewardModel;
        rewardModel.name = name;
        CompiledNumber const compiled = this->compileNumber(transform(expression));
        if (info.hasStateRewards()) {
            rewardModel.stateReward = compiled;
        }
        if (info.hasActionRewards() || (options.isScaleAndLiftTransitionRewardsSet() && info.hasTransitionRewards())) {
            // JANI semantics: the expression is evaluated after all assignments have been executed
            rewardModel.destinationReward = compiled;
        }
        this->addRewardModel(std::move(rewardModel));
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
    this->compileLabels(std::move(labelExpressions));

    // Terminal states
    for (auto const& [labelOrExpression, value] : options.getTerminalStates()) {
        if (labelOrExpression.isExpression()) {
            this->terminalStates.emplace_back(this->compileExpression(transform(labelOrExpression.getExpression()), ValueKind::Bool), value);
        } else if (!this->isSpecialLabel(labelOrExpression.getLabel())) {
            auto const& label = labelOrExpression.getLabel();
            STORM_LOG_THROW(m.getGlobalVariables().hasVariable(label), storm::exceptions::InvalidArgumentException,
                            "Terminal states refer to illegal label '" << label << "'.");
            auto const& variable = m.getGlobalVariables().getVariable(label);
            STORM_LOG_THROW(variable.getType().isBasicType() && variable.getType().asBasicType().isBooleanType() && variable.isTransient(),
                            storm::exceptions::InvalidArgumentException, "Terminal states refer to non-boolean or non-transient variable '" << label << "'.");
            this->terminalStates.emplace_back(this->compileExpression(variable.getExpressionVariable().getExpression(), ValueKind::Bool), value);
        }
    }
}

template<typename Arithmetic>
storm::expressions::ExpressionManager& CompiledJaniModel<Arithmetic>::getManager() const {
    return model->getManager();
}

template<typename Arithmetic>
std::string const& CompiledJaniModel<Arithmetic>::getActionName(uint64_t actionIndex) const {
    return model->getAction(actionIndex).getName();
}

template<typename Arithmetic>
std::string CompiledJaniModel<Arithmetic>::getLanguageName() const {
    return "JANI";
}

template<typename Arithmetic>
std::shared_ptr<storm::storage::sparse::ChoiceOrigins> CompiledJaniModel<Arithmetic>::createChoiceOrigins(
    std::vector<uint64_t>&& identifiers, std::vector<std::vector<uint64_t>> const& identifierToEdges) const {
    using storm::storage::sparse::JaniChoiceOrigins;
    std::vector<JaniChoiceOrigins::EdgeIndexSet> identifierToEdgeIndexSet(identifierToEdges.size());
    for (uint64_t id = 0; id < identifierToEdges.size(); ++id) {
        identifierToEdgeIndexSet[id].insert(boost::container::ordered_unique_range, identifierToEdges[id].begin(), identifierToEdges[id].end());
    }
    return std::make_shared<JaniChoiceOrigins>(model, std::vector<uint_fast64_t>(identifiers.begin(), identifiers.end()), std::move(identifierToEdgeIndexSet));
}

template class CompiledJaniModel<DefaultArithmetic>;
template class CompiledJaniModel<ExactArithmetic>;

}  // namespace storm::builder::sparsemodel
