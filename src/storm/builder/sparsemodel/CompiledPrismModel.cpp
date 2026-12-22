#include "storm/builder/sparsemodel/CompiledPrismModel.h"

#include <algorithm>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/expressions/VariableExpression.h"
#include "storm/storage/BoostTypes.h"
#include "storm/storage/sparse/PrismChoiceOrigins.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

template<typename Arithmetic>
CompiledPrismModel<Arithmetic>::CompiledPrismModel(storm::prism::Program const& originalProgram, storm::builder::BuilderOptions const& options,
                                                   NumberDomain numberDomain)
    : CompiledModel<Arithmetic>(numberDomain), program(std::make_shared<storm::prism::Program const>(originalProgram.substituteConstantsFormulas())) {
    if (numberDomain == NumberDomain::RationalFunctions) {
        STORM_LOG_THROW(program->undefinedConstantsAreGraphPreserving(), storm::exceptions::InvalidArgumentException,
                        "The program contains undefined constants that appear in some places other than update probabilities and reward value expressions, "
                        "which is not admitted. Undefined constants are: "
                            << program->getUndefinedConstantsAsString() << ".");
        std::set<storm::expressions::Variable> parameters;
        for (auto const& constant : program->getUndefinedConstants()) {
            parameters.insert(constant.get().getExpressionVariable());
        }
        this->setParameters(parameters);
    } else {
        STORM_LOG_THROW(!program->hasUndefinedConstants(), storm::exceptions::InvalidArgumentException,
                        "Program still contains these undefined constants: " << program->getUndefinedConstantsAsString() << ".");
    }
    STORM_LOG_THROW(!program->specifiesSystemComposition(), storm::exceptions::WrongFormatException,
                    "The sparse model builder does not support custom system compositions.");
    STORM_LOG_THROW(numberDomain == NumberDomain::Intervals || !program->hasIntervalUpdates(), storm::exceptions::WrongFormatException,
                    "The program contains interval updates, which are not supported by the chosen value type.");
    using ModelType = storm::prism::Program::ModelType;
    switch (program->getModelType()) {
        case ModelType::DTMC:
            this->kind = ModelKind::Dtmc;
            break;
        case ModelType::CTMC:
            this->kind = ModelKind::Ctmc;
            break;
        case ModelType::MDP:
            this->kind = ModelKind::Mdp;
            break;
        case ModelType::MA:
            this->kind = ModelKind::Ma;
            break;
        case ModelType::POMDP:
            this->kind = ModelKind::Pomdp;
            break;
        case ModelType::SMG:
            this->kind = ModelKind::Smg;
            break;
        default:
            STORM_LOG_THROW(false, storm::exceptions::NotSupportedException,
                            "The model type " << program->getModelType() << " is not supported by the sparse model builder.");
    }
    this->hasLocations = false;
    this->ratesAtDestinations = true;
    this->setOptions(options);
    createLayoutAndInitialStates(options);
    compileModules();
    compileRewards(options);
    compileLabelsAndTerminals(options);
    if (this->kind == ModelKind::Pomdp) {
        compileObservations();
    }
    if (this->kind == ModelKind::Smg) {
        this->playerNameToIndex = program->getPlayerNameToIndexMapping();
    }
    this->finalize();
}

template<typename Arithmetic>
bool CompiledPrismModel<Arithmetic>::canHandle(storm::prism::Program const& program, NumberDomain numberDomain) {
    using ModelType = storm::prism::Program::ModelType;
    auto const type = program.getModelType();
    return (type == ModelType::DTMC || type == ModelType::CTMC || type == ModelType::MDP || type == ModelType::MA || type == ModelType::POMDP ||
            type == ModelType::SMG) &&
           !program.specifiesSystemComposition() && (numberDomain == NumberDomain::Intervals || !program.hasIntervalUpdates());
}

template<typename Arithmetic>
void CompiledPrismModel<Arithmetic>::createLayoutAndInitialStates(storm::builder::BuilderOptions const& options) {
    StateLayoutBuilder layoutBuilder(getManager(), options.getReservedBitsForUnboundedVariables());
    if (this->addOutOfBoundsState) {
        layoutBuilder.addOutOfBoundsVariable();
    }
    auto addVariables = [&layoutBuilder](std::vector<storm::prism::BooleanVariable> const& booleanVariables,
                                         std::vector<storm::prism::IntegerVariable> const& integerVariables) {
        for (auto const& v : booleanVariables) {
            layoutBuilder.addBooleanVariable(v.getExpressionVariable(), v.isObservable());
        }
        for (auto const& v : integerVariables) {
            std::optional<int64_t> lower, upper;
            if (v.hasLowerBoundExpression()) {
                lower = v.getLowerBoundExpression().evaluateAsInt();
            }
            if (v.hasUpperBoundExpression()) {
                upper = v.getUpperBoundExpression().evaluateAsInt();
            }
            layoutBuilder.addIntegerVariable(v.getExpressionVariable(), lower, upper, v.isObservable());
        }
    };
    addVariables(program->getGlobalBooleanVariables(), program->getGlobalIntegerVariables());
    for (auto const& module : program->getModules()) {
        STORM_LOG_THROW(module.getNumberOfClockVariables() == 0, storm::exceptions::NotSupportedException,
                        "Module '" << module.getName() << "' has clock variables, which are not supported by the sparse model builder.");
        addVariables(module.getBooleanVariables(), module.getIntegerVariables());
    }
    this->setLayout(layoutBuilder.build());

    bool const hasInitialConstruct = program->hasInitialConstruct();
    auto addInitialVariables = [this, hasInitialConstruct](auto const& variables, ValueKind valueKind) {
        for (auto const& v : variables) {
            uint64_t const index = this->getLayout().getVariableIndex(v.getExpressionVariable()).value();
            std::optional<int64_t> value;
            if (!hasInitialConstruct) {
                if (v.hasInitialValue()) {
                    value = Arithmetic::toInt(
                        this->evaluateConstantExpression(v.getInitialValueExpression(), valueKind, "initial value of variable '" + v.getName() + "'"));
                } else {
                    // PRISM's default is the smallest value (or false)
                    value = this->getLayout().hasDeclaredBounds(index) ? this->getLayout().getVariable(index).lower : 0;
                }
            }
            this->initialVariables.push_back({index, value});
        }
    };
    addInitialVariables(program->getGlobalBooleanVariables(), ValueKind::Bool);
    addInitialVariables(program->getGlobalIntegerVariables(), ValueKind::Int);
    for (auto const& module : program->getModules()) {
        addInitialVariables(module.getBooleanVariables(), ValueKind::Bool);
        addInitialVariables(module.getIntegerVariables(), ValueKind::Int);
    }
    if (hasInitialConstruct && !program->getInitialStatesExpression().isTrue()) {
        this->initialStatesRestriction = program->getInitialStatesExpression();
    }
}

template<typename Arithmetic>
std::vector<storm::expressions::Expression> CompiledPrismModel<Arithmetic>::getInitialStateConstraints() const {
    auto result = program->getAllRangeExpressions();
    result.push_back(program->getInitialStatesExpression());
    return result;
}

template<typename Arithmetic>
void CompiledPrismModel<Arithmetic>::compileModules() {
    bool const isGame = this->kind == ModelKind::Smg;
    std::vector<storm::storage::PlayerIndex> moduleToPlayer;
    std::map<uint_fast64_t, storm::storage::PlayerIndex> actionToPlayer;
    if (isGame) {
        moduleToPlayer = program->buildModuleIndexToPlayerIndexMap();
        actionToPlayer = program->buildActionIndexToPlayerIndexMap();
    }

    auto const& synchronizingCommands = program->getPossiblySynchronizingCommands();
    std::map<std::pair<uint64_t, uint64_t>, std::vector<uint32_t>> synchronizingEdges;  // (module, action) -> edges
    for (uint64_t i = 0; i < program->getNumberOfModules(); ++i) {
        auto const& module = program->getModule(i);
        CompiledAutomaton automaton;
        automaton.name = module.getName();
        automaton.locationVariable = 0;
        automaton.locationTransientOffsets.assign(2, static_cast<uint32_t>(this->assignments.size()));  // no transient assignments
        this->automata.push_back(std::move(automaton));

        std::vector<uint32_t> independentEdges;
        for (auto const& command : module.getCommands()) {
            CompiledEdge edge;
            edge.automaton = static_cast<uint32_t>(i);
            edge.actionIndex = command.getActionIndex();
            edge.originEncoding = command.getGlobalIndex();
            edge.hasRate = this->kind == ModelKind::Ctmc || (this->kind == ModelKind::Ma && command.isMarkovian());
            if (isGame) {
                edge.player = command.isLabeled() ? actionToPlayer.at(command.getActionIndex()) : moduleToPlayer.at(i);
            }
            edge.destinationsBegin = static_cast<uint32_t>(this->destinations.size());
            for (auto const& update : command.getUpdates()) {
                if (update.isLikelihoodInterval()) {
                    auto const& [lower, upper] = update.getLikelihoodExpressionInterval();
                    this->beginDestination(0, this->compileInterval(lower, upper));
                } else {
                    this->beginDestination(0, this->compileNumber(update.getLikelihoodExpression()));
                }
                for (auto const& assignment : update.getAssignments()) {
                    this->addAssignment(assignment.getVariable(), assignment.getExpression());
                }
                this->endDestination();
            }
            uint32_t const edgeIndex = this->addEdge(std::move(edge), command.getGuardExpression());
            if (synchronizingCommands.get(command.getGlobalIndex())) {
                synchronizingEdges[{i, command.getActionIndex()}].push_back(edgeIndex);
            } else {
                independentEdges.push_back(edgeIndex);
            }
        }
        if (auto index = this->addActionEdges(i, 1, independentEdges)) {
            this->independentActionEdges.push_back(*index);
        }
    }

    for (auto const action : program->getSynchronizingActionIndices()) {
        std::vector<uint32_t> participants;
        bool feasible = true;
        for (uint64_t i = 0; i < program->getNumberOfModules() && feasible; ++i) {
            if (!program->getModule(i).hasActionIndex(action)) {
                continue;  // the module does not take part in this synchronization
            }
            std::optional<uint32_t> index;
            if (auto it = synchronizingEdges.find({i, action}); it != synchronizingEdges.end()) {
                index = this->addActionEdges(i, 1, it->second);
            }
            if (index) {
                participants.push_back(*index);
            } else {
                feasible = false;  // the module blocks the action since the action is in its alphabet, but there is no command.
            }
        }
        if (feasible && !participants.empty()) {
            this->addSyncVector(action, std::move(participants), isGame ? actionToPlayer.at(action) : storm::storage::INVALID_PLAYER_INDEX);
        }
    }
    this->createSyncVectorCandidates();
}

template<typename Arithmetic>
void CompiledPrismModel<Arithmetic>::compileRewards(storm::builder::BuilderOptions const& options) {
    std::vector<std::reference_wrapper<storm::prism::RewardModel const>> selectedRewardModels;
    if (options.isBuildAllRewardModelsSet()) {
        selectedRewardModels.assign(program->getRewardModels().begin(), program->getRewardModels().end());
    } else {
        for (auto const& name : options.getRewardModelNames()) {
            if (program->hasRewardModel(name)) {
                selectedRewardModels.push_back(program->getRewardModel(name));
            } else {
                STORM_LOG_THROW(name.empty(), storm::exceptions::InvalidArgumentException, "Cannot build unknown reward model '" << name << "'.");
                STORM_LOG_THROW(program->getNumberOfRewardModels() == 1, storm::exceptions::InvalidArgumentException,
                                "Reference to standard reward model is ambiguous.");
            }
        }
        // The empty name refers to the only reward model
        if (selectedRewardModels.empty() && !options.getRewardModelNames().empty()) {
            selectedRewardModels.push_back(program->getRewardModel(0));
        }
    }

    // Adds "predicate ? value : 0" to the given sum
    auto addReward = [this](storm::expressions::Expression& sum, storm::expressions::Expression const& predicate, storm::expressions::Expression const& value) {
        auto const reward = predicate.isTrue() ? value : storm::expressions::ite(predicate, value, getManager().rational(0.0));
        sum = sum.isInitialized() ? sum + reward : reward;
    };
    for (auto const& rewardModelRef : selectedRewardModels) {
        auto const& rewardModel = rewardModelRef.get();
        STORM_LOG_THROW(!rewardModel.hasTransitionRewards(), storm::exceptions::NotSupportedException, "Unable to treat transition rewards.");
        CompiledRewardModel compiled;
        compiled.name = rewardModel.getName();
        if (rewardModel.hasStateRewards()) {
            storm::expressions::Expression sum;
            for (auto const& reward : rewardModel.getStateRewards()) {
                addReward(sum, reward.getStatePredicateExpression(), reward.getRewardValueExpression());
            }
            compiled.stateReward = this->compileNumber(sum);
        }
        if (rewardModel.hasStateActionRewards()) {
            std::vector<storm::expressions::Expression> sums;
            for (auto const& reward : rewardModel.getStateActionRewards()) {
                if (reward.getActionIndex() >= sums.size()) {
                    sums.resize(reward.getActionIndex() + 1);
                }
                addReward(sums[reward.getActionIndex()], reward.getStatePredicateExpression(), reward.getRewardValueExpression());
            }
            compiled.actionRewards.emplace(sums.size());
            for (uint64_t action = 0; action < sums.size(); ++action) {
                if (sums[action].isInitialized()) {
                    (*compiled.actionRewards)[action] = this->compileNumber(sums[action]);
                }
            }
        }
        this->addRewardModel(std::move(compiled));
    }
}

template<typename Arithmetic>
void CompiledPrismModel<Arithmetic>::compileLabelsAndTerminals(storm::builder::BuilderOptions const& options) {
    std::vector<std::pair<std::string, storm::expressions::Expression>> labelExpressions;
    if (options.isBuildAllLabelsSet()) {
        for (auto const& label : program->getLabels()) {
            labelExpressions.emplace_back(label.getName(), label.getStatePredicateExpression());
        }
    } else {
        for (auto const& name : options.getLabelNames()) {
            if (program->hasLabel(name)) {
                labelExpressions.emplace_back(name, program->getLabelExpression(name));
            } else {
                STORM_LOG_THROW(this->isSpecialLabel(name), storm::exceptions::InvalidArgumentException,
                                "Cannot build labeling for unknown label '" << name << "'.");
            }
        }
    }
    labelExpressions.insert(labelExpressions.end(), options.getExpressionLabels().begin(), options.getExpressionLabels().end());
    this->compileLabels(std::move(labelExpressions));

    for (auto const& [labelOrExpression, value] : options.getTerminalStates()) {
        if (labelOrExpression.isExpression()) {
            this->terminalStates.emplace_back(this->compileExpression(labelOrExpression.getExpression(), ValueKind::Bool), value);
        } else if (program->hasLabel(labelOrExpression.getLabel())) {
            this->terminalStates.emplace_back(this->compileExpression(program->getLabelExpression(labelOrExpression.getLabel()), ValueKind::Bool), value);
        } else {
            STORM_LOG_THROW(this->isSpecialLabel(labelOrExpression.getLabel()), storm::exceptions::InvalidArgumentException,
                            "Terminal states refer to illegal label '" << labelOrExpression.getLabel() << "'.");
        }
    }
}

template<typename Arithmetic>
void CompiledPrismModel<Arithmetic>::compileObservations() {
    auto const programVariables = program->getAllExpressionVariables(false);
    for (auto const& observationLabel : program->getObservationLabels()) {
        auto const& expression = observationLabel.getStatePredicateExpression();
        CompiledObservation observation;
        observation.name = observationLabel.getName();
        observation.expression = this->compileExpression(expression, std::nullopt);
        // Do not use the type of the expression: x/2 has an integer type although its values might not be integral.
        storm::expressions::Type const type =
            observation.expression.kind == ValueKind::Bool
                ? getManager().getBooleanType()
                : (observation.expression.kind == ValueKind::Int ? getManager().getIntegerType() : getManager().getRationalType());
        if (this->buildObservationValuations) {
            auto const& name = observationLabel.getName();
            if (getManager().hasVariable(name)) {
                // The name is already known, e.g. because it also refers to a variable or a formula or because the same program has been built before.
                // This is unproblematic if the types match and if the name is not used for a variable with possibly different values.
                observation.variable = getManager().getVariable(name);
                bool const isSameVariable =
                    expression.isVariable() && expression.getBaseExpression().asVariableExpression().getVariable() == observation.variable;
                bool const isOtherVariable = !isSameVariable && programVariables.contains(observation.variable);
                STORM_LOG_THROW(
                    !isOtherVariable, storm::exceptions::NotSupportedException,
                    "Observation valuations are not supported since the name of the observation '" << name << "' also refers to a different variable.");
                STORM_LOG_THROW(observation.variable.getType() == type, storm::exceptions::NotSupportedException,
                                "Observation valuations are not supported since the name of the observation '"
                                    << name << "' also refers to a variable or formula of type " << observation.variable.getType() << " instead of " << type
                                    << ".");
            } else {
                observation.variable = getManager().declareVariable(name, type);
            }
        }
        this->observations.push_back(std::move(observation));
    }
}

template<typename Arithmetic>
storm::expressions::ExpressionManager& CompiledPrismModel<Arithmetic>::getManager() const {
    return program->getManager();
}

template<typename Arithmetic>
std::string const& CompiledPrismModel<Arithmetic>::getActionName(uint64_t actionIndex) const {
    return program->getActionName(actionIndex);
}

template<typename Arithmetic>
std::string CompiledPrismModel<Arithmetic>::getLanguageName() const {
    return "PRISM";
}

template<typename Arithmetic>
std::shared_ptr<storm::storage::sparse::ChoiceOrigins> CompiledPrismModel<Arithmetic>::createChoiceOrigins(
    std::vector<uint64_t>&& identifiers, std::vector<std::vector<uint64_t>> const& identifierToEdges) const {
    using storm::storage::sparse::PrismChoiceOrigins;
    std::vector<PrismChoiceOrigins::CommandSet> identifierToCommandSet(identifierToEdges.size());
    for (uint64_t id = 0; id < identifierToEdges.size(); ++id) {
        identifierToCommandSet[id].insert(boost::container::ordered_unique_range, identifierToEdges[id].begin(), identifierToEdges[id].end());
    }
    return std::make_shared<PrismChoiceOrigins>(program, std::vector<uint_fast64_t>(identifiers.begin(), identifiers.end()), std::move(identifierToCommandSet));
}

template class CompiledPrismModel<DefaultArithmetic>;
template class CompiledPrismModel<ExactArithmetic>;

}  // namespace storm::builder::sparsemodel
