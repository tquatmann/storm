#include "storm/builder/sparsemodel/StateGenerator.h"

#include <map>

#include "storm/adapters/JsonAdapter.h"
#include "storm/builder/sparsemodel/CompiledJaniModel.h"
#include "storm/builder/sparsemodel/CompiledPrismModel.h"
#include "storm/builder/sparsemodel/StateExpander.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/storage/BoostTypes.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

struct StateGenerator::Implementation {
    using Arithmetic = DefaultArithmetic;
    using Model = CompiledModel<Arithmetic>;
    using Substitution = std::map<storm::expressions::Variable, storm::expressions::Expression>;

    struct Predicate {
        ExpressionCode<Arithmetic> code;
        CompiledExpression expression;
        std::unique_ptr<CompiledExpressionEvaluator<Arithmetic>> evaluator;
    };

    Implementation(std::unique_ptr<Model>&& compiledModel, Substitution&& constantsSubstitution, bool addChoiceLabels)
        : model(std::move(compiledModel)),
          constantsSubstitution(std::move(constantsSubstitution)),
          expander(*model),
          evaluator(model->expressionCode),
          defaultTransients(*model),
          stateTransients(*model),
          addChoiceLabels(addChoiceLabels) {
        segment.init(expander.getNumberOfStateRewardModels(), expander.getNumberOfActionRewardModels(), expander.getNumberOfLabelWords());
    }

    std::unique_ptr<Model> const model;
    Substitution const constantsSubstitution;  // maps the constants (and formulas) of the model to their definition
    StateExpander<Arithmetic, double, 0> expander;
    CompiledExpressionEvaluator<Arithmetic> evaluator;
    TransientValues<Arithmetic, double> const defaultTransients;
    TransientValues<Arithmetic, double> stateTransients;
    bool const addChoiceLabels;
    MatrixSegment<double> segment;
    Behavior behavior;
    std::vector<std::unique_ptr<Predicate>> predicates;
};

namespace {
std::unique_ptr<CompiledModel<DefaultArithmetic>> compile(storm::languages::SymbolicModelDescription const& model, storm::builder::BuilderOptions options) {
    options.setBuildChoiceLabels(true);  // needed to retrieve the actions of the choices
    options.setBuildAllLabels(false);
    if (model.isJaniModel()) {
        return std::make_unique<CompiledJaniModel<DefaultArithmetic>>(model.asJaniModel(), options);
    }
    STORM_LOG_THROW(model.isPrismProgram(), storm::exceptions::NotSupportedException, "Can not generate states for this model description.");
    return std::make_unique<CompiledPrismModel<DefaultArithmetic>>(model.asPrismProgram(), options);
}
}  // namespace

StateGenerator::StateGenerator(storm::languages::SymbolicModelDescription const& model, storm::builder::BuilderOptions const& options)
    : implementation(std::make_unique<Implementation>(
          compile(model, options),
          model.isJaniModel() ? model.asJaniModel().getConstantsSubstitution() : model.asPrismProgram().getConstantsFormulasSubstitution(),
          options.isBuildChoiceLabelsSet())) {
    // Intentionally left empty
}

StateGenerator::~StateGenerator() = default;

uint64_t StateGenerator::getNumberOfWords() const {
    return implementation->model->getLayout().getNumberOfWords();
}

std::vector<std::string> StateGenerator::getRewardModelNames() const {
    std::vector<std::string> result;
    for (auto const& rewardModel : implementation->model->rewardModels) {
        result.push_back(rewardModel.name);
    }
    return result;
}

void StateGenerator::enumerateInitialStates(std::function<void(uint64_t const*)> const& callback) const {
    implementation->model->enumerateInitialStates(callback);
}

StateGenerator::Behavior const& StateGenerator::expand(uint64_t const* state, StateToId const& stateToId) {
    auto const& model = *implementation->model;
    auto& segment = implementation->segment;
    auto& behavior = implementation->behavior;
    segment.clear();
    behavior.clear();
    // The id of the state is only relevant if there might be artificial self-loops at terminal states.
    bool const mightHaveSelfLoops = model.kind == ModelKind::Pomdp && !model.terminalStates.empty();
    implementation->expander.explore(mightHaveSelfLoops ? stateToId(state) : 0, state, segment, stateToId);

    uint64_t const numRewardModels = model.rewardModels.size();
    std::vector<double> stateRewards(numRewardModels, 0.0);
    auto const& stateRewardModels = implementation->expander.getStateRewardModels();
    for (uint64_t k = 0; k < stateRewardModels.size(); ++k) {
        stateRewards[stateRewardModels[k]] = segment.stateRewards[k].front();
    }
    behavior.addStateRewards(std::move(stateRewards));

    uint8_t const flags = segment.stateFlags.front();
    if (flags & stateflags::Terminal) {
        return behavior;
    }
    behavior.setExpanded();
    if (flags & stateflags::Deadlock) {
        return behavior;
    }
    uint64_t const numRows = segment.getNumberOfRows();
    auto getRange = [numRows](auto const& begins, auto const& pool, uint64_t row) {
        return std::make_pair(pool.begin() + begins[row], row + 1 < numRows ? pool.begin() + begins[row + 1] : pool.end());
    };
    auto const& actionRewardModels = implementation->expander.getActionRewardModels();
    for (uint64_t row = 0; row < numRows; ++row) {
        auto const [actionsBegin, actionsEnd] = getRange(segment.choiceLabelBegin, segment.choiceLabelPool, row);
        // If several choices were merged, there is no unique action.
        bool const isMerged = row == 0 && implementation->expander.getNumberOfMergedChoices() > 1;
        uint64_t const action = !isMerged && actionsBegin != actionsEnd ? *actionsBegin : SilentActionIndex;
        auto& choice = behavior.startNewChoice(action, row == 0 && (flags & stateflags::Markovian));
        auto const [entriesBegin, entriesEnd] = getRange(segment.rowIndications, segment.entries, row);
        for (auto it = entriesBegin; it != entriesEnd; ++it) {
            choice.addProbability(static_cast<uint32_t>(it->getColumn()), it->getValue());
        }
        std::vector<double> rewards(numRewardModels, 0.0);
        for (uint64_t k = 0; k < actionRewardModels.size(); ++k) {
            rewards[actionRewardModels[k]] = segment.choiceRewards[k][row];
        }
        choice.addRewards(std::move(rewards));
        if (implementation->addChoiceLabels) {
            for (auto it = actionsBegin; it != actionsEnd; ++it) {
                choice.addLabel(model.getActionName(*it));
            }
        }
        if (model.buildChoiceOrigins) {
            auto const [originsBegin, originsEnd] = getRange(segment.choiceOriginBegin, segment.choiceOriginPool, row);
            choice.addOriginData(boost::any(storm::storage::FlatSet<uint_fast64_t>(originsBegin, originsEnd)));
        }
        if (model.kind == ModelKind::Smg) {
            choice.setPlayerIndex(segment.statePlayers.front());
        }
    }
    return behavior;
}

uint64_t StateGenerator::addPredicate(storm::expressions::Expression const& expression) {
    auto const& model = *implementation->model;
    auto predicate = std::make_unique<Implementation::Predicate>();
    ExpressionCompiler<DefaultArithmetic> compiler(predicate->code, model.getLayout(), model.transientVariables);
    predicate->expression = compiler.compile(expression.substitute(implementation->constantsSubstitution), ValueKind::Bool);
    predicate->evaluator = std::make_unique<CompiledExpressionEvaluator<DefaultArithmetic>>(predicate->code);
    implementation->predicates.push_back(std::move(predicate));
    return implementation->predicates.size() - 1;
}

bool StateGenerator::satisfies(uint64_t const* state, uint64_t predicate) const {
    auto const& model = *implementation->model;
    auto& p = *implementation->predicates[predicate];
    if (!model.hasLocationTransientAssignments || isOutOfBoundsState(state)) {
        return p.evaluator->evaluateBool(p.expression, {state, model.transientDefaults.data()});
    }
    // The values of transient variables are given by the current locations
    std::vector<uint32_t> locations;
    for (auto const& automaton : model.automata) {
        locations.push_back(static_cast<uint32_t>(model.getLayout().getVariable(automaton.locationVariable).read(state)));
    }
    computeStateTransients(model, implementation->evaluator, state, locations, implementation->defaultTransients, implementation->stateTransients);
    return p.evaluator->evaluateBool(p.expression, implementation->stateTransients.context(state));
}

storm::expressions::SimpleValuation StateGenerator::toValuation(uint64_t const* state) const {
    return implementation->model->toValuation(state);
}

std::vector<uint64_t> StateGenerator::fromValuation(storm::expressions::SimpleValuation const& valuation) const {
    auto const& layout = implementation->model->getLayout();
    std::vector<uint64_t> state(layout.getNumberOfWords(), 0);
    for (uint64_t i = 0; i < layout.getVariables().size(); ++i) {
        if (layout.getOutOfBoundsVariableIndex() == i) {
            continue;
        }
        auto const& variable = layout.getVariable(i);
        if (variable.encoding == PackedVariable::Encoding::Bool) {
            variable.write(state.data(), valuation.getBooleanValue(variable.variable) ? 1 : 0);
        } else {
            int64_t const value = valuation.getIntegerValue(variable.variable);
            STORM_LOG_THROW(variable.inBounds(value), storm::exceptions::InvalidArgumentException,
                            "The assignment leads to an out-of-bounds value (" << value << ") for the variable '" << variable.name() << "'.");
            variable.write(state.data(), value);
        }
    }
    return state;
}

bool StateGenerator::isOutOfBoundsState(uint64_t const* state) const {
    auto const& layout = implementation->model->getLayout();
    auto const index = layout.getOutOfBoundsVariableIndex();
    return index.has_value() && layout.getVariable(*index).read(state) != 0;
}

std::vector<uint64_t> StateGenerator::getOutOfBoundsState() const {
    auto state = implementation->expander.getOutOfBoundsState();
    state.resize(getNumberOfWords());
    return state;
}

storm::json<double> StateGenerator::toJson(uint64_t const* state, bool onlyObservable) const {
    auto const& model = *implementation->model;
    auto const& layout = model.getLayout();
    storm::json<double> result;
    for (uint64_t i = 0; i < layout.getVariables().size(); ++i) {
        if (layout.getOutOfBoundsVariableIndex() == i || (onlyObservable && !layout.isObservable(i))) {
            continue;
        }
        auto const& variable = layout.getVariable(i);
        if (variable.encoding == PackedVariable::Encoding::Bool) {
            result[variable.name()] = variable.read(state) != 0;
        } else {
            result[variable.name()] = variable.read(state);
        }
    }
    for (auto const& observation : model.observations) {
        EvaluationContext<DefaultArithmetic> const context{state, model.transientDefaults.data()};
        if (observation.expression.kind == ValueKind::Real) {
            result[observation.name] = implementation->evaluator.evaluateReal(observation.expression, context);
        } else {
            result[observation.name] = implementation->evaluator.evaluateInt(observation.expression, context);
        }
    }
    return result;
}

}  // namespace storm::builder::sparsemodel
