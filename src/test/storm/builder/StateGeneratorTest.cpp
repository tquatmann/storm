#include "storm-config.h"
#include "test/storm_gtest.h"

#include <deque>
#include <map>

#include "storm-parsers/api/storm-parsers.h"
#include "storm-parsers/parser/PrismParser.h"
#include "storm/adapters/JsonAdapter.h"
#include "storm/builder/sparsemodel/StateGenerator.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/generator/PrismNextStateGenerator.h"
#include "storm/simulator/PrismProgramSimulator.h"

namespace {

using storm::builder::sparsemodel::StateGenerator;
using LegacyGenerator = storm::generator::PrismNextStateGenerator<double, uint32_t>;
using storm::generator::CompressedState;

storm::prism::Program getProgram(std::string const& file, std::string const& constants = "") {
    return storm::parser::PrismParser::parse(STORM_TEST_RESOURCES_DIR "/" + file, true).preprocess(constants);
}

bool equalChoices(storm::generator::Choice<double> const& a, storm::generator::Choice<double> const& b, uint64_t numberOfRewardModels) {
    auto near = [](double x, double y) { return std::abs(x - y) <= 1e-12; };
    auto getLabels = [](auto const& choice) { return choice.hasLabels() ? choice.getLabels() : std::set<std::string>(); };
    auto getRewards = [&](auto const& choice) {
        auto rewards = choice.getRewards();
        rewards.resize(numberOfRewardModels, 0.0);  // The legacy generator does not provide rewards if all of them are zero
        return rewards;
    };
    auto const rewardsA = getRewards(a), rewardsB = getRewards(b);
    return a.getActionIndex() == b.getActionIndex() && a.isMarkovian() == b.isMarkovian() && a.hasPlayerIndex() == b.hasPlayerIndex() &&
           (!a.hasPlayerIndex() || a.getPlayerIndex() == b.getPlayerIndex()) && getLabels(a) == getLabels(b) && a.size() == b.size() &&
           std::equal(a.begin(), a.end(), b.begin(), [&](auto const& x, auto const& y) { return x.first == y.first && near(x.second, y.second); }) &&
           std::equal(rewardsA.begin(), rewardsA.end(), rewardsB.begin(), near);
}

/// Explores the full state space and compares the behavior of each state with the one computed by the legacy generator.
void compareWithLegacyGenerator(storm::prism::Program const& program, storm::builder::BuilderOptions const& options, uint64_t expectedNumberOfStates) {
    LegacyGenerator legacy(program, options);
    StateGenerator generator(program, options);
    auto const& variableInformation = legacy.getVariableInformation();

    std::map<CompressedState, uint32_t> legacyIds;
    std::vector<CompressedState> legacyStates;
    auto legacyStateToId = [&](CompressedState const& state) {
        auto [it, isNew] = legacyIds.try_emplace(state, legacyStates.size());
        if (isNew) {
            legacyStates.push_back(state);
        }
        return it->second;
    };
    // Uses the same ids for the same states
    std::map<uint32_t, std::vector<uint64_t>> states;
    auto stateToId = [&](uint64_t const* state) {
        auto const id = legacyStateToId(storm::generator::packStateFromValuation(generator.toValuation(state), variableInformation, true));
        states.try_emplace(id, state, state + generator.getNumberOfWords());
        return id;
    };

    std::set<uint32_t> legacyInitialStates, initialStates;
    for (auto const id : legacy.getInitialStates(legacyStateToId)) {
        legacyInitialStates.insert(id);
    }
    generator.enumerateInitialStates([&](uint64_t const* state) { initialStates.insert(stateToId(state)); });
    ASSERT_EQ(legacyInitialStates, initialStates);

    auto const rewardModelNames = generator.getRewardModelNames();
    ASSERT_EQ(legacy.getNumberOfRewardModels(), rewardModelNames.size());
    for (uint64_t i = 0; i < rewardModelNames.size(); ++i) {
        EXPECT_EQ(legacy.getRewardModelInformation(i).getName(), rewardModelNames[i]);
    }
    std::vector<uint64_t> labelPredicates;
    for (auto const& label : program.getLabels()) {
        labelPredicates.push_back(generator.addPredicate(label.getStatePredicateExpression()));
    }

    for (uint32_t id = 0; id < legacyStates.size(); ++id) {
        CompressedState const legacyState = legacyStates[id];
        legacy.load(legacyState);
        auto const& expected = legacy.expand(legacyStateToId);
        ASSERT_TRUE(states.contains(id));
        auto const state = states.at(id);
        auto const& actual = generator.expand(state.data(), stateToId);

        EXPECT_EQ(state, generator.fromValuation(storm::generator::unpackStateIntoValuation(legacyState, variableInformation, program.getManager())));
        EXPECT_EQ(legacy.currentStateToJson(false), generator.toJson(state.data(), false));
        EXPECT_EQ(legacy.currentStateToJson(true), generator.toJson(state.data(), true));
        for (uint64_t i = 0; i < labelPredicates.size(); ++i) {
            EXPECT_EQ(legacy.satisfies(program.getLabels()[i].getStatePredicateExpression()), generator.satisfies(state.data(), labelPredicates[i]));
        }

        ASSERT_EQ(expected.wasExpanded(), actual.wasExpanded());
        ASSERT_EQ(expected.getStateRewards(), actual.getStateRewards());
        ASSERT_EQ(expected.getNumberOfChoices(), actual.getNumberOfChoices());
        // For Markov automata, the legacy generator might change the order of the choices.
        bool const sameOrder = program.getModelType() != storm::prism::Program::ModelType::MA;
        std::set<uint64_t> matchedChoices;
        for (uint64_t c = 0; c < expected.getNumberOfChoices(); ++c) {
            bool found = false;
            for (uint64_t d = sameOrder ? c : 0; d < (sameOrder ? c + 1 : actual.getNumberOfChoices()) && !found; ++d) {
                if (!matchedChoices.contains(d) && equalChoices(expected.getChoices()[c], actual.getChoices()[d], rewardModelNames.size())) {
                    matchedChoices.insert(d);
                    found = true;
                }
            }
            EXPECT_TRUE(found) << "No match for choice " << c << " in state " << legacy.stateToString(legacyState);
        }
    }
    EXPECT_EQ(expectedNumberOfStates, legacyStates.size());
    EXPECT_EQ(expectedNumberOfStates, states.size());
}

storm::builder::BuilderOptions getOptions() {
    storm::builder::BuilderOptions options(true, true);
    options.setBuildChoiceLabels(true);
    return options;
}

class StateGeneratorTest : public ::testing::Test {
   protected:
    void SetUp() override {
#ifndef STORM_HAVE_SMT_SOLVER
        GTEST_SKIP() << "No SMT solver available.";
#endif
    }
};

TEST_F(StateGeneratorTest, CompareWithLegacyGenerator) {
    std::vector<std::tuple<std::string, std::string, uint64_t>> const models = {
        {"dtmc/die.pm", "", 13},           {"dtmc/brp-16-2.pm", "", 677},  {"mdp/two_dice.nm", "", 169},        {"mdp/coin2-2.nm", "", 272},
        {"mdp/csma2-2.nm", "", 1038},      {"ctmc/cluster2.sm", "", 276},  {"ctmc/embedded2.sm", "", 3478},     {"ma/server.ma", "", 6},
        {"ma/stream2.ma", "", 12},         {"ma/hybrid_states.ma", "", 5}, {"pomdp/maze2.prism", "sl=0.4", 15}, {"pomdp/refuel.prism", "N=4", 63},
        {"smg/action_labels.prism", "", 3}};
    for (auto const& [file, constants, states] : models) {
        SCOPED_TRACE(file);
        compareWithLegacyGenerator(getProgram(file, constants), getOptions(), states);
    }
}

TEST_F(StateGeneratorTest, TerminalStates) {
    auto options = getOptions();
    options.addTerminalLabel("done", true);
    compareWithLegacyGenerator(getProgram("dtmc/die.pm"), options, 13);
    auto const program = getProgram("mdp/two_dice.nm");
    options.clearTerminalStates();
    options.addTerminalExpression(program.getManager().getVariable("s1") > program.getManager().integer(2), true);
    LegacyGenerator legacy(program, options);
    StateGenerator generator(program, options);
    std::vector<uint64_t> state;
    generator.enumerateInitialStates([&](uint64_t const* s) { state.assign(s, s + generator.getNumberOfWords()); });
    auto valuation = generator.toValuation(state.data());
    valuation.setIntegerValue(program.getManager().getVariable("s1"), 3);
    auto const& behavior = generator.expand(generator.fromValuation(valuation).data(), [](uint64_t const*) { return 0; });
    EXPECT_FALSE(behavior.wasExpanded());
    EXPECT_TRUE(behavior.empty());
    valuation.setIntegerValue(program.getManager().getVariable("s1"), 8);
    STORM_SILENT_EXPECT_THROW(generator.fromValuation(valuation), storm::exceptions::InvalidArgumentException);
}

TEST_F(StateGeneratorTest, Simulator) {
    // The simulator visits the same states and collects the same rewards as a simulation that is based on the legacy generator.
    auto const program = getProgram("mdp/csma2-2.nm");
    auto const options = getOptions();
    storm::simulator::DiscreteTimePrismProgramSimulator<double> simulator(program, options);
    simulator.setSeed(5);
    LegacyGenerator legacy(program, options);
    storm::utility::RandomProbabilityGenerator<double> random(5);
    std::vector<CompressedState> states;
    auto stateToId = [&states](CompressedState const& state) {
        auto it = std::find(states.begin(), states.end(), state);
        if (it == states.end()) {
            states.push_back(state);
            return static_cast<uint32_t>(states.size() - 1);
        }
        return static_cast<uint32_t>(it - states.begin());
    };
    CompressedState current = [&]() {
        auto const id = legacy.getInitialStates(stateToId).front();
        return states[id];
    }();
    std::vector<double> rewards(legacy.getNumberOfRewardModels(), 0.0);
    for (uint64_t step = 0; step < 300; ++step) {
        ASSERT_EQ(current, simulator.getCurrentState());
        legacy.load(current);
        EXPECT_EQ(legacy.stateToString(current), simulator.getCurrentStateString());
        auto const behavior = legacy.expand(stateToId);
        for (uint64_t i = 0; i < rewards.size(); ++i) {
            EXPECT_NEAR(rewards[i] + behavior.getStateRewards()[i], simulator.getLastRewards()[i], 1e-12);
        }
        ASSERT_EQ(behavior.getNumberOfChoices(), simulator.getChoices().size());
        EXPECT_EQ(behavior.empty(), simulator.getChoices().empty());
        if (behavior.empty()) {
            EXPECT_TRUE(simulator.isSinkState());
            break;
        }
        uint64_t const choice = step % behavior.getNumberOfChoices();
        rewards = behavior.getChoices()[choice].getRewards();
        current = CompressedState(states[behavior.getChoices()[choice].sampleFromDistribution(random.random())]);
        states.clear();
        simulator.step(choice);
    }
    // Go to a given state
    EXPECT_TRUE(simulator.resetToInitial());
    auto const valuation = simulator.getCurrentStateAsValuation();
    auto const initialState = simulator.getCurrentState();
    simulator.step(0);
    simulator.step(0);
    auto const otherState = simulator.getCurrentState();
    EXPECT_NE(initialState, otherState);
    EXPECT_TRUE(simulator.resetToState(valuation));
    EXPECT_EQ(initialState, simulator.getCurrentState());
    EXPECT_TRUE(simulator.resetToState(otherState));
    EXPECT_EQ(otherState, simulator.getCurrentState());
}

}  // namespace
