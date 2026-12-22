#include "storm-config.h"
#include "test/storm_gtest.h"

#include "storm-parsers/api/model_descriptions.h"
#include "storm-parsers/api/properties.h"
#include "storm-parsers/parser/PrismParser.h"
#include "storm/adapters/JsonAdapter.h"
#include "storm/api/storm.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/builder/ExplicitModelBuilder.h"
#include "storm/builder/sparsemodel/SparseModelBuilder.h"
#include "storm/exceptions/BaseException.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/OutOfRangeException.h"
#include "storm/generator/JaniNextStateGenerator.h"
#include "storm/generator/PrismNextStateGenerator.h"
#include "storm/languages/SymbolicModelDescription.h"
#include "storm/languages/jani/Model.h"
#include "storm/modelchecker/results/ExplicitQualitativeCheckResult.h"
#include "storm/modelchecker/results/QuantitativeCheckResult.h"
#include "storm/models/sparse/MarkovAutomaton.h"
#include "storm/models/sparse/Pomdp.h"
#include "storm/models/sparse/Smg.h"
#include "storm/models/sparse/StandardRewardModel.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/storage/sparse/PrismChoiceOrigins.h"
#include "storm/storage/valuations/ExpressionEvaluation.h"
#include "storm/storage/valuations/Valuations.h"
#include "storm/storage/valuations/ValuationsStorage.h"
#include "storm/utility/constants.h"
#include "storm/utility/vector.h"

namespace {

storm::jani::Model getJaniModelFromPrism(std::string const& path, std::string const& constants = "") {
    storm::languages::SymbolicModelDescription description = storm::parser::PrismParser::parse(STORM_TEST_RESOURCES_DIR "/" + path, true);
    if (!constants.empty()) {
        description = description.preprocess(constants);
    }
    return description.toJani().preprocess().asJaniModel();
}

storm::jani::Model getJaniModel(std::string const& path, std::string const& constants = "") {
    auto model = storm::api::parseJaniModel(STORM_TEST_RESOURCES_DIR "/" + path).first;
    if (!constants.empty()) {
        model = model.defineUndefinedConstants(storm::languages::parseConstantDefinitionString(model.getManager(), constants));
    }
    return model;
}

storm::builder::BuilderOptions fullOptions() {
    storm::builder::BuilderOptions options(true, true);  // all reward models and labels
    options.setBuildChoiceLabels(true);
    options.setBuildStateValuations(true);
    return options;
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildNew(storm::jani::Model const& model, storm::builder::BuilderOptions const& options,
                                                                    storm::builder::SparseModelBuilderSettings const& settings = {}) {
    return storm::builder::SparseModelBuilder<ValueType>(model, options, settings).build();
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildLegacy(storm::jani::Model const& model, storm::builder::BuilderOptions const& options) {
    return storm::builder::ExplicitModelBuilder<ValueType>(std::make_shared<storm::generator::JaniNextStateGenerator<ValueType>>(model, options)).build();
}

/// Order-independent fingerprint of a model: sizes, labels (with cardinalities), and reward sums.
template<typename ValueType>
void expectSimilar(storm::models::sparse::Model<ValueType> const& expected, storm::models::sparse::Model<ValueType> const& actual, std::string const& name) {
    ASSERT_EQ(expected.getType(), actual.getType()) << name;
    EXPECT_EQ(expected.getNumberOfStates(), actual.getNumberOfStates()) << name;
    EXPECT_EQ(expected.getNumberOfChoices(), actual.getNumberOfChoices()) << name;
    EXPECT_EQ(expected.getNumberOfTransitions(), actual.getNumberOfTransitions()) << name;
    for (auto const& label : expected.getStateLabeling().getLabels()) {
        ASSERT_TRUE(actual.getStateLabeling().containsLabel(label)) << name << " label " << label;
        EXPECT_EQ(expected.getStates(label).getNumberOfSetBits(), actual.getStates(label).getNumberOfSetBits()) << name << " label " << label;
    }
    for (auto const& [rewardModelName, rewardModel] : expected.getRewardModels()) {
        ASSERT_TRUE(actual.hasRewardModel(rewardModelName)) << name << " reward model " << rewardModelName;
        auto const& other = actual.getRewardModel(rewardModelName);
        EXPECT_EQ(rewardModel.hasStateRewards(), other.hasStateRewards()) << name;
        EXPECT_EQ(rewardModel.hasStateActionRewards(), other.hasStateActionRewards()) << name;
        if (rewardModel.hasStateActionRewards() && other.hasStateActionRewards()) {
            ValueType sumExpected = storm::utility::vector::sum_if(rewardModel.getStateActionRewardVector(),
                                                                   storm::storage::BitVector(expected.getNumberOfChoices(), true));
            ValueType sumActual =
                storm::utility::vector::sum_if(other.getStateActionRewardVector(), storm::storage::BitVector(actual.getNumberOfChoices(), true));
            EXPECT_NEAR(storm::utility::convertNumber<double>(sumExpected), storm::utility::convertNumber<double>(sumActual), 1e-6) << name;
        }
    }
    // Same row sums (probabilities/rates) as a multiset
    auto rowSums = [](storm::models::sparse::Model<ValueType> const& m) {
        std::vector<double> result;
        for (uint64_t row = 0; row < m.getTransitionMatrix().getRowCount(); ++row) {
            result.push_back(storm::utility::convertNumber<double>(m.getTransitionMatrix().getRowSum(row)));
        }
        std::sort(result.begin(), result.end());
        return result;
    };
    auto a = rowSums(expected), b = rowSums(actual);
    ASSERT_EQ(a.size(), b.size());
    for (uint64_t i = 0; i < a.size(); ++i) {
        EXPECT_NEAR(a[i], b[i], 1e-9) << name;
    }
}

storm::prism::Program getProgram(std::string const& path, std::string const& constants = "") {
    auto program = storm::parser::PrismParser::parse(STORM_TEST_RESOURCES_DIR "/" + path, true);
    return program.preprocess(constants);
}

/// Expects that the two models coincide up to the order of states and the order of the choices of a state. Requires state valuations.
template<typename ValueType>
void expectIsomorphic(storm::models::sparse::Model<ValueType> const& expected, storm::models::sparse::Model<ValueType> const& actual, std::string const& name) {
    SCOPED_TRACE(name);
    ASSERT_EQ(expected.getType(), actual.getType());
    ASSERT_EQ(expected.getNumberOfStates(), actual.getNumberOfStates());
    ASSERT_EQ(expected.getNumberOfChoices(), actual.getNumberOfChoices());
    ASSERT_EQ(expected.getNumberOfTransitions(), actual.getNumberOfTransitions());
    uint64_t const numStates = expected.getNumberOfStates();
    // Match the states
    std::map<std::string, uint64_t> valuationToState;
    for (uint64_t s = 0; s < numStates; ++s) {
        ASSERT_TRUE(valuationToState.emplace(expected.getStateValuations().toJson(s).dump(), s).second);
    }
    std::vector<uint64_t> toExpected(numStates);
    for (uint64_t s = 0; s < numStates; ++s) {
        auto it = valuationToState.find(actual.getStateValuations().toJson(s).dump());
        ASSERT_TRUE(it != valuationToState.end()) << "Unexpected state " << actual.getStateValuations().toString(s);
        toExpected[s] = it->second;
    }
    // Labels
    ASSERT_EQ(expected.getStateLabeling().getLabels(), actual.getStateLabeling().getLabels());
    for (uint64_t s = 0; s < numStates; ++s) {
        ASSERT_EQ(expected.getStateLabeling().getLabelsOfState(toExpected[s]), actual.getStateLabeling().getLabelsOfState(s));
    }
    // Choices with transitions, labels, origins, and rewards
    ASSERT_EQ(expected.getNumberOfRewardModels(), actual.getNumberOfRewardModels());
    for (auto const& [rewardModelName, rewardModel] : expected.getRewardModels()) {
        ASSERT_TRUE(actual.hasRewardModel(rewardModelName));
        ASSERT_EQ(rewardModel.hasStateRewards(), actual.getRewardModel(rewardModelName).hasStateRewards());
        ASSERT_EQ(rewardModel.hasStateActionRewards(), actual.getRewardModel(rewardModelName).hasStateActionRewards());
    }
    auto toDouble = [](ValueType const& value) { return storm::utility::convertNumber<double>(value); };
    struct Choice {
        std::vector<std::pair<uint64_t, double>> transitions;
        std::set<std::string> labels;
        std::set<uint64_t> origins;
        std::vector<double> rewards;
    };
    auto getChoices = [&](storm::models::sparse::Model<ValueType> const& model, uint64_t state, std::vector<uint64_t> const* map) {
        std::vector<Choice> result;
        for (auto row : model.getTransitionMatrix().getRowGroupIndices(state)) {
            Choice c;
            for (auto const& entry : model.getTransitionMatrix().getRow(row)) {
                c.transitions.emplace_back(map ? (*map)[entry.getColumn()] : entry.getColumn(), toDouble(entry.getValue()));
            }
            std::sort(c.transitions.begin(), c.transitions.end());
            if (model.hasChoiceLabeling()) {
                c.labels = model.getChoiceLabeling().getLabelsOfChoice(row);
            }
            if (model.hasChoiceOrigins()) {
                auto const& commands = model.getChoiceOrigins()->asPrismChoiceOrigins().getCommandSet(row);
                c.origins.insert(commands.begin(), commands.end());
            }
            for (auto const& [rewardModelName, rewardModel] : model.getRewardModels()) {
                if (rewardModel.hasStateActionRewards()) {
                    c.rewards.push_back(toDouble(rewardModel.getStateActionReward(row)));
                }
            }
            result.push_back(std::move(c));
        }
        return result;
    };
    auto near = [](double a, double b) { return std::abs(a - b) <= 1e-9 * std::max(1.0, std::abs(a)); };
    auto equal = [&near](Choice const& a, Choice const& b) {
        return a.labels == b.labels && a.origins == b.origins && std::equal(a.rewards.begin(), a.rewards.end(), b.rewards.begin(), b.rewards.end(), near) &&
               std::equal(a.transitions.begin(), a.transitions.end(), b.transitions.begin(), b.transitions.end(),
                          [&near](auto const& x, auto const& y) { return x.first == y.first && near(x.second, y.second); });
    };
    for (uint64_t s = 0; s < numStates; ++s) {
        auto expectedChoices = getChoices(expected, toExpected[s], nullptr);
        auto const actualChoices = getChoices(actual, s, &toExpected);
        ASSERT_EQ(expectedChoices.size(), actualChoices.size());
        for (auto const& c : actualChoices) {
            auto it = std::find_if(expectedChoices.begin(), expectedChoices.end(), [&](Choice const& other) { return equal(c, other); });
            ASSERT_TRUE(it != expectedChoices.end()) << "Unexpected choice in state " << actual.getStateValuations().toString(s);
            expectedChoices.erase(it);
        }
        for (auto const& [rewardModelName, rewardModel] : expected.getRewardModels()) {
            // The legacy builder does not assign state rewards to deadlock states
            if (rewardModel.hasStateRewards() && !actual.getStateLabeling().getStateHasLabel("deadlock", s)) {
                ASSERT_NEAR(toDouble(rewardModel.getStateReward(toExpected[s])), toDouble(actual.getRewardModel(rewardModelName).getStateReward(s)), 1e-9);
            }
        }
    }
    // Model type specific information
    if (expected.isOfType(storm::models::ModelType::MarkovAutomaton)) {
        auto const& expectedMa = *expected.template as<storm::models::sparse::MarkovAutomaton<ValueType>>();
        auto const& actualMa = *actual.template as<storm::models::sparse::MarkovAutomaton<ValueType>>();
        for (uint64_t s = 0; s < numStates; ++s) {
            ASSERT_EQ(expectedMa.isMarkovianState(toExpected[s]), actualMa.isMarkovianState(s));
            ASSERT_NEAR(toDouble(expectedMa.getExitRate(toExpected[s])), toDouble(actualMa.getExitRate(s)), 1e-9);
        }
    } else if (expected.isOfType(storm::models::ModelType::Pomdp)) {
        auto const& expectedPomdp = *expected.template as<storm::models::sparse::Pomdp<ValueType>>();
        auto const& actualPomdp = *actual.template as<storm::models::sparse::Pomdp<ValueType>>();
        ASSERT_EQ(expectedPomdp.getNrObservations(), actualPomdp.getNrObservations());
        ASSERT_EQ(expectedPomdp.hasObservationValuations(), actualPomdp.hasObservationValuations());
        std::map<uint32_t, uint32_t> observationMap;  // needs to be a bijection
        std::set<uint32_t> images;
        for (uint64_t s = 0; s < numStates; ++s) {
            auto const o = actualPomdp.getObservation(s);
            auto const expectedO = expectedPomdp.getObservation(toExpected[s]);
            auto const [it, isNew] = observationMap.emplace(o, expectedO);
            ASSERT_EQ(expectedO, it->second);
            if (isNew) {
                ASSERT_TRUE(images.insert(expectedO).second);
            }
        }
    } else if (expected.isOfType(storm::models::ModelType::Smg)) {
        auto const& expectedSmg = *expected.template as<storm::models::sparse::Smg<ValueType>>();
        auto const& actualSmg = *actual.template as<storm::models::sparse::Smg<ValueType>>();
        for (uint64_t s = 0; s < numStates; ++s) {
            ASSERT_EQ(expectedSmg.getPlayerOfState(toExpected[s]), actualSmg.getPlayerOfState(s));
        }
        for (std::string const player : {"p1", "p2", "p3"}) {
            EXPECT_EQ(expectedSmg.getPlayerIndex(player), actualSmg.getPlayerIndex(player));
        }
    }
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildLegacy(storm::prism::Program const& program, storm::builder::BuilderOptions const& options) {
    return storm::builder::ExplicitModelBuilder<ValueType>(std::make_shared<storm::generator::PrismNextStateGenerator<ValueType>>(program, options)).build();
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildNew(storm::prism::Program const& program, storm::builder::BuilderOptions const& options,
                                                                  storm::builder::SparseModelBuilderSettings const& settings = {}) {
    return storm::builder::SparseModelBuilder<ValueType>(program, options, settings).build();
}

/// Compares the legacy builder with the new one: sequential, parallel, and with exact arithmetic (for both value types)
/// The program is parsed anew for the legacy builder since it can not build observation valuations for the same program twice.
void compareBuilders(std::function<storm::prism::Program()> const& getProgram, storm::builder::BuilderOptions const& options) {
    auto const legacy = buildLegacy<double>(getProgram(), options);
    auto const program = getProgram();
    storm::builder::SparseModelBuilderSettings settings;
    expectIsomorphic(*legacy, *buildNew<double>(program, options, settings), "sequential");
    settings.numberOfThreads = 4;
    expectIsomorphic(*legacy, *buildNew<double>(program, options, settings), "4 threads");
    settings.canonicalStateOrder = true;
    expectIsomorphic(*legacy, *buildNew<double>(program, options, settings), "4 threads, canonical");
    settings.exactArithmetic = true;
    expectIsomorphic(*legacy, *buildNew<double>(program, options, settings), "exact arithmetic");
    expectIsomorphic(*buildLegacy<storm::RationalNumber>(getProgram(), options), *buildNew<storm::RationalNumber>(program, options), "RationalNumber");
}

storm::prism::Program parseProgram(std::string const& input) {
    return storm::parser::PrismParser::parseFromString(input, "test").preprocess(std::string());
}

class SparseModelBuilderTest : public ::testing::Test {
   protected:
    void SetUp() override {
#ifndef STORM_HAVE_SMT_SOLVER
        GTEST_SKIP() << "No SMT solver available.";
#endif
    }
};

TEST_F(SparseModelBuilderTest, SameAsLegacyBuilder) {
    std::vector<std::pair<std::string, std::string>> prismModels = {
        {"dtmc/die.pm", ""},          {"dtmc/brp-16-2.pm", ""},        {"dtmc/crowds-5-5.pm", ""},       {"dtmc/leader-3-5.pm", ""},
        {"dtmc/nand-5-2.pm", ""},     {"ctmc/cluster2.sm", ""},        {"ctmc/embedded2.sm", ""},        {"ctmc/polling2.sm", ""},
        {"ctmc/fms2.sm", ""},         {"ctmc/tandem5.sm", ""},         {"mdp/two_dice.nm", ""},          {"mdp/coin2-2.nm", ""},
        {"mdp/csma2-2.nm", ""},       {"mdp/firewire3-0.5.nm", ""},    {"mdp/leader4.nm", ""},           {"mdp/wlan0-2-2.nm", ""},
        {"ma/simple.ma", ""},         {"ma/hybrid_states.ma", ""},     {"ma/stream2.ma", ""},            {"ma/server.ma", ""},
        {"ma/jobscheduler.ma", ""},   {"ma/polling.ma", "N=3,Q=3"}};
    std::vector<std::pair<std::string, std::string>> janiModels = {{"dtmc/die_array.jani", ""},
                                                                   {"dtmc/die_array_nested.jani", ""},
                                                                   {"dtmc/test_trigonometry.jani", "step_size_rad=0.5235987755982988"},
                                                                   {"ma/ftwc.jani", "N=3,TIME_BOUND=1"},
                                                                   {"mdp/arrays_and_functions.jani", ""},
                                                                   {"mdp/enumerate_init.jani", ""},
                                                                   {"mdp/unassigned-variables.jani", ""},
                                                                   {"mdp/tiny_rewards.jani", ""},
                                                                   {"mdp/synchronization_vector_output_action_index.jani", ""},
                                                                   {"mdp/local_transient_variable.jani", ""},
                                                                   {"mdp/levels_receiver_flips.jani", ""},
                                                                   {"mdp/levels_three_levels.jani", ""},
                                                                   {"mdp/levels_write_two_levels.jani", ""},
                                                                   {"mdp/levels_reward_depends_on_passed.jani", ""}};
    // Models are parsed anew for every build, since array elimination adds variables to the (shared) expression manager.
    auto check = [&](std::function<storm::jani::Model()> const& getModel, std::string const& name) {
        auto options = fullOptions();
        auto legacy = buildLegacy<double>(getModel(), options);
        expectSimilar(*legacy, *buildNew<double>(getModel(), options), name);
        storm::builder::SparseModelBuilderSettings parallel;
        parallel.numberOfThreads = 4;
        expectSimilar(*legacy, *buildNew<double>(getModel(), options, parallel), name + " (4 threads)");
        if (name.find("trigonometry") == std::string::npos) {  // trigonometric functions can not be evaluated exactly
            auto legacyExact = buildLegacy<storm::RationalNumber>(getModel(), options);
            expectSimilar(*legacyExact, *buildNew<storm::RationalNumber>(getModel(), options), name + " (exact)");
        } else {
            STORM_SILENT_EXPECT_THROW(buildNew<storm::RationalNumber>(getModel(), options), storm::exceptions::BaseException);
        }
    };
    for (auto const& [file, constants] : prismModels) {
        SCOPED_TRACE(file);
        check([&]() { return getJaniModelFromPrism(file, constants); }, file);
    }
    for (auto const& [file, constants] : janiModels) {
        SCOPED_TRACE(file);
        check([&]() { return getJaniModel(file, constants); }, file);
    }
}

TEST_F(SparseModelBuilderTest, ParallelCanonicalOrderIsDeterministic) {
    // One model per type. hybrid_states.ma has states with both Markovian and probabilistic choices (fullOptions() does not apply maximal progress).
    for (auto const& [file, constants] : std::vector<std::pair<std::string, std::string>>{
             {"mdp/csma2-2.nm", ""}, {"dtmc/crowds-5-5.pm", ""}, {"ctmc/polling2.sm", ""}, {"ma/hybrid_states.ma", ""}, {"ma/polling.ma", "N=3,Q=3"}}) {
        SCOPED_TRACE(file);
        auto model = getJaniModelFromPrism(file, constants);
        storm::builder::SparseModelBuilderSettings settings;
        settings.numberOfThreads = 4;
        settings.canonicalStateOrder = true;
        auto options = fullOptions();
        auto first = buildNew<double>(model, options, settings);
        for (auto storage :
             {storm::builder::SparseModelBuilderSettings::StorageKind::LockFree, storm::builder::SparseModelBuilderSettings::StorageKind::Sharded}) {
            settings.storage = storage;
            for (uint64_t i = 0; i < 3; ++i) {
                auto other = buildNew<double>(model, options, settings);
                EXPECT_EQ(first->getTransitionMatrix(), other->getTransitionMatrix());
                EXPECT_EQ(first->getStateLabeling(), other->getStateLabeling());
            }
        }
        // The sequential BFS order coincides with the canonical order
        auto sequential = buildNew<double>(model, options);
        EXPECT_EQ(first->getTransitionMatrix(), sequential->getTransitionMatrix());
        EXPECT_EQ(first->getStateLabeling(), sequential->getStateLabeling());
    }
}

TEST_F(SparseModelBuilderTest, TooManyStates) {
    // Exceeding the maximal number of states must raise an error (and must not hang in parallel mode).
    auto model = getJaniModelFromPrism("mdp/csma2-2.nm", "");
    auto options = fullOptions();
    uint64_t const numStates = buildNew<double>(model, options)->getNumberOfStates();
    using Kind = storm::builder::SparseModelBuilderSettings::StorageKind;
    for (auto [threads, storage] : std::vector<std::pair<uint64_t, Kind>>{{1, Kind::Sequential}, {4, Kind::Sharded}, {4, Kind::LockFree}}) {
        for (bool canonical : {false, true}) {
            storm::builder::SparseModelBuilderSettings settings;
            settings.numberOfThreads = threads;
            settings.storage = storage;
            settings.canonicalStateOrder = canonical;
            for (uint64_t limit : {uint64_t(1), uint64_t(100), numStates - 1}) {
                settings.maximalNumberOfStates = limit;
                for (uint64_t repetition = 0; repetition < (threads > 1 ? 5 : 1); ++repetition) {
                    STORM_SILENT_EXPECT_THROW(buildNew<double>(model, options, settings), storm::exceptions::OutOfRangeException);
                }
            }
            settings.maximalNumberOfStates = numStates;
            EXPECT_EQ(numStates, buildNew<double>(model, options, settings)->getNumberOfStates());
        }
    }
}

TEST_F(SparseModelBuilderTest, ModelCheckingResults) {
    // Assignment levels: values passed between automata over several levels (see ExplicitJaniModelBuilderTest)
    std::map<std::string, std::map<std::string, double>> expected = {{"levels_det_transient", {{"xb=2", 1.0}}},
                                                                     {"levels_random_transient", {{"agree1", 0.5}, {"mismatch", 0.0}, {"agree2", 0.5}}},
                                                                     {"levels_next_state_read", {{"agree1", 0.5}, {"mismatch", 0.0}}},
                                                                     {"levels_receiver_flips", {{"a1b2", 0.125}, {"a2b3", 0.375}, {"a1b3", 0.0}}},
                                                                     {"levels_three_levels", {{"xc=3", 1.0}}},
                                                                     {"levels_edge_assignment", {{"agree1", 0.5}, {"mismatch", 0.0}}},
                                                                     {"levels_bool_transient", {{"agree1", 0.5}, {"mismatch", 0.0}}}};
    for (auto const& [file, expectedValues] : expected) {
        auto modelAndProperties = storm::api::parseJaniModel(STORM_TEST_RESOURCES_DIR "/mdp/" + file + ".jani");
        auto formulas = storm::api::extractFormulasFromProperties(modelAndProperties.second);
        for (uint64_t threads : {1ull, 3ull}) {
            storm::builder::SparseModelBuilderSettings settings;
            settings.numberOfThreads = threads;
            auto model = buildNew<double>(modelAndProperties.first, storm::builder::BuilderOptions(formulas, modelAndProperties.first), settings);
            for (uint64_t i = 0; i < formulas.size(); ++i) {
                auto result = storm::api::verifyWithSparseEngine<double>(model, storm::api::createTask<double>(formulas[i], true));
                result->filter(storm::modelchecker::ExplicitQualitativeCheckResult<double>(model->getInitialStates()));
                EXPECT_NEAR(expectedValues.at(modelAndProperties.second[i].getName()), result->asQuantitativeCheckResult<double>().getMax(), 1e-6)
                    << file << " " << modelAndProperties.second[i].getName();
            }
        }
    }
}

/// A small JANI model with a single automaton, one bounded int variable x and an edge with the given assignment for x.
std::string singleAssignmentModel(std::string const& type, int64_t lower, int64_t upper, int64_t init, std::string const& guard, std::string const& value) {
    return R"({"jani-version": 1, "name": "test", "type": ")" + type + R"(", "features": ["derived-operators"], "actions": [],
        "variables": [{"name": "x", "type": {"kind": "bounded", "base": "int", "lower-bound": )" +
           std::to_string(lower) + R"(, "upper-bound": )" + std::to_string(upper) + R"(}, "initial-value": )" + std::to_string(init) + R"(}],
        "automata": [{"name": "A", "locations": [{"name": "l"}], "initial-locations": ["l"],
        "edges": [{"location": "l", "guard": {"exp": )" +
           guard + R"(}, "destinations": [{"location": "l", "assignments": [{"ref": "x", "value": )" + value + R"(}]}]}]}],
        "system": {"elements": [{"automaton": "A"}]}, "properties": []})";
}

std::set<int64_t> reachableValues(storm::models::sparse::Model<double> const& model, storm::jani::Model const& jani) {
    std::set<int64_t> result;
    auto const& x = jani.getManager().getVariable("x");
    for (uint64_t s = 0; s < model.getNumberOfStates(); ++s) {
        if (model.getStateValuations().entityHasVariable(s, x)) {
            result.insert(model.getStateValuations().getInt64Value(s, x));
        }
    }
    return result;
}

TEST_F(SparseModelBuilderTest, JaniArithmeticSemantics) {
    storm::builder::BuilderOptions options;
    options.setBuildStateValuations(true);
    // JANI "%" is the Euclidean remainder (always non-negative): -4 % 2 = 0, -4 % 3 = 2.
    // Note: Storm's Expression::operator% encodes the remainder as ite(a >= 0, a % b, a % b + b) which yields 2 for -4 % 2. The new builder
    // recognizes this pattern and evaluates the Euclidean remainder instead. (Constant subexpressions are folded by Storm before the builder sees them.)
    for (auto const& [divisor, expected] : std::vector<std::pair<int64_t, int64_t>>{{2, 0}, {3, 2}, {4, 0}, {-3, 2}}) {
        auto jani = storm::api::parseJaniModelFromString(
                        singleAssignmentModel("mdp", -10, 10, -4, "true", R"({"op": "%", "left": "x", "right": )" + std::to_string(divisor) + "}"))
                        .first;
        auto model = buildNew<double>(jani, options);
        EXPECT_EQ(std::set<int64_t>({-4, expected}), reachableValues(*model, jani)) << "-4 % " << divisor;
    }
    // JANI "/" is real division: floor(7 / 2) = 3, but 7 / 2 itself is not an integer and must not be assigned to an int variable
    {
        auto jani = storm::api::parseJaniModelFromString(
                        singleAssignmentModel("mdp", 0, 10, 7, "true", R"({"op": "floor", "exp": {"op": "/", "left": "x", "right": 2}})"))
                        .first;
        auto model = buildNew<double>(jani, options);
        EXPECT_EQ(std::set<int64_t>({7, 3, 1, 0}), reachableValues(*model, jani));
        jani = storm::api::parseJaniModelFromString(singleAssignmentModel("mdp", 0, 10, 7, "true", R"({"op": "/", "left": "x", "right": 2})")).first;
        STORM_SILENT_EXPECT_THROW(buildNew<double>(jani, options), storm::exceptions::BaseException);
    }
    // Out of bounds assignments are errors (unless an out-of-bounds state is requested)
    {
        auto jani = storm::api::parseJaniModelFromString(singleAssignmentModel("mdp", 0, 3, 0, "true", R"({"op": "+", "left": "x", "right": 1})")).first;
        STORM_SILENT_EXPECT_THROW(buildNew<double>(jani, options), storm::exceptions::BaseException);
        auto oobOptions = options;
        oobOptions.setAddOutOfBoundsState(true);
        auto model = buildNew<double>(jani, oobOptions);
        EXPECT_EQ(5ul, model->getNumberOfStates());
        EXPECT_TRUE(model->getStateLabeling().containsLabel("out_of_bounds"));
        EXPECT_EQ(1ul, model->getStates("out_of_bounds").getNumberOfSetBits());
    }
    // Integer overflow is detected
    {
        auto jani = storm::api::parseJaniModelFromString(
                        singleAssignmentModel("mdp", 0, 3, 0, "true", R"({"op": "-", "left": {"op": "*", "left": 4611686018427387904, "right": 4}, "right": 4611686018427387904})"))
                        .first;
        STORM_SILENT_EXPECT_THROW(buildNew<double>(jani, options), storm::exceptions::BaseException);
        // ... but exact (pedantic) mode computes with arbitrary precision: 4*2^62 - 2^62 = 3*2^62 is too large for the variable anyway
        STORM_SILENT_EXPECT_THROW(buildNew<storm::RationalNumber>(jani, options), storm::exceptions::BaseException);
    }
}

TEST_F(SparseModelBuilderTest, NonFiniteValues) {
    auto build = [](std::string const& type, std::string const& guard, std::string const& probability, std::string const& stateReward,
                    std::string const& actionReward, bool exact = false) {
        auto const program = storm::parser::PrismParser::parseFromString(type + " module m x : [0..2] init 0; [a] x<2 -> " + probability +
                                                                             ":(x'=x+1); [a] x=2 & " + guard +
                                                                             " -> 1:(x'=0); endmodule rewards \"r\" true : " + stateReward +
                                                                             "; [a] true : " + actionReward + "; endrewards",
                                                                         "test", true);
        storm::builder::SparseModelBuilderSettings settings;
        settings.exactArithmetic = exact;
        return buildNew<double>(program, storm::builder::BuilderOptions(true, true), settings);
    };
    // Comparisons with NaN are false. Pedantic mode does not allow divisions by zero.
    EXPECT_EQ(3ul, build("dtmc", "(x-x)/0 < 1", "1", "1", "1")->getNumberOfTransitions());
    EXPECT_FALSE(build("dtmc", "(x-x)/0 < 1", "1", "1", "1")->getTransitionMatrix().getRow(2).begin()->getColumn() == 0);
    EXPECT_TRUE(build("dtmc", "x/0 > 1", "1", "1", "1")->getTransitionMatrix().getRow(2).begin()->getColumn() == 0);
    STORM_SILENT_EXPECT_THROW(build("dtmc", "x/0 > 1", "1", "1", "1", true), storm::exceptions::BaseException);
    // Rates and rewards need to be finite
    EXPECT_EQ(3ul, build("ctmc", "true", "1/(x+1)", "1/(x+1)", "1/(x+1)")->getNumberOfTransitions());
    STORM_SILENT_EXPECT_THROW(build("ctmc", "true", "1/x", "1", "1"), storm::exceptions::WrongFormatException);
    STORM_SILENT_EXPECT_THROW(build("ctmc", "true", "1", "1/x", "1"), storm::exceptions::WrongFormatException);
    STORM_SILENT_EXPECT_THROW(build("ctmc", "true", "1", "1", "x/0"), storm::exceptions::WrongFormatException);
}

TEST_F(SparseModelBuilderTest, ArrayElementAssignments) {
    // Two automata synchronously write (computed) elements of the same array: a[i] := value1, a[j] := value2. Afterwards, i is incremented.
    auto getModel = [](std::string const& i, std::string const& j, std::string const& value2) {
        auto edge = [](std::string const& index, std::string const& value, std::string const& more) {
            return R"({"location": "l", "action": "go", "guard": {"exp": {"op": "<", "left": "i", "right": 3}}, "destinations": [{"location": "l",
                "assignments": [{"ref": {"op": "aa", "exp": "a", "index": )" +
                   index + R"(}, "value": )" + value + "}" + more + "]}]}";
        };
        auto automaton = [](std::string const& name, std::string const& edge) {
            return R"({"name": ")" + name + R"(", "locations": [{"name": "l"}], "initial-locations": ["l"], "edges": [)" + edge + "]}";
        };
        return storm::api::parseJaniModelFromString(
                   R"({"jani-version": 1, "name": "test", "type": "mdp", "features": ["arrays", "derived-operators"], "actions": [{"name": "go"}],
            "variables": [
                {"name": "a", "type": {"kind": "array", "base": {"kind": "bounded", "base": "int", "lower-bound": 0, "upper-bound": 9}},
                 "initial-value": {"op": "av", "elements": [0, 0, 0]}},
                {"name": "i", "type": {"kind": "bounded", "base": "int", "lower-bound": 0, "upper-bound": 3}, "initial-value": 0}],
            "automata": [)" + automaton("A", edge(i, R"({"op": "+", "left": "i", "right": 1})", R"(, {"ref": "i", "value": {"op": "+", "left": "i", "right": 1}})")) +
                   ", " + automaton("B", edge(j, value2, "")) + R"(],
            "system": {"elements": [{"automaton": "A"}, {"automaton": "B"}], "syncs": [{"synchronise": ["go", "go"], "result": "go"}]}, "properties": []})")
            .first;
    };
    storm::builder::BuilderOptions options;
    options.setBuildStateValuations(true);
    std::string const next = R"({"op": "%", "left": {"op": "+", "left": "i", "right": 1}, "right": 3})";
    for (bool exact : {false, true}) {
        for (uint64_t threads : {1ull, 2ull}) {
            storm::builder::SparseModelBuilderSettings settings;
            settings.exactArithmetic = exact;
            settings.numberOfThreads = threads;
            // a: [0,0,0] -> [1,7,0] -> [1,2,7] -> [7,2,3]
            auto const model = buildNew<double>(getModel(R"("i")", next, "7"), options, settings);
            EXPECT_EQ(4ul, model->getNumberOfStates());
            auto const& valuations = model->getStateValuations();
            std::set<std::vector<int64_t>> values;
            for (uint64_t state = 0; state < model->getNumberOfStates(); ++state) {
                std::vector<int64_t> v;
                for (std::string const name : {"a_at_0", "a_at_1", "a_at_2"}) {
                    v.push_back(valuations.getInt64Value(state, valuations.getManager().getVariable(name)));
                }
                values.insert(v);
            }
            EXPECT_EQ((std::set<std::vector<int64_t>>{{0, 0, 0}, {1, 7, 0}, {1, 2, 7}, {7, 2, 3}}), values);
            // Both automata write the same element
            STORM_SILENT_EXPECT_THROW(buildNew<double>(getModel(R"("i")", R"("i")", "7"), options, settings), storm::exceptions::BaseException);
            // The index is out of bounds if i=2
            STORM_SILENT_EXPECT_THROW(buildNew<double>(getModel(R"("i")", R"({"op": "+", "left": "i", "right": 1})", "7"), options, settings),
                                      storm::exceptions::OutOfRangeException);
        }
    }
}

TEST_F(SparseModelBuilderTest, ExactProbabilities) {
    // Probabilities 1/3 are represented exactly in pedantic mode
    std::string json = R"({"jani-version": 1, "name": "third", "type": "dtmc", "actions": [],
        "variables": [{"name": "x", "type": {"kind": "bounded", "base": "int", "lower-bound": 0, "upper-bound": 2}, "initial-value": 0}],
        "automata": [{"name": "A", "locations": [{"name": "l"}], "initial-locations": ["l"],
        "edges": [{"location": "l", "guard": {"exp": {"op": "=", "left": "x", "right": 0}}, "destinations": [
            {"location": "l", "probability": {"exp": {"op": "/", "left": 1, "right": 3}}, "assignments": [{"ref": "x", "value": 1}]},
            {"location": "l", "probability": {"exp": {"op": "/", "left": 2, "right": 3}}, "assignments": [{"ref": "x", "value": 2}]}]}]}],
        "system": {"elements": [{"automaton": "A"}]}, "properties": []})";
    auto jani = storm::api::parseJaniModelFromString(json).first;
    auto model = buildNew<storm::RationalNumber>(jani, storm::builder::BuilderOptions());
    EXPECT_EQ(3ul, model->getNumberOfStates());
    storm::RationalNumber third = storm::utility::convertNumber<storm::RationalNumber>(std::string("1/3"));
    bool found = false;
    for (auto const& entry : model->getTransitionMatrix().getRow(0)) {
        found |= entry.getValue() == third;
    }
    EXPECT_TRUE(found);
}

TEST_F(SparseModelBuilderTest, PrismSameAsLegacyBuilder) {
    for (auto const& [file, constants] : std::vector<std::pair<std::string, std::string>>{
             {"dtmc/die.pm", ""},
             {"dtmc/brp-16-2.pm", ""},
             {"dtmc/crowds-4-3.pm", ""},
             {"dtmc/leader-3-5.pm", ""},
             {"dtmc/test_conditional_multiple_initial.pm", ""},
             {"dtmc/simple_comm_protocol.prism", ""},
             {"ctmc/cluster2.sm", ""},
             {"ctmc/embedded2.sm", ""},
             {"ctmc/polling2.sm", ""},
             {"ctmc/fms2.sm", ""},
             {"ctmc/tandem5.sm", ""},
             {"ctmc/simple2.sm", ""},
             {"mdp/two_dice.nm", ""},
             {"mdp/coin2-2.nm", ""},
             {"mdp/csma2-2.nm", ""},
             {"mdp/firewire3-0.5.nm", ""},
             {"mdp/leader3.nm", ""},
             {"mdp/wlan0-2-2.nm", ""},
             {"mdp/enumerate_init.prism", ""},
             {"mdp/multiobj_team3.nm", ""},
             {"mdp/tiny_rewards_negative.nm", ""},
             {"mdp/simple_protocol.nm", ""},
             {"mdp/scheduler_generation.nm", ""},
             {"ma/simple.ma", ""},
             {"ma/hybrid_states.ma", ""},
             {"ma/stream2.ma", ""},
             {"ma/server.ma", ""},
             {"ma/jobscheduler.ma", ""},
             {"ma/polling.ma", "N=3,Q=3"},
             {"pomdp/simple.prism", "slippery=0.4"},
             {"pomdp/simple2.prism", ""},
             {"pomdp/maze2.prism", "sl=0.4"},
             {"pomdp/refuel.prism", "N=4"},
             {"pomdp/globalvars.prism", ""},
             {"pomdp/hidden_transition_rewards.prism", ""},
             {"smg/action_labels.prism", ""}}) {
        SCOPED_TRACE(file);
        auto const program = [&file = file, &constants = constants]() { return getProgram(file, constants); };
        auto options = fullOptions();
        options.setBuildObservationValuations(true);
        compareBuilders(program, options);
        // Choice origins can not be combined with maximal progress being turned off if this fuses choices
        options.setBuildChoiceOrigins(true);
        options.setApplyMaximalProgressAssumption(true);
        compareBuilders(program, options);
    }
}

TEST_F(SparseModelBuilderTest, PrismFormulasFunctionsAndOperators) {
    // Formulas, global variables, labels, power, logarithm, min, max, floor, ceil, mod, unlabelled and synchronizing commands of 3 modules,
    // rewards for (un)labelled choices, unnamed reward model
    compareBuilders([]() { return parseProgram(R"(
mdp
const int N = 5;
const double p = 0.25;
global g : bool init true;
formula both = x + y;
formula next = mod(x + 3, N + 1);
module one
  x : [0..N] init 2;
  [] both < 4 -> p : (x'=next) + 1 - p : (x'=max(0, x - 1)) & (g'=!g);
  [a] x != y -> (x'=min(N, x + 1));
  [a] g -> pow(p, 2) : (x'=0) + 1 - pow(p, 2) : (x'=N);
  [b] true -> true;
endmodule
module two
  y : [-3..3] init 0;
  [a] y < 3 -> (y'=y + 1);
  [a] y > 0 & !g -> 1/3 : (y'=-y) + 2/3 : (y'=floor(y / 2));
  [c] y >= ceil(pow(2, 1.0) + 0.5) -> (y'=-3);
endmodule
module three
  z : bool;
  [b] z -> (z'=false);
  [a] !z => g -> (z'=true);
endmodule
label "goal" = (x=N => y=3) | z;
rewards
  g : x + 0.5;
  x > 2 : y;
  [] true : 1;
  [a] x > 1 : y / 3;
  [a] true : both;
endrewards
rewards "second"
  [b] true : 2;
endrewards
)"); },
                    fullOptions());
}

TEST_F(SparseModelBuilderTest, PrismOptions) {
    // Terminal states
    for (auto const& [file, label] : std::vector<std::pair<std::string, std::string>>{{"mdp/two_dice.nm", "seven"}, {"pomdp/maze2.prism", "goal"}}) {
        SCOPED_TRACE(file);
        auto const program = [&file = file]() { return getProgram(file, file == "pomdp/maze2.prism" ? "sl=0.4" : ""); };
        ASSERT_TRUE(program().hasLabel(label));
        auto options = fullOptions();
        options.addTerminalLabel(label, true);
        compareBuilders(program, options);
    }
    // Overlapping guards and unbounded variables
    auto const getOverlapping = []() {
        return parseProgram(R"(
dtmc
module m
  x : [0..5] init 0;
  u : int init 0;
  [] x < 5 & u < 10 -> 0.5 : (x'=min(5, x + 2)) & (u'=u + 1) + 0.5 : (u'=u - 3);
  [] x = 2 & u < 10 & u > -20 -> 1 : (x'=0) & (u'=u + 1);
  [] x = 5 & u > 0 -> (u'=-u);
endmodule
)");
    };
    auto overlapOptions = fullOptions();
    overlapOptions.setAddOverlappingGuardsLabel(true);
    overlapOptions.setReservedBitsForUnboundedVariables(8);
    STORM_SILENT_EXPECT_THROW(buildNew<double>(getOverlapping(), overlapOptions), storm::exceptions::BaseException);  // u is not bounded from below
    // Out of bounds state: x can only have even values and u is at most 12. The out of bounds state is absorbing.
    auto const program = parseProgram(R"(
dtmc
module m
  x : [0..5] init 0;
  u : int init 0;
  [] x < 5 & u < 10 -> 0.5 : (x'=x + 2) & (u'=u + 1) + 0.5 : (u'=u + 3);
  [] x = 2 & u < 10 -> 1 : (x'=0) & (u'=u + 1);
endmodule
)");
    auto options = fullOptions();
    options.setAddOutOfBoundsState(true);
    options.setAddOverlappingGuardsLabel(true);
    options.setReservedBitsForUnboundedVariables(8);
    for (bool exact : {false, true}) {
        storm::builder::SparseModelBuilderSettings settings;
        settings.exactArithmetic = exact;
        auto const model = buildNew<double>(program, options, settings);
        EXPECT_EQ(34ul, model->getNumberOfStates());
        ASSERT_EQ(1ul, model->getStates("out_of_bounds").getNumberOfSetBits());
        uint64_t const outOfBounds = *model->getStates("out_of_bounds").begin();
        EXPECT_EQ(1ul, model->getTransitionMatrix().getRow(outOfBounds).getNumberOfEntries());
        EXPECT_EQ(outOfBounds, model->getTransitionMatrix().getRow(outOfBounds).begin()->getColumn());
        // Commands overlap iff x=2 and u<10
        auto const& valuations = model->getStateValuations();
        auto const x = program.getManager().getVariable("x");
        auto const u = program.getManager().getVariable("u");
        for (uint64_t state = 0; state < model->getNumberOfStates(); ++state) {
            EXPECT_EQ(state != outOfBounds && valuations.getInt64Value(state, x) == 2 && valuations.getInt64Value(state, u) < 10,
                      model->getStates("overlap_guards").get(state));
        }
    }
    // An error is raised without the option
    STORM_SILENT_EXPECT_THROW(buildNew<double>(program, fullOptions()), storm::exceptions::BaseException);
    // Unknown labels and reward models
    storm::builder::BuilderOptions unknownLabel;
    unknownLabel.addLabel("unknown");
    STORM_SILENT_EXPECT_THROW(buildNew<double>(program, unknownLabel), storm::exceptions::InvalidArgumentException);
    storm::builder::BuilderOptions unknownReward;
    unknownReward.addRewardModel("unknown");
    STORM_SILENT_EXPECT_THROW(buildNew<double>(program, unknownReward), storm::exceptions::InvalidArgumentException);
}

TEST_F(SparseModelBuilderTest, ObservationValuations) {
    // Observations are compared to the values in the corresponding states
    for (auto const& [file, constants] : std::vector<std::pair<std::string, std::string>>{{"pomdp/simple.prism", "slippery=0.4"},
                                                                                           {"pomdp/simple2.prism", ""},
                                                                                           {"pomdp/maze2.prism", "sl=0.4"},
                                                                                           {"pomdp/refuel.prism", "N=4"},
                                                                                           {"pomdp/hidden_transition_rewards.prism", ""}}) {
        SCOPED_TRACE(file);
        auto const program = getProgram(file, constants).substituteConstantsFormulas();
        auto options = fullOptions();
        options.setBuildObservationValuations(true);
        auto const pomdp = buildNew<double>(program, options)->as<storm::models::sparse::Pomdp<double>>();
        auto const& states = pomdp->getStateValuations();
        auto const& observations = pomdp->getObservationValuations();
        ASSERT_EQ(pomdp->getNrObservations(), observations.getNumberOfEntities());
        std::set<std::string> distinct;
        for (uint64_t o = 0; o < observations.getNumberOfEntities(); ++o) {
            EXPECT_TRUE(distinct.insert(observations.toString(o)).second);
        }
        uint64_t numChecked = 0;
        auto check = [&](std::string const& name, storm::expressions::Expression const& expression) {
            ++numChecked;
            auto const variable = observations.getManager().getVariable(name);
            auto const values = storm::storage::sparse::evaluateExpression(states.getStorage(), expression);
            for (uint64_t s = 0; s < pomdp->getNumberOfStates(); ++s) {
                auto const o = pomdp->getObservation(s);
                if (expression.hasBooleanType()) {
                    EXPECT_EQ(values.get<bool>().get(s), observations.getBooleanValue(o, variable)) << name;
                } else {
                    EXPECT_EQ(values.get<int64_t>()[s], observations.getInt64Value(o, variable)) << name;
                }
            }
        };
        for (auto const& label : program.getObservationLabels()) {
            check(label.getName(), label.getStatePredicateExpression());
        }
        for (auto const& module : program.getModules()) {
            for (auto const& v : module.getBooleanVariables()) {
                if (v.isObservable()) {
                    check(v.getName(), v.getExpressionVariable());
                }
            }
            for (auto const& v : module.getIntegerVariables()) {
                if (v.isObservable()) {
                    check(v.getName(), v.getExpressionVariable());
                }
            }
        }
        EXPECT_LT(0ul, numChecked);
    }
}

TEST_F(SparseModelBuilderTest, PedanticModeAvoidsRoundingErrors) {
    // The guard holds only if the sum is computed exactly: 0.1 + 0.2 is not 0.3 for doubles.
    auto const program = parseProgram(R"(
dtmc
module m
  x : [0..3] init 0;
  [] x = 0 & x / 10 + 1 / 10 + 2 / 10 = 3 / 10 -> 1/3 : (x'=1) + 1/3 : (x'=2) + 1/3 : (x'=3);
endmodule
)");
    storm::builder::SparseModelBuilderSettings settings;
    settings.exactArithmetic = true;
    auto const model = buildNew<double>(program, fullOptions(), settings);
    EXPECT_EQ(4ul, model->getNumberOfStates());
    EXPECT_EQ(1.0 / 3.0, model->getTransitionMatrix().getRow(0).begin()->getValue());
    EXPECT_EQ(4ul, buildNew<storm::RationalNumber>(program, fullOptions())->getNumberOfStates());
}

TEST_F(SparseModelBuilderTest, UnsupportedPrismModels) {
    using Builder = storm::builder::SparseModelBuilder<double>;
    EXPECT_TRUE(Builder::canHandle(getProgram("mdp/two_dice.nm")));
    EXPECT_TRUE(Builder::canHandle(getProgram("smg/action_labels.prism")));
    EXPECT_FALSE(Builder::canHandle(getProgram("mdp/system_composition.nm")));
}

}  // namespace
